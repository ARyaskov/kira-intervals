use super::*;
use kira_intervals::{formats::vcf_remote_breakend, reference::vcf_header_fields};

pub(super) struct Breakends<'a> {
    references: &'a ReferenceDictionary,
    genome: Option<&'a BTreeSet<String>>,
    declared: BTreeSet<String>,
    modern: bool,
    complete: bool,
    rows: HashMap<String, Vec<Link>>,
    held: Reservation,
}

#[derive(Clone, Debug)]
struct Link {
    contig: String,
    position: u64,
    remote_contig: String,
    remote_position: u64,
    extends_right: bool,
    before_anchor: bool,
    mate: Option<String>,
    event: Option<String>,
}

impl Link {
    fn reciprocal(&self, other: &Self) -> bool {
        self.contig == other.remote_contig
            && self.position == other.remote_position
            && self.remote_contig == other.contig
            && self.remote_position == other.position
            && self.before_anchor == other.extends_right
            && self.extends_right == other.before_anchor
            && (self.event.is_none() || other.event.is_none() || self.event == other.event)
    }
}

impl<'a> Breakends<'a> {
    pub(super) fn new(
        mode: &str,
        format: Format,
        genome: Option<&'a BTreeSet<String>>,
        args: &'a Args,
    ) -> Result<Self, Error> {
        if format != Format::Vcf {
            return Err(invalid("--breakends requires VCF input"));
        }
        let complete = match mode {
            "remote" => false,
            "complete" => true,
            _ => return Err(invalid("--breakends expects remote or complete")),
        };
        Ok(Self {
            references: &args.references,
            genome,
            declared: BTreeSet::new(),
            modern: false,
            complete,
            rows: HashMap::new(),
            held: args.memory().empty(Class::Active),
        })
    }

    pub(super) fn visit(&mut self, entry: &EntryView<'_>) -> Result<(), Error> {
        let row = match entry {
            EntryView::Header(line) => {
                if let Some(version) = line.strip_prefix("##fileformat=VCFv4.") {
                    self.modern = version.parse::<u32>().is_ok_and(|minor| minor >= 5);
                }
                if let Some(fields) = vcf_header_fields(line, "contig")?
                    && let Some(name) = fields.get("ID")
                {
                    let name = self.references.canonical(name);
                    self.held.grow(64 + name.len())?;
                    self.declared.insert(name.into());
                }
                return Ok(());
            }
            EntryView::Record(row) => row,
        };
        let mut fields = row.payload.split('\t').skip(1);
        let position = fields
            .next()
            .and_then(|value| value.parse::<u64>().ok())
            .ok_or_else(|| invalid("invalid VCF POS"))?;
        let ids = fields.next().unwrap_or(".");
        let alternate = fields.nth(1).unwrap_or(".");
        if !alternate.contains(['[', ']']) {
            return Ok(());
        }
        let info = fields.nth(2).unwrap_or(".");
        let (mut mates, mut events) = (None, None);
        if self.complete {
            for (key, value) in info.split(';').filter_map(|field| field.split_once('=')) {
                let slot = match key {
                    "MATEID" => &mut mates,
                    "EVENT" => &mut events,
                    _ => continue,
                };
                if slot.replace(value).is_some() {
                    return Err(invalid(format!("duplicate VCF INFO/{key}")));
                }
            }
        }
        let allele_count = alternate.split(',').count();
        let mut mates = values(mates, allele_count, self.modern, "MATEID")?;
        let mut events = values(events, allele_count, self.modern, "EVENT")?;
        let mut links = Vec::new();
        for alt in alternate.split(',') {
            let mate = mates.next().flatten();
            let event = events.next().flatten();
            let Some(remote) = vcf_remote_breakend(alt)? else {
                if mate.is_some() {
                    return Err(invalid("VCF MATEID requires a paired breakend ALT"));
                }
                continue;
            };
            let name = self.references.canonical(remote.contig);
            if !remote.virtual_contig {
                if self.genome.is_some_and(|names| !names.contains(name))
                    || (self.genome.is_none()
                        && !self.declared.is_empty()
                        && !self.declared.contains(name))
                {
                    return Err(invalid(format!("unknown VCF breakend reference {name:?}")));
                }
                // Both the position zero and length + 1 denote telomeres.
                let point = remote.position.saturating_sub(1);
                self.references
                    .check_bounds(name, Interval::new(point, point)?, false)?;
            }
            if self.complete {
                if mate.is_some() && ids == "." {
                    return Err(invalid("VCF MATEID requires a record ID"));
                }
                self.held.grow(
                    256 + row.contig.len()
                        + name.len()
                        + mate.map_or(0, str::len)
                        + event.map_or(0, str::len),
                )?;
                links.push(Link {
                    contig: row.contig.into(),
                    position,
                    remote_contig: name.into(),
                    remote_position: remote.position,
                    extends_right: remote.extends_right,
                    before_anchor: remote.before_anchor,
                    mate: mate.map(str::to_owned),
                    event: event.map(str::to_owned),
                });
            }
        }
        if self.complete && !links.is_empty() && ids != "." {
            for id in ids.split(';') {
                self.held.grow(128 + id.len())?;
                let key = id.to_owned();
                if self.rows.contains_key(&key) {
                    return Err(invalid(format!("duplicate VCF breakend ID {id:?}")));
                }
                if id != ids {
                    for link in &links {
                        self.held.grow(
                            256 + link.contig.len()
                                + link.remote_contig.len()
                                + link.mate.as_ref().map_or(0, String::len)
                                + link.event.as_ref().map_or(0, String::len),
                        )?;
                    }
                }
                self.rows.insert(key, links.clone());
            }
        }
        Ok(())
    }

    pub(super) fn finish(self) -> Result<(), Error> {
        for (id, links) in &self.rows {
            for link in links {
                if let Some(mate) = &link.mate {
                    let other = self
                        .rows
                        .get(mate)
                        .ok_or_else(|| invalid(format!("missing VCF MATEID target {mate:?}")))?;
                    if !other
                        .iter()
                        .any(|other| other.mate.as_ref() == Some(id) && link.reciprocal(other))
                    {
                        return Err(invalid(format!(
                            "inconsistent VCF breakend pair {id:?} and {mate:?}"
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

fn values<'a>(
    value: Option<&'a str>,
    count: usize,
    modern: bool,
    field: &str,
) -> Result<impl Iterator<Item = Option<&'a str>>, Error> {
    let value = value.filter(|&value| value != ".");
    let shared = if !modern && field == "EVENT" {
        value.filter(|value| !value.contains(','))
    } else {
        None
    };
    if shared.is_none()
        && value.is_some_and(|value| {
            value.split(',').count() != count || value.split(',').any(str::is_empty)
        })
    {
        return Err(invalid(format!(
            "VCF INFO/{field} must have one value per ALT"
        )));
    }
    Ok(value
        .filter(|_| shared.is_none())
        .into_iter()
        .flat_map(|value| value.split(','))
        .map(|value| (value != ".").then_some(value))
        .chain(std::iter::repeat(shared)))
}
