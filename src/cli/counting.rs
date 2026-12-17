//! Shared alignment filtering and fragment projection for coverage and multicov.
use super::*;
use kira_intervals::{Strand, algorithms::merge, blocks::BlockedInterval, formats::BlockPolicy};

mod runs;
use runs::{PairRecord, Runs};

struct Policy {
    exclude: u16,
    proper: bool,
    min_quality: u8,
    keep_missing: bool,
    fragments: bool,
}

impl Policy {
    fn new(args: &Args, multi: bool) -> Result<Self, Error> {
        let unit = args.get("--unit").unwrap_or("alignment");
        if !matches!(unit, "alignment" | "read" | "fragment") {
            return Err(invalid("--unit expects alignment, read or fragment"));
        }
        let primary = unit != "alignment" || args.has("--primary-only");
        let mut exclude = 0;
        if (primary && args.get("--multimapping") != Some("loci"))
            || args.has("--exclude-secondary")
        {
            exclude |= 0x100;
        }
        if primary || args.has("--exclude-supplementary") {
            exclude |= 0x800;
        }
        if (multi && !args.has("-F")) || args.has("--exclude-qcfail") {
            exclude |= 0x200;
        }
        if (multi && !args.has("-D")) || args.has("--exclude-duplicates") {
            exclude |= 0x400;
        }
        let min_quality = args.number("-q", 0u8)?;
        let keep_missing = match args.get("--missing-mapq") {
            None => min_quality == 0 || args.has("--bedtools"),
            Some("include") => true,
            Some("exclude") => false,
            _ => return Err(invalid("--missing-mapq expects include or exclude")),
        };
        Ok(Self {
            exclude,
            proper: args.has("-p"),
            min_quality,
            keep_missing,
            fragments: unit == "fragment",
        })
    }

    fn accepts(&self, flags: u16, quality: Option<u8>) -> bool {
        flags & self.exclude == 0
            && (!self.proper || flags & 2 != 0)
            && quality
                .filter(|q| *q != 255)
                .map_or(self.keep_missing, |q| q >= self.min_quality)
    }
}

const BLOCK_COST: usize = 64;

#[derive(Default)]
struct Fragment {
    mates: u16,
    combined: Option<FragmentPart>,
    other: Option<Box<FragmentPart>>,
    hits: Option<u32>,
}

struct FragmentPart {
    contig: String,
    strand: Strand,
    blocks: Vec<Interval>,
}

impl FragmentPart {
    fn projected(&self) -> Result<Option<Feature<'_>>, Error> {
        let (Some(first), Some(last)) = (self.blocks.first(), self.blocks.last()) else {
            return Ok(None);
        };
        Ok(Some(Feature {
            contig: &self.contig,
            strand: self.strand,
            span: Interval::new(first.start(), last.end())?,
            blocks: &self.blocks,
        }))
    }
}

#[derive(Clone, Copy)]
pub(super) struct Feature<'a> {
    pub contig: &'a str,
    pub strand: Strand,
    pub span: Interval,
    pub blocks: &'a [Interval],
}

type TemplateKey = (String, String, String, u32);

#[derive(Default)]
struct Templates {
    // Most query-name batches contain just one template. Avoid allocating a
    // hash table and constructing a second owned key for its mate.
    first: Option<(TemplateKey, Fragment)>,
    fragments: HashMap<TemplateKey, Fragment>,
    // Scope includes the read group even when a query-name batch contains several samples.
    loci: HashMap<(String, String), (u32, u32)>,
    missing_weight: f64,
}
type UnitVisitor<'a> =
    dyn FnMut(&[Feature<'_>], Option<u32>, bool, &mut usize) -> Result<(), Error> + 'a;

struct Mate<'a> {
    name: &'a str,
    group: &'a str,
    slot: u16,
    locus: u32,
    hits: Option<u32>,
}

fn collect(
    templates: &mut Templates,
    feature: Feature<'_>,
    mate: Mate<'_>,
    whole_template: bool,
    memory: &mut usize,
) -> Result<(), Error> {
    let key_contig = if whole_template { "" } else { feature.contig };
    let key = || {
        (
            key_contig.to_owned(),
            mate.group.to_owned(),
            mate.name.to_owned(),
            mate.locus,
        )
    };
    let first = templates
        .first
        .get_or_insert_with(|| (key(), Fragment::default()));
    let (contig, group, name, locus) = &first.0;
    let fragment =
        if *locus == mate.locus && name == mate.name && group == mate.group && contig == key_contig
        {
            &mut first.1
        } else {
            templates.fragments.entry(key()).or_default()
        };
    if mate.locus != 0 {
        let nh = mate
            .hits
            .ok_or_else(|| invalid("locus grouping requires NH"))?;
        let stats = templates
            .loci
            .entry((mate.name.to_owned(), mate.group.to_owned()));
        if matches!(stats, std::collections::hash_map::Entry::Vacant(_)) {
            *memory = memory
                .checked_sub(160 + mate.name.len() + mate.group.len())
                .ok_or_else(|| invalid("locus grouping exceeds --memory-limit"))?;
        }
        let (expected, seen) = stats.or_insert((nh, 0));
        if *expected != nh {
            return Err(invalid("inconsistent NH for the same template"));
        }
        if fragment.mates == 0 {
            *seen = seen
                .checked_add(1)
                .ok_or_else(|| invalid("too many loci"))?;
            if *seen > nh {
                return Err(invalid("more distinct HI values than NH"));
            }
        }
    }
    if fragment.mates & mate.slot != 0 {
        return Err(invalid(format!(
            "ambiguous primary mate for template {:?}",
            mate.name
        )));
    }
    let overhead = if fragment.mates == 0 {
        320 + mate.name.len() + mate.group.len() + key_contig.len()
    } else {
        0
    };
    let combined = fragment.combined.as_ref();
    let different_reference = combined.is_some_and(|part| part.contig != feature.contig);
    let allocate_part = different_reference || combined.is_none();
    let cost = feature
        .blocks
        .len()
        .saturating_mul(BLOCK_COST)
        .saturating_add(overhead)
        .saturating_add(if allocate_part {
            80 + feature.contig.len()
        } else {
            0
        });
    *memory = memory
        .checked_sub(cost)
        .ok_or_else(|| invalid("fragment grouping exceeds --memory-limit"))?;
    let fresh_part = || FragmentPart {
        contig: feature.contig.to_owned(),
        strand: feature.strand,
        blocks: Vec::new(),
    };
    let part = if different_reference {
        fragment.other.insert(Box::new(fresh_part())).as_mut()
    } else {
        fragment.combined.get_or_insert_with(fresh_part)
    };
    if mate.slot == 0x40 {
        part.strand = feature.strand;
    }
    part.blocks.extend_from_slice(feature.blocks);
    fragment.mates |= mate.slot;
    fragment.hits = fragment.hits.max(mate.hits);
    Ok(())
}

fn emit_group(
    templates: &mut Templates,
    memory: &mut usize,
    emit: &mut UnitVisitor<'_>,
) -> Result<(), Error> {
    let mut table_bytes = 0;
    for ((name, group), (nh, seen)) in std::mem::take(&mut templates.loci) {
        templates.missing_weight += f64::from(nh - seen) / f64::from(nh);
        *memory += 160 + name.len() + group.len();
    }
    for ((contig, group, name, _), mut fragment) in templates
        .first
        .take()
        .into_iter()
        .chain(std::mem::take(&mut templates.fragments))
    {
        let mut reusable = contig.len() + group.len() + name.len();
        for part in fragment
            .combined
            .iter_mut()
            .chain(fragment.other.as_deref_mut())
        {
            reusable += 80 + part.contig.len() + part.blocks.len() * BLOCK_COST;
            part.blocks = merge(std::mem::take(&mut part.blocks), 0);
        }
        let first = fragment
            .combined
            .as_ref()
            .map(FragmentPart::projected)
            .transpose()?
            .flatten();
        let second = fragment
            .other
            .as_deref()
            .map(FragmentPart::projected)
            .transpose()?
            .flatten();
        let discordant = fragment.other.is_some();
        match (first, second) {
            (Some(a), Some(b)) => emit(&[a, b], fragment.hits, discordant, memory)?,
            (Some(a), None) | (None, Some(a)) => emit(&[a], fragment.hits, discordant, memory)?,
            (None, None) => {}
        }
        *memory += reusable;
        table_bytes += 320;
    }
    *memory += table_bytes;
    Ok(())
}

#[derive(Default)]
struct Group {
    name: String,
    templates: Templates,
}

// Numeric runs are compared by significant length before their digits.
// Keep equally ranked names in one batch, but group exact QNAMEs separately.
fn natural_order(mut a: &[u8], mut b: &[u8]) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    fn digits(s: &[u8]) -> (&[u8], &[u8]) {
        let n = s.iter().take_while(|x| x.is_ascii_digit()).count();
        let first = s[..n].iter().position(|&x| x != b'0').unwrap_or(n);
        (&s[first..n], &s[n..])
    }
    while let (Some(&x), Some(&y)) = (a.first(), b.first()) {
        if x.is_ascii_digit() && y.is_ascii_digit() {
            let (left, rest) = digits(a);
            let (right, tail) = digits(b);
            let order = left.len().cmp(&right.len()).then_with(|| left.cmp(right));
            if order != Ordering::Equal {
                return order;
            }
            a = rest;
            b = tail;
        } else {
            if x != y {
                return x.cmp(&y);
            }
            a = &a[1..];
            b = &b[1..];
        }
    }
    a.len().cmp(&b.len())
}

impl Group {
    fn advance(
        &mut self,
        natural: bool,
        name: &str,
        memory: &mut usize,
        emit: &mut UnitVisitor<'_>,
    ) -> Result<(), Error> {
        let order = if natural {
            natural_order(name.as_bytes(), self.name.as_bytes())
        } else {
            name.cmp(self.name.as_str())
        };
        match order {
            std::cmp::Ordering::Less => {
                return Err(invalid(if natural {
                    "fragment queryname input is out of natural order"
                } else {
                    "fragment queryname input is out of bytewise order"
                }));
            }
            std::cmp::Ordering::Greater => {
                emit_group(&mut self.templates, memory, emit)?;
                *memory = (*memory + self.name.len())
                    .checked_sub(name.len())
                    .ok_or_else(|| invalid("fragment queryname exceeds --memory-limit"))?;
                self.name = name.to_owned();
            }
            std::cmp::Ordering::Equal => {}
        }
        Ok(())
    }
}

#[derive(Default)]
struct CoordinateOrder {
    completed: std::collections::HashSet<String>,
    current: String,
    start: u64,
}

impl CoordinateOrder {
    fn observe(&mut self, name: &str, start: u64, memory: &mut usize) -> Result<(), Error> {
        if self.current == name {
            if self.start > start {
                return Err(invalid("fragment coordinate input is out of order"));
            }
        } else {
            if self.completed.contains(name) {
                return Err(invalid(
                    "fragment coordinate input revisits a closed reference",
                ));
            }
            *memory = memory
                .checked_sub(112 + name.len())
                .ok_or_else(|| invalid("fragment coordinate dictionary exceeds --memory-limit"))?;
            let previous = std::mem::replace(&mut self.current, name.to_owned());
            if !previous.is_empty() {
                self.completed.insert(previous);
            }
        }
        self.start = start;
        Ok(())
    }
}

pub(super) enum Source<'a> {
    Sam(&'a str),
    #[cfg(feature = "alignment")]
    Binary(&'a mut kira_intervals::alignment::AlignmentReader),
}

pub(super) fn visit(
    args: &Args,
    path: &str,
    text: bool,
    multi: bool,
    memory: &mut usize,
    mut emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    visit_units(args, path, text, multi, memory, |features, _, _, memory| {
        for feature in features {
            emit(*feature, memory)?;
        }
        Ok(())
    })
    .map(|_| ())
}

pub(super) fn visit_units(
    args: &Args,
    path: &str,
    text: bool,
    multi: bool,
    memory: &mut usize,
    mut emit: impl FnMut(&[Feature<'_>], Option<u32>, bool, &mut usize) -> Result<(), Error>,
) -> Result<f64, Error> {
    if text {
        return visit_input(args, Source::Sam(path), multi, memory, None, &mut emit);
    }
    #[cfg(not(feature = "alignment"))]
    {
        Err(invalid(
            "coverage from BAM/CRAM requires the alignment feature",
        ))
    }
    #[cfg(feature = "alignment")]
    {
        let mut input = super::alignment::alignment_input(path, args)?;
        visit_input(
            args,
            Source::Binary(&mut input),
            multi,
            memory,
            None,
            &mut emit,
        )
    }
}

pub(super) fn visit_with_policy(
    args: &Args,
    source: Source<'_>,
    memory: &mut usize,
    blocks: BlockPolicy,
    mut emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    visit_input(
        args,
        source,
        false,
        memory,
        Some(blocks),
        &mut |features, _, _, memory| {
            for feature in features {
                emit(*feature, memory)?;
            }
            Ok(())
        },
    )
    .map(|_| ())
}

fn visit_input(
    args: &Args,
    source: Source<'_>,
    multi: bool,
    memory: &mut usize,
    blocks_policy: Option<BlockPolicy>,
    emit: &mut UnitVisitor<'_>,
) -> Result<f64, Error> {
    let policy = Policy::new(args, multi)?;
    let split = args.has("-split");
    let whole_template = multi && args.get("--fragment-scope") == Some("template");
    let loci = args.get("--multimapping") == Some("loci");
    let read_nh = multi
        && (args.has("--multimapping")
            || args.has("--missing-nh")
            || args.has("--assignment-summary"));
    if args.has("--fragment-order") && !policy.fragments {
        return Err(invalid("--fragment-order requires --unit fragment"));
    }
    let mode = args.get("--fragment-order").unwrap_or("arbitrary");
    if args.has("--tmp-dir") && !matches!(mode, "external" | "coordinate") {
        return Err(invalid(
            "--tmp-dir requires external or coordinate fragment grouping",
        ));
    }
    let initial = *memory;
    let mut active = args.memory().empty(Class::Active);
    let mut pending = Group::default();
    let mut runs = match mode {
        "arbitrary" | "queryname" | "natural" | "lexicographical" => None,
        "external" | "coordinate" => Some(Runs::new(args, memory)?),
        _ => {
            return Err(invalid(
                "--fragment-order expects arbitrary, queryname, natural, lexicographical, external or coordinate",
            ));
        }
    };
    active
        .resize(initial - *memory)
        .map_err(|_| invalid("fragment grouping exceeds shared --memory-limit"))?;
    let mut coordinates = CoordinateOrder::default();
    let mut accept = |natural: bool,
                      feature: Feature<'_>,
                      name: &str,
                      group: &str,
                      raw_contig: &str,
                      flags: u16,
                      hits: Option<u32>,
                      locus: Option<u32>|
     -> Result<(), Error> {
        if mode == "coordinate" {
            coordinates.observe(raw_contig, feature.span.start(), memory)?;
        }
        if matches!(mode, "queryname" | "natural" | "lexicographical") && name != "*" {
            pending.advance(
                mode == "natural" || (mode == "queryname" && natural),
                name,
                memory,
                emit,
            )?;
        }
        let locus = if loci {
            let nh = hits.ok_or_else(|| invalid("locus grouping requires NH"))?;
            let hi = locus
                .or((nh == 1).then_some(1))
                .ok_or_else(|| invalid("multiple loci require HI"))?;
            if hi == 0 {
                return Err(invalid("HI must be positive"));
            }
            hi
        } else {
            0
        };
        if !policy.fragments || (flags & 1 == 0 && !loci) {
            return emit(&[feature], hits, false, memory);
        }
        let mate = if flags & 1 == 0 { 1 } else { flags & 0xc0 };
        if name == "*" || !matches!(mate, 1 | 0x40 | 0x80) {
            return Err(invalid(
                "fragment mode requires named primary pairs with first/last flags",
            ));
        }
        if let Some(runs) = &mut runs {
            runs.push(feature, name, group, mate, hits, locus)?;
        } else {
            collect(
                &mut pending.templates,
                feature,
                Mate {
                    name,
                    group,
                    slot: mate,
                    locus,
                    hits,
                },
                whole_template,
                memory,
            )?;
        }
        active
            .resize(initial - *memory)
            .map_err(|_| invalid("fragment grouping exceeds shared --memory-limit"))
    };
    match source {
        Source::Sam(path) => {
            let (reader, format) = args.reader(path, "--b-format")?;
            if format != Format::Sam {
                return Err(invalid("fragment grouping requires SAM, BAM or CRAM"));
            }
            let blocks_policy = blocks_policy.or(split.then_some(BlockPolicy::SPLICED));
            reader.visit_sam(blocks_policy, |row, sam, blocks, natural| {
                let flags = sam.flags;
                let mapq = sam
                    .mapq
                    .parse::<u8>()
                    .map_err(|_| invalid("invalid SAM MAPQ"))?;
                if !policy.accepts(flags, Some(mapq)) {
                    return Ok(());
                }
                let tags = sam.tags.split('\t');
                let hits = if read_nh {
                    text_hits(tags.clone())?
                } else {
                    None
                };
                let locus = if loci {
                    let mut hi = tags.clone().filter(|t| t.starts_with("HI:"));
                    let index = hi
                        .next()
                        .map(|t| {
                            t.strip_prefix("HI:i:")
                                .and_then(|n| n.parse::<u32>().ok())
                                .ok_or_else(|| invalid("invalid HI tag"))
                        })
                        .transpose()?;
                    if hi.next().is_some() {
                        return Err(invalid("duplicate HI tag"));
                    }
                    index
                } else {
                    None
                };
                accept(
                    natural,
                    Feature {
                        contig: row.contig,
                        strand: row.strand,
                        span: row.interval,
                        blocks: BlockedInterval::new(&row.interval, blocks).parts,
                    },
                    sam.name,
                    sam.group.unwrap_or(""),
                    sam.reference,
                    flags,
                    hits,
                    locus,
                )
            })?;
        }
        #[cfg(feature = "alignment")]
        Source::Binary(input) => {
            use noodles_sam::header::record::value::map::header::tag::SUBSORT_ORDER;
            let natural = input
                .header()
                .header()
                .and_then(|h| h.other_fields().get(&SUBSORT_ORDER))
                .is_some_and(|ss| ss == "queryname:natural");
            let mut blocks = Vec::new();
            while let Some((header, record)) = input.next_record()? {
                let Some(read) = kira_intervals::alignment::Alignment::from_record(header, record)?
                else {
                    continue;
                };
                let flags = read.flags.bits();
                if !policy.accepts(flags, read.mapping_quality) {
                    continue;
                }
                let hits = if read_nh {
                    use noodles_sam::alignment::record::data::field::Tag;
                    record
                        .data()
                        .get(&Tag::ALIGNMENT_HIT_COUNT)
                        .map(|v| validated_hits(v.as_int()))
                        .transpose()?
                } else {
                    None
                };
                let locus = if loci {
                    use noodles_sam::alignment::record::data::field::Tag;
                    record
                        .data()
                        .get(&Tag::HIT_INDEX)
                        .map(|v| {
                            v.as_int()
                                .and_then(|n| u32::try_from(n).ok())
                                .ok_or_else(|| invalid("invalid HI tag"))
                        })
                        .transpose()?
                } else {
                    None
                };
                let span = read.interval();
                let parts = if let Some(policy) = blocks_policy {
                    blocks.clear();
                    blocks.extend(read.project(policy));
                    &blocks[..]
                } else if split {
                    blocks.clear();
                    blocks.extend(read.blocks(false));
                    &blocks[..]
                } else {
                    std::slice::from_ref(&span)
                };
                accept(
                    natural,
                    Feature {
                        contig: args.references.canonical(read.contig),
                        strand: read.strand,
                        span,
                        blocks: parts,
                    },
                    read.name,
                    read.read_group.unwrap_or(""),
                    read.contig,
                    flags,
                    hits,
                    locus,
                )?;
            }
        }
    }
    if mode == "coordinate" {
        if !coordinates.current.is_empty() {
            *memory += coordinates.current.len() + 112;
        }
        for contig in coordinates.completed {
            *memory += contig.len() + 112;
        }
    }
    if let Some(runs) = runs {
        runs.finish(args, memory, |record: PairRecord, memory| {
            pending.advance(false, &record.name, memory, emit)?;
            collect(
                &mut pending.templates,
                record.feature()?,
                Mate {
                    name: &record.name,
                    group: &record.group,
                    slot: record.mate,
                    locus: record.locus,
                    hits: record.hits,
                },
                whole_template,
                memory,
            )?;
            active
                .resize(initial - *memory)
                .map_err(|_| invalid("fragment grouping exceeds shared --memory-limit"))
        })?;
    }
    let bytes = pending.name.len();
    emit_group(&mut pending.templates, memory, emit)?;
    *memory += bytes;
    Ok(pending.templates.missing_weight)
}

fn validated_hits(value: Option<i64>) -> Result<u32, Error> {
    value
        .and_then(|n| u32::try_from(n).ok())
        .filter(|&n| n != 0)
        .ok_or_else(|| invalid("NH tag must be a positive integer"))
}

fn text_hits<'a>(mut tags: impl Iterator<Item = &'a str>) -> Result<Option<u32>, Error> {
    let Some(tag) = tags.find(|tag| tag.starts_with("NH:")) else {
        return Ok(None);
    };
    if tags.any(|tag| tag.starts_with("NH:")) {
        return Err(invalid("duplicate SAM NH tag"));
    }
    validated_hits(tag.strip_prefix("NH:i:").and_then(|n| n.parse().ok())).map(Some)
}
