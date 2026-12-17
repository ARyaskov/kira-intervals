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
        if primary || args.has("--exclude-secondary") {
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

type Templates = HashMap<(String, String, String), Fragment>;
type UnitVisitor<'a> =
    dyn FnMut(&[Feature<'_>], Option<u32>, bool, &mut usize) -> Result<(), Error> + 'a;

struct Mate<'a> {
    name: &'a str,
    group: &'a str,
    slot: u16,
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
    let key = (
        key_contig.to_owned(),
        mate.group.to_owned(),
        mate.name.to_owned(),
    );
    let entry = templates.entry(key);
    let (overhead, combined) = match &entry {
        std::collections::hash_map::Entry::Vacant(_) => (
            320 + mate.name.len() + mate.group.len() + key_contig.len(),
            None,
        ),
        std::collections::hash_map::Entry::Occupied(entry) => {
            let fragment = entry.get();
            if fragment.mates & mate.slot != 0 {
                return Err(invalid(format!(
                    "ambiguous primary mate for template {:?}",
                    mate.name
                )));
            }
            (0, fragment.combined.as_ref())
        }
    };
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
    let fragment = entry.or_default();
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
    for ((contig, group, name), mut fragment) in std::mem::take(templates) {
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

impl Group {
    fn advance(
        &mut self,
        name: &str,
        memory: &mut usize,
        emit: &mut UnitVisitor<'_>,
    ) -> Result<(), Error> {
        match name.cmp(self.name.as_str()) {
            std::cmp::Ordering::Less => {
                return Err(invalid("fragment queryname input is out of bytewise order"));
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
}

pub(super) fn visit_units(
    args: &Args,
    path: &str,
    text: bool,
    multi: bool,
    memory: &mut usize,
    mut emit: impl FnMut(&[Feature<'_>], Option<u32>, bool, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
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
}

fn visit_input(
    args: &Args,
    source: Source<'_>,
    multi: bool,
    memory: &mut usize,
    blocks_policy: Option<BlockPolicy>,
    emit: &mut UnitVisitor<'_>,
) -> Result<(), Error> {
    let policy = Policy::new(args, multi)?;
    let split = args.has("-split");
    let whole_template = multi && args.get("--fragment-scope") == Some("template");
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
        "arbitrary" | "queryname" => None,
        "external" | "coordinate" => Some(Runs::new(args, memory)?),
        _ => {
            return Err(invalid(
                "--fragment-order expects arbitrary, queryname, external or coordinate",
            ));
        }
    };
    active
        .resize(initial - *memory)
        .map_err(|_| invalid("fragment grouping exceeds shared --memory-limit"))?;
    let mut coordinates = CoordinateOrder::default();
    let mut accept = |feature: Feature<'_>,
                      name: &str,
                      group: &str,
                      raw_contig: &str,
                      flags: u16,
                      hits: Option<u32>|
     -> Result<(), Error> {
        if mode == "coordinate" {
            coordinates.observe(raw_contig, feature.span.start(), memory)?;
        }
        if mode == "queryname" && name != "*" {
            pending.advance(name, memory, emit)?;
        }
        if !policy.fragments || flags & 1 == 0 {
            return emit(&[feature], hits, false, memory);
        }
        let mate = flags & 0xc0;
        if name == "*" || !matches!(mate, 0x40 | 0x80) {
            return Err(invalid(
                "fragment mode requires named primary pairs with first/last flags",
            ));
        }
        if let Some(runs) = &mut runs {
            runs.push(feature, name, group, mate, hits)?;
        } else {
            collect(
                &mut pending.templates,
                feature,
                Mate {
                    name,
                    group,
                    slot: mate,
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
            for item in reader.projected(split && blocks_policy.is_none()) {
                let (row, blocks) = item?;
                let mut fields = row.payload.split('\t');
                let name = fields.next().unwrap_or("*");
                let flags = fields
                    .next()
                    .and_then(|n| n.parse().ok())
                    .ok_or_else(|| invalid("invalid SAM FLAG"))?;
                let mapq = fields
                    .nth(2)
                    .and_then(|n| n.parse().ok())
                    .ok_or_else(|| invalid("invalid SAM MAPQ"))?;
                if !policy.accepts(flags, Some(mapq)) {
                    continue;
                }
                let cigar = fields.next().ok_or_else(|| invalid("missing SAM CIGAR"))?;
                let mut tags = fields.skip(5);
                let hits = if read_nh {
                    text_hits(tags.clone())?
                } else {
                    None
                };
                let group = tags.find_map(|s| s.strip_prefix("RG:Z:")).unwrap_or("");
                let projected;
                let parts = if let Some(policy) = blocks_policy {
                    projected =
                        kira_intervals::formats::sam_blocks(cigar, row.interval.start(), policy)?;
                    projected.as_slice()
                } else {
                    BlockedInterval::new(&row.interval, blocks.as_ref()).parts
                };
                accept(
                    Feature {
                        contig: &row.contig,
                        strand: row.strand,
                        span: row.interval,
                        blocks: parts,
                    },
                    name,
                    group,
                    if mode == "coordinate" {
                        row.payload.split('\t').nth(2).unwrap_or(&row.contig)
                    } else {
                        &row.contig
                    },
                    flags,
                    hits,
                )?;
            }
        }
        #[cfg(feature = "alignment")]
        Source::Binary(input) => {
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
            pending.advance(&record.name, memory, emit)?;
            collect(
                &mut pending.templates,
                record.feature()?,
                Mate {
                    name: &record.name,
                    group: &record.group,
                    slot: record.mate,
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
    Ok(())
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
