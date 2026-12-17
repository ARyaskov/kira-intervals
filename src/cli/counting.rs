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

struct Fragment {
    mates: u16,
    strand: Strand,
    blocks: Vec<Interval>,
}

pub(super) struct Feature<'a> {
    pub contig: &'a str,
    pub strand: Strand,
    pub span: Interval,
    pub blocks: &'a [Interval],
}

type Templates = HashMap<(String, String, String), Fragment>;

fn collect(
    templates: &mut Templates,
    feature: Feature<'_>,
    name: &str,
    group: &str,
    mate: u16,
    memory: &mut usize,
) -> Result<(), Error> {
    let key = (feature.contig.to_owned(), group.to_owned(), name.to_owned());
    let entry = templates.entry(key);
    let overhead = match &entry {
        std::collections::hash_map::Entry::Vacant(_) => {
            256 + name.len() + group.len() + feature.contig.len()
        }
        _ => 0,
    };
    let cost = feature
        .blocks
        .len()
        .saturating_mul(BLOCK_COST)
        .saturating_add(overhead);
    *memory = memory
        .checked_sub(cost)
        .ok_or_else(|| invalid("fragment grouping exceeds --memory-limit"))?;
    let fragment = entry.or_insert_with(|| Fragment {
        mates: 0,
        strand: feature.strand,
        blocks: Vec::new(),
    });
    if fragment.mates & mate != 0 {
        return Err(invalid(format!(
            "ambiguous primary mate for template {name:?}"
        )));
    }
    if mate == 0x40 {
        fragment.strand = feature.strand;
    }
    fragment.mates |= mate;
    fragment.blocks.extend_from_slice(feature.blocks);
    Ok(())
}

fn emit_group(
    templates: &mut Templates,
    memory: &mut usize,
    emit: &mut impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut table_bytes = 0;
    for ((contig, group, name), fragment) in std::mem::take(templates) {
        let reusable = contig.len() + group.len() + name.len() + fragment.blocks.len() * BLOCK_COST;
        let blocks = merge(fragment.blocks, 0);
        if let (Some(first), Some(last)) = (blocks.first(), blocks.last()) {
            let span = Interval::new(first.start(), last.end())?;
            emit(
                Feature {
                    contig: &contig,
                    strand: fragment.strand,
                    span,
                    blocks: &blocks,
                },
                memory,
            )?;
        }
        *memory += reusable;
        table_bytes += 256;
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
        emit: &mut impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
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
    emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    if text {
        return visit_input(args, Source::Sam(path), multi, memory, None, emit);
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
        visit_input(args, Source::Binary(&mut input), multi, memory, None, emit)
    }
}

pub(super) fn visit_with_policy(
    args: &Args,
    source: Source<'_>,
    memory: &mut usize,
    blocks: BlockPolicy,
    emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    visit_input(args, source, false, memory, Some(blocks), emit)
}

fn visit_input(
    args: &Args,
    source: Source<'_>,
    multi: bool,
    memory: &mut usize,
    blocks_policy: Option<BlockPolicy>,
    mut emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    let policy = Policy::new(args, multi)?;
    let split = args.has("-split");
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
                      flags: u16|
     -> Result<(), Error> {
        if mode == "coordinate" {
            coordinates.observe(raw_contig, feature.span.start(), memory)?;
        }
        if mode == "queryname" && name != "*" {
            pending.advance(name, memory, &mut emit)?;
        }
        if !policy.fragments || flags & 1 == 0 {
            return emit(feature, memory);
        }
        let mate = flags & 0xc0;
        if name == "*" || !matches!(mate, 0x40 | 0x80) {
            return Err(invalid(
                "fragment mode requires named primary pairs with first/last flags",
            ));
        }
        if let Some(runs) = &mut runs {
            runs.push(feature, name, group, mate)?;
        } else {
            collect(&mut pending.templates, feature, name, group, mate, memory)?;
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
                let group = fields
                    .skip(5)
                    .find_map(|s| s.strip_prefix("RG:Z:"))
                    .unwrap_or("");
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
                )?;
            }
        }
        #[cfg(feature = "alignment")]
        Source::Binary(input) => {
            let mut blocks = Vec::new();
            while let Some(read) = input.next_mapped()? {
                let flags = read.flags.bits();
                if !policy.accepts(flags, read.mapping_quality) {
                    continue;
                }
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
            pending.advance(&record.name, memory, &mut emit)?;
            collect(
                &mut pending.templates,
                record.feature()?,
                &record.name,
                &record.group,
                record.mate,
                memory,
            )?;
            active
                .resize(initial - *memory)
                .map_err(|_| invalid("fragment grouping exceeds shared --memory-limit"))
        })?;
    }
    let bytes = pending.name.len();
    emit_group(&mut pending.templates, memory, &mut emit)?;
    *memory += bytes;
    Ok(())
}
