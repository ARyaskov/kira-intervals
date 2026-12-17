//! Shared alignment filtering and fragment projection for coverage and multicov.
use super::*;
use kira_intervals::{Strand, algorithms::merge, formats::split_blocks};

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

/// Stream ordinary alignments immediately. Only fragment mode needs to retain
/// template identities across arbitrary input order. Charge retained keys and
/// blocks to the same budget as the caller's index and count matrix.
pub(super) fn visit(
    args: &Args,
    path: &str,
    text: bool,
    multi: bool,
    memory: &mut usize,
    mut emit: impl FnMut(Feature<'_>, &mut usize) -> Result<(), Error>,
) -> Result<(), Error> {
    let policy = Policy::new(args, multi)?;
    let split = args.has("-split");
    let mut templates: HashMap<(String, String, String), Fragment> = HashMap::new();
    let mut accept =
        |feature: Feature<'_>, name: &str, group: &str, flags: u16| -> Result<(), Error> {
            if !policy.fragments || flags & 1 == 0 {
                return emit(feature, memory);
            }
            let mate = flags & 0xc0;
            if name == "*" || !matches!(mate, 0x40 | 0x80) {
                return Err(invalid(
                    "fragment mode requires named primary pairs with first/last flags",
                ));
            }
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
        };
    if text {
        let (reader, _) = args.reader(path, "--b-format")?;
        for row in records(reader) {
            let row = row?;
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
            let group = fields
                .skip(6)
                .find_map(|s| s.strip_prefix("RG:Z:"))
                .unwrap_or("");
            let blocks;
            let parts = if split {
                blocks = split_blocks(&row, Format::Sam)?;
                &blocks[..]
            } else {
                std::slice::from_ref(&row.interval)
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
                flags,
            )?;
        }
    } else {
        #[cfg(not(feature = "alignment"))]
        return Err(invalid(
            "coverage from BAM/CRAM requires the alignment feature",
        ));
        #[cfg(feature = "alignment")]
        {
            let mut input = super::alignment::alignment_input(path, args)?;
            let mut blocks = Vec::new();
            while let Some(read) = input.next_mapped()? {
                let flags = read.flags.bits();
                if !policy.accepts(flags, read.mapping_quality) {
                    continue;
                }
                let span = read.interval();
                let parts = if split {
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
                    flags,
                )?;
            }
        }
    }
    for ((contig, group, name), fragment) in templates {
        // Keep the table allocation charged until the iterator drops. Reuse
        // each key and block allowance only after emitting the merged record.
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
    }
    Ok(())
}
