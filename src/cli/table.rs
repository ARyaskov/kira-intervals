//! Project interval tables by named columns rather than positional inference.
use super::*;
use kira_intervals::Strand;

fn columns(kind: &str) -> Result<Option<[&'static str; 4]>, Error> {
    match kind {
        "bed" => Ok(None),
        "bioframe" => Ok(Some(["chrom", "start", "end", "strand"])),
        "pyranges" => Ok(Some(["Chromosome", "Start", "End", "Strand"])),
        _ => Err(invalid("expected bed, bioframe or pyranges")),
    }
}

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let from = columns(args.require("--from")?)?;
    let to = columns(args.require("--to")?)?;
    let inclusive = match args.require("--coordinates")? {
        "bed" => false,
        "hts" => true,
        _ => return Err(invalid("--coordinates expects bed or hts for the table")),
    };
    if from.is_none() == to.is_none() {
        return Err(invalid("table requires exactly one BED side"));
    }
    let path = args.require("-i")?;
    if let Some(header) = to {
        let input = args.configured_reader(open_text(path, args.buffer()?)?, Format::Bed)?;
        writeln!(out, "{}", header.join("\t"))?;
        return input.visit_views(|entry| {
            if let EntryView::Record(row) = entry {
                if inclusive && row.interval.is_empty() {
                    return Err(invalid("empty intervals have no inclusive representation"));
                }
                let start = row.interval.start() + u64::from(inclusive);
                let strand = match row.strand {
                    Strand::Plus => "+",
                    Strand::Minus => "-",
                    Strand::Unknown => ".",
                };
                writeln!(
                    out,
                    "{}\t{start}\t{}\t{strand}",
                    row.contig,
                    row.interval.end()
                )?;
            }
            Ok(())
        });
    }
    let mut lines = native::rows(args, path)?;
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| invalid("expected a table header"))?;
    let mut positions = HashMap::new();
    for (index, key) in header.split('\t').enumerate() {
        if key.is_empty() || positions.insert(key, index).is_some() {
            return Err(invalid("duplicate or empty table column"));
        }
    }
    let [chrom, start, end, strand] = from.unwrap();
    let required = |key: &str| {
        positions
            .get(key)
            .copied()
            .ok_or_else(|| invalid(format!("missing table column {key}")))
    };
    let (chrom, start, end) = (required(chrom)?, required(start)?, required(end)?);
    let strand = positions.get(strand).copied();
    for line in lines {
        let line = line?;
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() != positions.len() {
            return Err(invalid("table width differs from header"));
        }
        let number = |i: usize| {
            fields[i]
                .parse::<u64>()
                .map_err(|_| invalid("invalid table coordinate"))
        };
        let (start, end) = (number(start)?, number(end)?);
        let interval = if inclusive {
            Interval::from_inclusive(start, end)?
        } else {
            Interval::new(start, end)?
        };
        let name = args.references.canonical(fields[chrom]);
        if name.is_empty() || name.starts_with('#') || name.chars().any(char::is_whitespace) {
            return Err(invalid("invalid BED contig"));
        }
        if let Some(i) = strand {
            if !matches!(fields[i], "+" | "-" | ".") {
                return Err(invalid("invalid table strand"));
            }
            writeln!(
                out,
                "{name}\t{}\t{}\t.\t0\t{}",
                interval.start(),
                interval.end(),
                fields[i]
            )?;
        } else {
            bed(out, name, interval)?;
        }
    }
    Ok(())
}
