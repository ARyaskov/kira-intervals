//! Project interval tables by named columns rather than positional inference.
use super::*;
use kira_intervals::Strand;

fn columns(kind: &str) -> Result<Option<[&'static str; 4]>, Error> {
    match kind {
        "bed" => Ok(None),
        "bioframe" => Ok(Some(["chrom", "start", "end", "strand"])),
        "pyranges" => Ok(Some(["Chromosome", "Start", "End", "Strand"])),
        "genomicranges" => Ok(Some(["seqnames", "start", "end", "strand"])),
        _ => Err(invalid("expected bed, bioframe, pyranges or genomicranges")),
    }
}

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let from = columns(args.require("--from")?)?;
    let to = columns(args.require("--to")?)?;
    let schema = match args.get("--schema") {
        None | Some("geometry") => false,
        Some("bed-v1") => true,
        _ => return Err(invalid("--schema expects geometry or bed-v1")),
    };
    let coordinates = args.require("--coordinates")?;
    let inclusive = match coordinates {
        "bed" => false,
        "hts" => true,
        _ => return Err(invalid("--coordinates expects bed or hts for the table")),
    };
    if from.is_none() == to.is_none() {
        return Err(invalid("table requires exactly one BED side"));
    }
    if ["--to", "--from"]
        .into_iter()
        .any(|key| args.get(key) == Some("genomicranges"))
        && !inclusive
    {
        return Err(invalid("genomicranges requires --coordinates hts"));
    }
    let path = args.require("-i")?;
    if let Some(header) = to {
        let input = args.configured_reader(open_text(path, args.buffer()?)?, Format::Bed)?;
        write!(out, "{}", header.join("\t"))?;
        if schema {
            for (_, column) in BED_V1_FIELDS {
                write!(out, "\t{column}")?;
            }
            write!(out, "\tKiraBedWidthV1\tKiraCoordinatesV1\tKiraBedExtraV1")?;
        }
        writeln!(out)?;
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
                let strand = if strand == "." && header[0] == "seqnames" {
                    "*"
                } else {
                    strand
                };
                write!(
                    out,
                    "{}\t{start}\t{}\t{strand}",
                    row.contig,
                    row.interval.end()
                )?;
                if schema {
                    write_bed_metadata(out, row.payload, coordinates)?;
                }
                writeln!(out)?;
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
    let genomicranges = chrom == "seqnames";
    let required = |key: &str| {
        positions
            .get(key)
            .copied()
            .ok_or_else(|| invalid(format!("missing table column {key}")))
    };
    let (chrom, start, end) = (required(chrom)?, required(start)?, required(end)?);
    let strand = positions.get(strand).copied();
    let metadata = if schema {
        Some(BedMetadata::read_header(required)?)
    } else {
        None
    };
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
        let orientation = strand.map_or(".", |i| fields[i]);
        let orientation = if orientation == "*" && genomicranges {
            "."
        } else {
            orientation
        };
        if let Some(metadata) = &metadata {
            metadata.write_bed(out, &fields, name, interval, orientation, coordinates)?;
        } else if strand.is_some() {
            if !matches!(orientation, "+" | "-" | ".") {
                return Err(invalid("invalid table strand"));
            }
            writeln!(
                out,
                "{name}\t{}\t{}\t.\t0\t{}",
                interval.start(),
                interval.end(),
                orientation
            )?;
        } else {
            bed(out, name, interval)?;
        }
    }
    Ok(())
}

// Column numbers are zero based and follow fixed BED column order.
const BED_V1_FIELDS: [(usize, &str); 9] = [
    (3, "KiraName"),
    (4, "KiraScore"),
    (5, "KiraBedStrand"),
    (6, "KiraThickStart"),
    (7, "KiraThickEnd"),
    (8, "KiraItemRgb"),
    (9, "KiraBlockCount"),
    (10, "KiraBlockSizes"),
    (11, "KiraBlockStarts"),
];

fn write_bed_metadata(out: Output<'_>, payload: &str, coordinates: &str) -> Result<(), Error> {
    let mut fields = payload.split('\t').enumerate();
    let mut previous = 0;
    let width = fields.clone().count();
    for (index, _) in BED_V1_FIELDS {
        let field = fields.nth(index - previous);
        write!(out, "\t{}", field.map_or("", |(_, field)| field))?;
        previous = index + 1;
    }
    write!(out, "\t{width}\t{coordinates}\t")?;
    if width > 12 {
        // A length prefix preserves empty and delimiter-containing extra fields.
        for (_, field) in fields {
            write!(out, "{}:{field}", field.len())?;
        }
    }
    Ok(())
}

struct BedMetadata {
    width: usize,
    coordinates: usize,
    extra: usize,
    standard: [(usize, usize); BED_V1_FIELDS.len()],
}

impl BedMetadata {
    fn read_header(required: impl Fn(&str) -> Result<usize, Error>) -> Result<Self, Error> {
        let mut standard = [(0, 0); BED_V1_FIELDS.len()];
        for (slot, (column, name)) in standard.iter_mut().zip(BED_V1_FIELDS) {
            *slot = (column, required(name)?);
        }
        Ok(Self {
            width: required("KiraBedWidthV1")?,
            coordinates: required("KiraCoordinatesV1")?,
            extra: required("KiraBedExtraV1")?,
            standard,
        })
    }

    fn write_bed(
        &self,
        out: Output<'_>,
        fields: &[&str],
        contig: &str,
        span: Interval,
        strand: &str,
        coordinates: &str,
    ) -> Result<(), Error> {
        if coordinates != fields[self.coordinates] {
            return Err(invalid("table coordinates disagree with bed-v1 metadata"));
        }
        // Every extra column requires at least the two bytes of an empty length prefix.
        let width = fields[self.width]
            .parse::<usize>()
            .ok()
            .filter(|&width| (3..=12 + fields[self.extra].len() / 2).contains(&width))
            .ok_or_else(|| invalid("invalid bed-v1 width"))?;
        let mut row = format!("{contig}\t{}\t{}", span.start(), span.end());
        let mut columns = self.standard.iter().copied();
        for index in 3..width.min(12) {
            row.push('\t');
            let (_, column) = columns.next().expect("complete bed-v1 column mapping");
            let field = match (index, strand, fields[column]) {
                (5, ".", "?") => "?",
                (5, orientation, _) => orientation,
                _ => fields[column],
            };
            row.push_str(field);
        }
        let mut extra = fields[self.extra];
        for _ in 12..width {
            let (length, rest) = extra
                .split_once(':')
                .ok_or_else(|| invalid("invalid bed-v1 extra field"))?;
            let length = length
                .parse::<usize>()
                .map_err(|_| invalid("invalid bed-v1 extra length"))?;
            let field = rest
                .get(..length)
                .ok_or_else(|| invalid("invalid bed-v1 extra field boundary"))?;
            row.push('\t');
            row.push_str(field);
            extra = &rest[length..];
        }
        if !extra.is_empty() || kira_intervals::formats::parse_record(&row, Format::Bed)?.is_none()
        {
            return Err(invalid("invalid bed-v1 row"));
        }
        writeln!(out, "{row}")?;
        Ok(())
    }
}
