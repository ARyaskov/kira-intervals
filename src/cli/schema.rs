use super::*;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct RecordSchema {
    format: Format,
    fields: usize,
    tsv: Option<TsvColumns>,
}

impl RecordSchema {
    pub(super) fn explicit_width(args: &Args) -> Result<Option<usize>, Error> {
        args.get("--b-fields")
            .map(|value| {
                value
                    .parse::<usize>()
                    .ok()
                    .filter(|&width| {
                        (1..=kira_intervals::formats::DEFAULT_MAX_LINE).contains(&width)
                    })
                    .ok_or_else(|| invalid("--b-fields must be a positive supported field count"))
            })
            .transpose()
    }

    pub(super) fn from_text(
        format: Format,
        tsv: TsvColumns,
        first: Option<&str>,
        declared: Option<usize>,
    ) -> Result<Self, Error> {
        let width = first.map(field_count);
        let schema = Self::new(format, width.or(declared), Some(tsv))?;
        schema.check_declared(declared)?;
        Ok(schema)
    }

    pub(super) fn from_index(
        index: &PersistentIndex,
        declared: Option<usize>,
    ) -> Result<Self, Error> {
        let (format, fields) = index
            .schema()
            .ok_or_else(|| invalid("indexed outer joins require a schema; rebuild the index"))?;
        if fields == 0 && index.record_count() > 0 {
            return Err(invalid(
                "indexed outer joins require a fixed-width B schema; mixed field counts cannot be overridden",
            ));
        }
        let width = if fields == 0 { declared } else { Some(fields) };
        let schema = Self::new(format, width, index.projection().and_then(|p| p.columns))?;
        schema.check_declared(declared)?;
        Ok(schema)
    }

    fn new(format: Format, fields: Option<usize>, tsv: Option<TsvColumns>) -> Result<Self, Error> {
        let fixed = match format {
            Format::Gff | Format::Gtf => Some(9),
            Format::BedGraph => Some(4),
            _ => None,
        };
        let fields = fields
            .or(fixed)
            .ok_or_else(|| invalid("empty B input has unknown schema width; pass --b-fields"))?;
        let tsv = if format == Format::Tsv {
            Some(tsv.ok_or_else(|| {
                invalid("indexed TSV schema lacks coordinate columns; rebuild the index")
            })?)
        } else {
            None
        };
        let minimum = match format {
            Format::Bed => 3,
            Format::Vcf => 8,
            Format::Sam => 11,
            Format::Tsv => {
                let c = tsv.expect("TSV column mapping");
                let largest = c.contig.max(c.start).max(c.end).max(c.strand.unwrap_or(0));
                largest
                    .checked_add(1)
                    .ok_or_else(|| invalid("TSV column number exceeds the field count"))?
            }
            Format::Gff | Format::Gtf | Format::BedGraph => fixed.expect("fixed-width format"),
        };
        if fields < minimum || fixed.is_some_and(|width| fields != width) {
            return Err(invalid(format!(
                "invalid B width {fields} for {format:?} schema"
            )));
        }
        Ok(Self {
            format,
            fields,
            tsv,
        })
    }

    fn check_declared(self, declared: Option<usize>) -> Result<(), Error> {
        if let Some(declared) = declared
            && declared != self.fields
        {
            return Err(invalid(format!(
                "--b-fields {declared} disagrees with B width {}",
                self.fields
            )));
        }
        Ok(())
    }

    pub(super) fn check(self, payload: &str) -> Result<(), Error> {
        let fields = field_count(payload);
        if fields != self.fields {
            return Err(invalid(format!(
                "mixed B field counts: expected {}, found {fields}",
                self.fields
            )));
        }
        Ok(())
    }

    pub(super) fn require_compatible(self, other: Self) -> Result<(), Error> {
        if self != other {
            return Err(invalid("incompatible B schemas in multi-file outer join"));
        }
        Ok(())
    }

    pub(super) fn write_null(self, out: Output<'_>) -> Result<(), Error> {
        for i in 0..self.fields {
            let value = match self.format {
                Format::Bed if matches!(i, 1 | 2 | 4) => "-1",
                Format::BedGraph if matches!(i, 1 | 2) => "-1",
                Format::Gff | Format::Gtf if matches!(i, 3 | 4) => "-1",
                Format::Vcf if i == 1 => "-1",
                Format::Tsv if self.tsv.is_some_and(|c| i == c.start || i == c.end) => "-1",
                Format::Sam => match i {
                    1 => "4",
                    3 | 7 | 8 => "0",
                    4 => "255",
                    0..=10 => "*",
                    _ => ".",
                },
                _ => ".",
            };
            write!(out, "\t{value}")?;
        }
        Ok(())
    }
}

fn field_count(payload: &str) -> usize {
    1 + payload.bytes().filter(|&byte| byte == b'\t').count()
}

pub(super) fn describe(index: &PersistentIndex, out: Output<'_>) -> Result<(), Error> {
    if let Some((format, fields)) = index.schema() {
        writeln!(out, "format\t{format:?}\nfields\t{fields}")?;
    }
    Ok(())
}
