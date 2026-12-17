//! Base-weighted summaries over original (non-zoom) BigWig records.
use super::*;
use bigtools::BigWigRead;

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let a = args.require("-a")?;
    let b = args.require("-b")?;
    if matches!(b, "-" | "stdin") {
        return Err(invalid("signal requires a local BigWig file"));
    }
    let mut file =
        BigWigRead::open_file(b).map_err(|e| invalid(format!("cannot open BigWig: {e}")))?;
    let mut names = HashMap::new();
    let mut held = args.memory().empty(Class::Index);
    for chrom in file.chroms() {
        let name = args.references.canonical(&chrom.name);
        args.references
            .declare(name, Some(chrom.length.into()), None)?;
        held.grow(128 + name.len() + chrom.name.len())?;
        if names
            .insert(name.to_owned(), (chrom.name.clone(), chrom.length))
            .is_some()
        {
            return Err(invalid("ambiguous BigWig contig after alias resolution"));
        }
    }
    args.reader(a, "--a-format")?.0.visit_views(|entry| {
        let EntryView::Record(row) = entry else {
            return Ok(());
        };
        let (chrom, length) = names
            .get(row.contig)
            .ok_or_else(|| invalid(format!("unknown BigWig contig {:?}", row.contig)))?;
        let span = row.interval;
        if span.end() > u64::from(*length) {
            return Err(invalid("target exceeds BigWig contig length"));
        }
        let mut covered = 0u64;
        let mut integral = 0f64;
        let mut error = 0f64;
        let mut previous = span.start();
        if !span.is_empty() {
            let values = file
                .get_interval(chrom, span.start() as u32, span.end() as u32)
                .map_err(|e| invalid(format!("BigWig query failed: {e}")))?;
            for item in values {
                let value = item.map_err(|e| invalid(format!("BigWig decode failed: {e}")))?;
                let source = Interval::new(value.start.into(), value.end.into())?;
                let Some(part) = span.intersection(source) else {
                    continue;
                };
                if part.start() < previous || !value.value.is_finite() {
                    return Err(invalid("overlapping, unordered or nonfinite BigWig signal"));
                }
                previous = part.end();
                covered += part.len();
                let x = f64::from(value.value) * part.len() as f64;
                let next = integral + x;
                error += if integral.abs() >= x.abs() {
                    (integral - next) + x
                } else {
                    (x - next) + integral
                };
                integral = next;
            }
        }
        let sum = integral + error;
        write!(out, "{}\t{covered}\t{sum}", row.payload)?;
        if covered == 0 {
            write!(out, "\t.")?;
        } else {
            write!(out, "\t{}", sum / covered as f64)?;
        }
        if span.is_empty() {
            writeln!(out, "\t.")?;
        } else {
            writeln!(out, "\t{}", sum / span.len() as f64)?;
        }
        Ok(())
    })
}
