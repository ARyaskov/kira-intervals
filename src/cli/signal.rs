//! Base-weighted summaries over original (non-zoom) BigWig records.
use super::*;
use bigtools::{BBIFileRead, BigWigRead};

#[derive(Default)]
struct Summary {
    covered: u64,
    integral: f64,
    correction: f64,
    min: f64,
    max: f64,
    mean: f64,
    squared_deviation: f64,
}

impl Summary {
    fn add(&mut self, span: Interval, value: f32, moments: bool) -> Result<(), Error> {
        if !value.is_finite() {
            return Err(invalid("nonfinite BigWig signal"));
        }
        let value = f64::from(value);
        let weight = span.len() as f64;
        let x = value * weight;
        let next = self.integral + x;
        self.correction += if self.integral.abs() >= x.abs() {
            (self.integral - next) + x
        } else {
            (x - next) + self.integral
        };
        self.integral = next;
        let first = self.covered == 0;
        self.covered += span.len();
        if moments {
            if first {
                self.min = value;
                self.max = value;
                self.mean = value;
            } else {
                self.min = self.min.min(value);
                self.max = self.max.max(value);
                let delta = value - self.mean;
                self.mean += delta * weight / self.covered as f64;
                self.squared_deviation +=
                    delta * delta * weight * (self.covered - span.len()) as f64
                        / self.covered as f64;
            }
        }
        Ok(())
    }

    fn write(
        &self,
        out: Output<'_>,
        payload: &str,
        domain: u64,
        moments: bool,
    ) -> Result<(), Error> {
        let sum = self.integral + self.correction;
        write!(out, "{payload}\t{}\t{sum}", self.covered)?;
        if self.covered == 0 {
            write!(out, "\t.")?;
        } else {
            write!(out, "\t{}", sum / self.covered as f64)?;
        }
        if domain == 0 {
            write!(out, "\t.")?;
        } else {
            write!(out, "\t{}", sum / domain as f64)?;
        }
        if moments {
            if self.covered == 0 {
                write!(out, "\t.\t.\t.")?;
            } else {
                write!(
                    out,
                    "\t{}\t{}\t{}",
                    self.min,
                    self.max,
                    self.squared_deviation / self.covered as f64
                )?;
            }
        }
        writeln!(out)?;
        Ok(())
    }
}

fn visit_runs<R: BBIFileRead>(
    file: &mut BigWigRead<R>,
    chrom: &str,
    span: Interval,
    mut visit: impl FnMut(Interval, f32) -> Result<(), Error>,
) -> Result<(), Error> {
    if span.is_empty() {
        return Ok(());
    }
    let mut previous = span.start();
    let values = file
        .get_interval(chrom, span.start() as u32, span.end() as u32)
        .map_err(|e| invalid(format!("BigWig query failed: {e}")))?;
    for item in values {
        let value = item.map_err(|e| invalid(format!("BigWig decode failed: {e}")))?;
        let source = Interval::new(value.start.into(), value.end.into())?;
        let Some(part) = span.intersection(source) else {
            continue;
        };
        if part.start() < previous {
            return Err(invalid("overlapping or unordered BigWig signal"));
        }
        previous = part.end();
        visit(part, value.value)?;
    }
    Ok(())
}

struct SignalTile<'a> {
    width: u64,
    key: Option<(&'a str, u64)>,
    runs: Vec<(Interval, f32)>,
    _charge: Reservation,
}

impl<'a> SignalTile<'a> {
    fn new(args: &Args, sorted: bool) -> Result<Self, Error> {
        let entry = size_of::<(Interval, f32)>();
        let width = if sorted {
            (args.memory().available() / (4 * entry)).min(16_384)
        } else {
            0
        };
        let charge = args.memory().reserve(Class::Scratch, width * entry)?;
        let mut runs = Vec::new();
        runs.try_reserve_exact(width)
            .map_err(|_| invalid("cannot reserve signal tile"))?;
        Ok(Self {
            width: width as u64,
            key: None,
            runs,
            _charge: charge,
        })
    }

    fn visit<R: BBIFileRead>(
        &mut self,
        file: &mut BigWigRead<R>,
        chrom: &'a str,
        reference_length: u64,
        span: Interval,
        mut visit: impl FnMut(Interval, f32) -> Result<(), Error>,
    ) -> Result<(), Error> {
        if self.width == 0 || span.len() > self.width {
            return visit_runs(file, chrom, span, visit);
        }
        let mut position = span.start();
        while position < span.end() {
            let start = position / self.width * self.width;
            let end = (start + self.width).min(reference_length);
            if self.key != Some((chrom, start)) {
                self.runs.clear();
                visit_runs(
                    file,
                    chrom,
                    Interval::new(start, end)?,
                    |interval, value| {
                        self.runs.push((interval, value));
                        Ok(())
                    },
                )?;
                self.key = Some((chrom, start));
            }
            let first = self.runs.partition_point(|(run, _)| run.end() <= position);
            let extent = Interval::new(position, end.min(span.end()))?;
            for &(run, value) in &self.runs[first..] {
                if run.start() >= extent.end() {
                    break;
                }
                if let Some(part) = run.intersection(extent) {
                    visit(part, value)?;
                }
            }
            position = extent.end();
        }
        Ok(())
    }
}

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    use kira_intervals::{
        blocks::{BlockedInterval, Blocks},
        formats::RecordView,
    };

    let a = args.require("-a")?;
    let b = args.require("-b")?;
    if matches!(b, "-" | "stdin") {
        return Err(invalid("signal requires a local BigWig file"));
    }
    let mut file =
        BigWigRead::open_file(b).map_err(|e| invalid(format!("cannot open BigWig: {e}")))?;
    let sorted = args.has("--sorted");
    let split = args.has("-split");
    let moments = args.has("--moments");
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
    let mut previous = None;
    let mut tile = SignalTile::new(args, sorted)?;
    let mut emit = |row: RecordView<'_>, parts: Option<&Blocks>| -> Result<(), Error> {
        let (name, (chrom, length)) = names
            .get_key_value(row.contig)
            .ok_or_else(|| invalid(format!("unknown BigWig contig {:?}", row.contig)))?;
        if row.interval.end() > u64::from(*length) {
            return Err(invalid("target exceeds BigWig contig length"));
        }
        if sorted {
            let key = (name, row.interval.start());
            if previous.is_some_and(|prior| prior > key) {
                return Err(invalid("signal --sorted targets are out of order"));
            }
            previous = Some(key);
        }
        let target = BlockedInterval::new(&row.interval, parts);
        let mut result = Summary::default();
        for &part in target.parts {
            tile.visit(&mut file, chrom, u64::from(*length), part, |span, value| {
                result.add(span, value, moments)
            })?;
        }
        result.write(out, row.payload, target.length, moments)
    };
    let reader = args.reader(a, "--a-format")?.0;
    if split {
        for row in reader.projected(true) {
            let (row, parts) = row?;
            emit((&row).into(), parts.as_ref())?;
        }
        Ok(())
    } else {
        reader.visit_views(|entry| {
            if let EntryView::Record(row) = entry {
                emit(row, None)?;
            }
            Ok(())
        })
    }
}
