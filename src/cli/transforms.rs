use super::*;
use kira_intervals::{Strand, algorithms::merge};
use std::{
    collections::VecDeque,
    hash::{BuildHasher, Hasher, RandomState},
    io::Read,
    ops::Range,
};

mod annotation;
use annotation::{AnnotationOutput, Models};

pub(super) fn run(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    match command {
        "slop" | "flank" | "shift" => resize(command, args, out),
        "makewindows" => make_windows(args, out),
        "sample" => sample(args, out),
        "random" | "shuffle" => randomize(command, args, out),
        _ => Err(invalid(format!("unsupported transformation {command:?}"))),
    }
}

/// Read a genome sizes table or the first two columns of a FASTA index.
pub(super) fn genome(args: &Args, path: &str) -> Result<Vec<(String, u64)>, Error> {
    const MAX_LINE: u64 = 64 * 1024;
    let mut source = open_text(path, args.buffer()?)?;
    let mut genome = Vec::new();
    let mut seen = BTreeSet::new();
    let mut line = String::new();
    let mut number = 0;
    let mut remaining = args.budget.remaining;
    loop {
        line.clear();
        let bytes = source.by_ref().take(MAX_LINE + 1).read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        number += 1;
        if bytes as u64 > MAX_LINE {
            return Err(invalid(format!(
                "genome line {number} exceeds {MAX_LINE} bytes"
            )));
        }
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut fields = line.split_whitespace();
        let name = fields
            .next()
            .ok_or_else(|| invalid("missing genome contig name"))?;
        let length = fields
            .next()
            .and_then(|value| value.parse::<u64>().ok())
            .ok_or_else(|| invalid(format!("invalid genome length on line {number}")))?;
        remaining = remaining
            .checked_sub(128 + 2 * name.len())
            .ok_or_else(|| invalid("genome dictionary exceeds --memory-limit"))?;
        args.references.declare(name, Some(length), None)?;
        let name = args.references.canonical(name);
        if !seen.insert(name.to_owned()) {
            return Err(invalid(format!("duplicate genome contig {name:?}")));
        }
        genome.push((name.to_owned(), length));
    }
    Ok(genome)
}

#[derive(Clone, Copy)]
struct Offset {
    whole: u64,
    fraction: u64,
    denominator: u64,
    negative: bool,
    relative: bool,
}

impl Offset {
    fn parse(value: &str, relative: bool) -> Result<Self, Error> {
        let unsigned = value.strip_prefix(['-', '+']).unwrap_or(value);
        let (whole, fraction) = if relative {
            unsigned.split_once('.').unwrap_or((unsigned, ""))
        } else {
            (unsigned, "")
        };
        let digits = |part: &str| part.bytes().all(|byte| byte.is_ascii_digit());
        if unsigned.is_empty()
            || unsigned == "."
            || !digits(whole)
            || !digits(fraction)
            || fraction.len() > 19
        {
            return Err(invalid(format!("invalid distance {value:?}")));
        }
        let whole = if whole.is_empty() {
            0
        } else {
            whole
                .parse()
                .map_err(|_| invalid(format!("distance is too large {value:?}")))?
        };
        let denominator = 10u64.pow(fraction.len() as u32);
        let fraction = if fraction.is_empty() {
            0
        } else {
            fraction
                .parse()
                .map_err(|_| invalid(format!("invalid fractional distance {value:?}")))?
        };
        Ok(Self {
            whole,
            fraction,
            denominator,
            negative: value.starts_with('-'),
            relative,
        })
    }

    fn distance(self, length: u64) -> i128 {
        let magnitude = if self.relative {
            u128::from(self.whole) * u128::from(length)
                + u128::from(self.fraction) * u128::from(length) / u128::from(self.denominator)
        } else {
            u128::from(self.whole)
        };
        // Distances greater than u64::MAX reach the same contig boundary.
        let distance = magnitude.min(u128::from(u64::MAX)) as i128;
        if self.negative { -distance } else { distance }
    }
}

fn resize(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let genome_path = args.require("-g")?;
    let input = args.input()?;
    check_stdin([genome_path, input])?;
    let lengths: BTreeMap<_, _> = genome(args, genome_path)?.into_iter().collect();
    let relative = args.has("-pct");
    let offset = |flag| {
        args.require(flag)
            .and_then(|value| Offset::parse(value, relative))
    };
    let (left, right) = match command {
        "shift" if args.has("-s") => {
            if args.has("-p") || args.has("-m") {
                return Err(invalid("-s cannot be combined with -p or -m"));
            }
            (offset("-s")?, offset("-s")?)
        }
        "shift" => (offset("-p")?, offset("-m")?),
        _ if args.has("-b") => {
            if args.has("-l") || args.has("-r") {
                return Err(invalid("-b cannot be combined with -l or -r"));
            }
            (offset("-b")?, offset("-b")?)
        }
        _ => (offset("-l")?, offset("-r")?),
    };
    if command == "flank" && (left.negative || right.negative) {
        return Err(invalid("flank requires nonnegative distances"));
    }
    let (reader, format) = args.reader(input, "--format")?;
    if !matches!(
        format,
        Format::Bed | Format::BedGraph | Format::Gff | Format::Gtf
    ) {
        return Err(invalid(format!(
            "{command} supports BED3-BED6, bedGraph, GFF, and GTF"
        )));
    }
    let output = AnnotationOutput::new(args, format)?;
    if output == AnnotationOutput::Model {
        if command != "shift" {
            return Err(invalid(
                "model annotation output supports rigid shift and shuffle",
            ));
        }
        let models = Models::read(args, reader, format)?;
        return models.translate(out, format, |contig, span, strand| {
            let &limit = lengths
                .get(contig)
                .ok_or_else(|| invalid("model contig absent from genome"))?;
            let delta = if args.has("-s") {
                left.distance(span.len())
            } else {
                match strand {
                    None => {
                        return Err(invalid(
                            "strand-specific model shift requires a consistent strand",
                        ));
                    }
                    Some(Strand::Minus) => right.distance(span.len()),
                    Some(Strand::Unknown) => 0,
                    Some(Strand::Plus) => left.distance(span.len()),
                }
            };
            let start = i128::from(span.start()) + delta;
            let end = i128::from(span.end()) + delta;
            if span.end() > limit || start < 0 || end > i128::from(limit) {
                return Err(invalid("model shift would clip annotation"));
            }
            Ok((contig.to_owned(), start as u64))
        });
    }
    for entry in reader {
        let record = match entry? {
            Entry::Header(line) => {
                if args.has("-header") && !output.projected() {
                    writeln!(out, "{line}")?;
                }
                continue;
            }
            Entry::Record(record) => record,
        };
        let &limit = lengths
            .get(&record.contig)
            .ok_or_else(|| invalid(format!("contig {:?} absent from genome", record.contig)))?;
        let span = record.interval;
        if span.end() > limit {
            return Err(invalid(format!(
                "interval exceeds genome length for {:?}",
                record.contig
            )));
        }
        let start = span.start();
        let end = span.end();
        let mut before = left.distance(span.len());
        let mut after = right.distance(span.len());
        let clip = |coordinate: u64, delta: i128| -> u64 {
            (i128::from(coordinate) + delta).clamp(0, i128::from(limit)) as u64
        };
        if command != "shift" && args.has("-s") && record.strand == Strand::Minus {
            std::mem::swap(&mut before, &mut after);
        }
        match command {
            "shift" => {
                let delta = match record.strand {
                    Strand::Minus => after,
                    Strand::Unknown if !args.has("-s") => 0,
                    _ => before,
                };
                let shifted = Interval::new(clip(start, delta), clip(end, delta))?;
                write_transformed(out, &record, format, &record.contig, shifted, output)?;
            }
            "slop" => {
                let start = clip(start, -before);
                let end = clip(end, after);
                if start > end {
                    return Err(invalid("slop contraction inverts coordinates"));
                }
                write_transformed(
                    out,
                    &record,
                    format,
                    &record.contig,
                    Interval::new(start, end)?,
                    output,
                )?;
            }
            _ => {
                let left = Interval::new(clip(start, -before), start)?;
                let right = Interval::new(end, clip(end, after))?;
                for flank in [left, right].into_iter().filter(|span| !span.is_empty()) {
                    write_transformed(out, &record, format, &record.contig, flank, output)?;
                }
            }
        }
    }
    Ok(())
}

fn write_transformed(
    out: Output<'_>,
    record: &Record,
    format: Format,
    contig: &str,
    span: Interval,
    output: AnnotationOutput,
) -> Result<(), Error> {
    if output.projected() {
        if output == AnnotationOutput::Bed3 {
            return bed(out, contig, span);
        }
        let strand = match record.strand {
            Strand::Plus => "+",
            Strand::Minus => "-",
            Strand::Unknown => ".",
        };
        return Ok(writeln!(
            out,
            "{contig}\t{}\t{}\t.\t0\t{strand}",
            span.start(),
            span.end()
        )?);
    }
    match format {
        Format::Bed | Format::BedGraph => {
            if format == Format::Bed && record.payload.split('\t').count() > 6 {
                return Err(invalid(
                    "cannot transform BED7+ geometry; convert to BED3 first",
                ));
            }
            write!(out, "{contig}\t{}\t{}", span.start(), span.end())?;
            for field in record.payload.split('\t').skip(3) {
                write!(out, "\t{field}")?;
            }
        }
        Format::Gff | Format::Gtf => {
            if span.is_empty() {
                return Err(invalid(
                    "an empty interval cannot be represented in GFF or GTF",
                ));
            }
            for (index, field) in record.payload.split('\t').enumerate() {
                if index != 0 {
                    write!(out, "\t")?;
                }
                match index {
                    0 => write!(out, "{contig}")?,
                    3 => write!(out, "{}", span.start() + 1)?,
                    4 => write!(out, "{}", span.end())?,
                    _ => write!(out, "{field}")?,
                }
            }
        }
        _ => return Err(invalid("unsupported coordinate transformation format")),
    }
    writeln!(out)?;
    Ok(())
}

#[derive(Clone, Copy)]
enum WindowWidth {
    Fixed { width: u64, step: u64 },
    Count(u64),
}

fn make_windows(args: &Args, out: Output<'_>) -> Result<(), Error> {
    args.one_of(&["-g", "-b"])?;
    args.one_of(&["-w", "-n"])?;
    let width = if args.has("-w") {
        let width = positive(args, "-w", 0)?;
        WindowWidth::Fixed {
            width,
            step: positive(args, "-s", width)?,
        }
    } else {
        if args.has("-s") {
            return Err(invalid("-s requires -w"));
        }
        WindowWidth::Count(positive(args, "-n", 0)?)
    };
    let name_mode = args.get("-i").unwrap_or("");
    if !matches!(name_mode, "" | "src" | "winnum" | "srcwinnum") {
        return Err(invalid("-i must be src, winnum, or srcwinnum"));
    }
    let mut write_windows = |contig: &str, span: Interval, name: &str| -> Result<(), Error> {
        let (step, window_size, count) = match width {
            WindowWidth::Fixed { width, step } => (step, width, span.len().div_ceil(step)),
            WindowWidth::Count(count) => {
                let size = span.len() / count;
                if size == 0 {
                    return Ok(());
                }
                (size, size, count)
            }
        };
        for index in 0..count {
            let start = span.start() + index * step;
            let end = if matches!(width, WindowWidth::Count(_)) && index + 1 == count {
                span.end()
            } else {
                start.saturating_add(window_size).min(span.end())
            };
            write!(out, "{contig}\t{start}\t{end}")?;
            let number = if args.has("-reverse") {
                count - index
            } else {
                index + 1
            };
            match name_mode {
                "src" => write!(out, "\t{name}")?,
                "winnum" => write!(out, "\t{number}")?,
                "srcwinnum" => write!(out, "\t{name}_{number}")?,
                _ => {}
            }
            writeln!(out)?;
        }
        Ok(())
    };
    if let Some(path) = args.get("-g") {
        for (contig, length) in genome(args, path)? {
            write_windows(&contig, Interval::new(0, length)?, &contig)?;
        }
    } else {
        let (reader, format) = args.reader(args.require("-b")?, "--format")?;
        if format != Format::Bed {
            return Err(invalid("makewindows -b requires BED"));
        }
        for record in records(reader) {
            let record = record?;
            let name = record.payload.split('\t').nth(3).unwrap_or("");
            write_windows(&record.contig, record.interval, name)?;
        }
    }
    Ok(())
}

fn positive(args: &Args, flag: &str, default: u64) -> Result<u64, Error> {
    let value = args.number(flag, default)?;
    if value == 0 {
        return Err(invalid(format!("{flag} requires a positive integer")));
    }
    Ok(value)
}

struct Random(u64);

impl Random {
    fn new(args: &Args) -> Result<Self, Error> {
        args.one_of(&["-seed", "--seed"])?;
        let value = args
            .get("-seed")
            .or_else(|| args.get("--seed"))
            .unwrap_or("0");
        let replicate = args.get("--replicate");
        let mut seed = if value == "auto" {
            if replicate.is_some() {
                return Err(invalid("--replicate requires an integer master seed"));
            }
            RandomState::new().build_hasher().finish()
        } else {
            value
                .parse::<u64>()
                .map_err(|_| invalid("seed must be an unsigned integer or auto"))?
        };
        if replicate.is_some() {
            let index = args.number("--replicate", 0u64)?;
            seed = Self::mix(seed.wrapping_add(Self::STEP.wrapping_mul(index.wrapping_add(1))));
        }
        let _ = args.resolved_seed.set(seed);
        if (value == "auto" || replicate.is_some())
            && !args.has("--quiet")
            && !args.has("--stats-json")
        {
            writeln!(std::io::stderr().lock(), "seed\t{seed}")?;
        }
        Ok(Self(seed))
    }

    const STEP: u64 = 0x9e37_79b9_7f4a_7c15;

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(Self::STEP);
        Self::mix(self.0)
    }

    fn mix(mut value: u64) -> u64 {
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    }

    fn below(&mut self, upper: u128) -> u128 {
        // Reject the incomplete residue class instead of folding it into the sample.
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let value = (u128::from(self.next()) << 64) | u128::from(self.next());
            if value >= threshold {
                return value % upper;
            }
        }
    }
}

fn sample(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let count = args.number("-n", 1_000_000usize)?;
    let mut rng = Random::new(args)?;
    let (reader, _) = args.reader(args.input()?, "--format")?;
    let mut sample: Vec<(u128, Record, usize)> = Vec::new();
    let mut seen = 0u128;
    let mut remaining = args.budget.remaining;
    for entry in reader {
        let record = match entry? {
            Entry::Header(header) => {
                if args.has("-header") {
                    writeln!(out, "{header}")?;
                }
                continue;
            }
            Entry::Record(record) => record,
        };
        let position = seen;
        seen += 1;
        let chosen = if sample.len() < count {
            sample.len() as u128
        } else {
            rng.below(seen)
        };
        if chosen >= count as u128 {
            continue;
        }
        let slot = chosen as usize;
        if let Some((_, _, old)) = sample.get(slot) {
            remaining += old;
        }
        let before = remaining;
        charge(&mut remaining, &record)?;
        let entry = (position, record, before - remaining);
        if slot == sample.len() {
            sample.push(entry);
        } else {
            sample[slot] = entry;
        }
    }
    if seen < count as u128 {
        return Err(invalid(format!(
            "requested {count} samples from {seen} records"
        )));
    }
    sample.sort_unstable_by_key(|(position, _, _)| *position);
    for (_, record, _) in sample {
        writeln!(out, "{}", record.payload)?;
    }
    Ok(())
}

fn randomize(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let path = args.require("-g")?;
    let shuffle = command == "shuffle";
    let input = if shuffle { args.input()? } else { "" };
    let exclusion = args.get("-excl");
    check_stdin([path, input].into_iter().chain(exclusion))?;
    args.one_of(&["-chrom", "-chromFirst"])?;
    let genome = genome(args, path)?;
    let names: BTreeMap<_, _> = genome
        .iter()
        .enumerate()
        .map(|(id, (name, _))| (name.as_str(), id))
        .collect();
    let mut remaining = args.budget.after_genome(&genome)?.remaining;
    let mut masks = vec![Vec::new(); genome.len()];
    if let Some(path) = exclusion {
        let reader =
            args.configured_reader(open_text(path, args.buffer()?)?, Format::infer(path)?)?;
        for record in records(reader) {
            let record = record?;
            remaining = remaining
                .checked_sub(64)
                .ok_or_else(|| invalid("exclusion masks exceed --memory-limit"))?;
            let &id = names
                .get(record.contig.as_str())
                .ok_or_else(|| invalid(format!("unknown exclusion contig {:?}", record.contig)))?;
            if record.interval.end() > genome[id].1 {
                return Err(invalid(format!(
                    "exclusion extends beyond {:?}",
                    record.contig
                )));
            }
            masks[id].push(record.interval);
        }
    }
    let gaps: Vec<_> = genome
        .iter()
        .zip(masks)
        .map(|((_, length), masks)| {
            let mut gaps = Vec::new();
            let mut previous = 0;
            for mask in merge(masks, 0) {
                if previous < mask.start() {
                    gaps.push((previous, mask.start()));
                }
                previous = mask.end();
            }
            if previous < *length {
                gaps.push((previous, *length));
            }
            Gaps::new(gaps)
        })
        .collect();
    let mut distributions = Distributions::new((remaining / 8).min(8 * 1024 * 1024));
    let mut rng = Random::new(args)?;
    if shuffle {
        let (reader, format) = args.reader(input, "--format")?;
        if !matches!(
            format,
            Format::Bed | Format::BedGraph | Format::Gff | Format::Gtf
        ) {
            return Err(invalid(
                "shuffle supports BED3-BED6, bedGraph, GFF, and GTF",
            ));
        }
        let output = AnnotationOutput::new(args, format)?;
        let mut place = |name: &str, span: Interval| {
            let &source = names
                .get(name)
                .ok_or_else(|| invalid(format!("source contig {name:?} absent from genome")))?;
            let length = span.len();
            if length == 0 || span.end() > genome[source].1 {
                return Err(invalid(
                    "shuffle requires nonempty input intervals within the genome",
                ));
            }
            let contig = if args.has("-chromFirst") {
                let eligible = || {
                    gaps.iter()
                        .enumerate()
                        .filter(|(_, gaps)| gaps.fits(length))
                };
                let count = eligible().count();
                if count == 0 {
                    return Err(invalid("no valid placement for shuffled interval"));
                }
                let ordinal = rng.below(count as u128) as usize;
                eligible().nth(ordinal).map(|(id, _)| id)
            } else if args.has("-chrom") {
                Some(source)
            } else {
                None
            };
            distributions.choose(&gaps, contig, length, &mut rng)
        };
        if output == AnnotationOutput::Model {
            return Models::read(args, reader, format)?.translate(out, format, |name, span, _| {
                let (id, moved) = place(name, span)?;
                Ok((genome[id].0.clone(), moved.start()))
            });
        }
        for entry in reader {
            let record = match entry? {
                Entry::Header(line) => {
                    if args.has("-header") && !output.projected() {
                        writeln!(out, "{line}")?;
                    }
                    continue;
                }
                Entry::Record(record) => record,
            };
            let (id, span) = place(&record.contig, record.interval)?;
            write_transformed(out, &record, format, &genome[id].0, span, output)?;
        }
    } else {
        let count = args.number("-n", 1_000_000u64)?;
        let length = positive(args, "-l", 100)?;
        for name in 1..=count {
            let (id, span) = distributions.choose(&gaps, None, length, &mut rng)?;
            let strand = if rng.next() & 1 == 0 { '+' } else { '-' };
            writeln!(
                out,
                "{}\t{}\t{}\t{name}\t{length}\t{strand}",
                genome[id].0,
                span.start(),
                span.end()
            )?;
        }
    }
    Ok(())
}

/// Coordinate order determines seeded output. The length index enables a
/// sparse scan when only a few gaps can accommodate the requested interval.
struct Gaps {
    coordinates: Vec<(u64, u64)>,
    by_width: Vec<(u64, usize)>,
}

impl Gaps {
    fn new(coordinates: Vec<(u64, u64)>) -> Self {
        let mut by_width: Vec<_> = coordinates
            .iter()
            .enumerate()
            .map(|(id, &(start, end))| (end - start, id))
            .collect();
        by_width.sort_unstable();
        Self {
            coordinates,
            by_width,
        }
    }

    fn eligible(&self, length: u64) -> &[(u64, usize)] {
        &self.by_width[self.by_width.partition_point(|&(width, _)| width < length)..]
    }

    fn fits(&self, length: u64) -> bool {
        self.by_width
            .last()
            .is_some_and(|&(width, _)| width >= length)
    }

    fn visit(&self, length: u64, mut f: impl FnMut(u64, u64)) {
        let eligible = self.eligible(length);
        if eligible.is_empty() {
            return;
        }
        if eligible.len() <= 256 && eligible.len() < self.coordinates.len() / 8 {
            let mut ids = [0; 256];
            for (slot, &(_, id)) in ids.iter_mut().zip(eligible) {
                *slot = id;
            }
            let ids = &mut ids[..eligible.len()];
            ids.sort_unstable();
            for &id in ids.iter() {
                let (start, end) = self.coordinates[id];
                f(start, end - start - length + 1);
            }
        } else {
            for &(start, end) in &self.coordinates {
                if end - start >= length {
                    f(start, end - start - length + 1);
                }
            }
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct PlacementKey {
    contig: Option<usize>,
    length: u64,
}

impl PlacementKey {
    fn range(self, count: usize) -> Range<usize> {
        self.contig.map_or(0..count, |id| id..id + 1)
    }

    fn interval(self, first: u64, offset: u128) -> Result<Interval, Error> {
        // Each gap has at most u64::MAX starts. The draw lands within it.
        let start = first + offset as u64;
        Interval::new(start, start + self.length)
    }

    fn no_placement(self) -> Error {
        invalid(format!(
            "no placement accommodates interval of length {}",
            self.length
        ))
    }
}

struct Placements {
    cumulative: Vec<(u128, usize, u64)>,
    total: u128,
}

impl Placements {
    fn build(gaps: &[Gaps], key: PlacementKey, count: usize) -> Self {
        let mut cumulative = Vec::with_capacity(count);
        let mut total = 0;
        let range = key.range(gaps.len());
        for (id, gaps) in range.clone().zip(&gaps[range]) {
            gaps.visit(key.length, |start, starts| {
                total += u128::from(starts);
                cumulative.push((total, id, start));
            });
        }
        Self { cumulative, total }
    }

    fn choose(&self, key: PlacementKey, rng: &mut Random) -> Result<(usize, Interval), Error> {
        if self.total == 0 {
            return Err(key.no_placement());
        }
        let draw = rng.below(self.total);
        let index = self.cumulative.partition_point(|&(end, _, _)| end <= draw);
        let (_, contig, first) = self.cumulative[index];
        let previous = if index == 0 {
            0
        } else {
            self.cumulative[index - 1].0
        };
        Ok((contig, key.interval(first, draw - previous)?))
    }
}

struct Distributions {
    limit: usize,
    used: usize,
    cached: VecDeque<(PlacementKey, Placements)>,
}

impl Distributions {
    fn new(limit: usize) -> Self {
        Self {
            limit,
            used: 0,
            cached: VecDeque::new(),
        }
    }

    fn choose(
        &mut self,
        gaps: &[Gaps],
        contig: Option<usize>,
        length: u64,
        rng: &mut Random,
    ) -> Result<(usize, Interval), Error> {
        let key = PlacementKey { contig, length };
        if let Some((_, cached)) = self.cached.iter().find(|(cached, _)| *cached == key) {
            return cached.choose(key, rng);
        }
        let count: usize = key
            .range(gaps.len())
            .map(|id| gaps[id].eligible(length).len())
            .sum();
        if count == 0 {
            return Err(key.no_placement());
        }
        let bytes = count.saturating_mul(size_of::<(u128, usize, u64)>());
        if bytes <= self.limit {
            while self.used > self.limit - bytes || self.cached.len() == 64 {
                let (_, oldest) = self
                    .cached
                    .pop_front()
                    .expect("a distribution exceeds cache capacity");
                self.used -= oldest.cumulative.capacity() * size_of::<(u128, usize, u64)>();
            }
            let placements = Placements::build(gaps, key, count);
            let result = placements.choose(key, rng)?;
            self.used += placements.cumulative.capacity() * size_of::<(u128, usize, u64)>();
            self.cached.push_back((key, placements));
            return Ok(result);
        }
        // Large distributions are drawn in coordinate order using bounded
        // scratch space. Summing widths in index order leaves the draw unchanged.
        let total = key
            .range(gaps.len())
            .flat_map(|id| gaps[id].eligible(length))
            .map(|&(width, _)| u128::from(width - length) + 1)
            .sum();
        let mut draw = rng.below(total);
        let range = key.range(gaps.len());
        for (id, gaps) in range.clone().zip(&gaps[range]) {
            let mut placement = None;
            gaps.visit(length, |start, starts| {
                if placement.is_some() {
                    return;
                }
                if draw < u128::from(starts) {
                    placement = Some((start, draw));
                } else {
                    draw -= u128::from(starts);
                }
            });
            if let Some((start, offset)) = placement {
                return Ok((id, key.interval(start, offset)?));
            }
        }
        Err(key.no_placement())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn invoke(command: &str, flags: &[&str], out: &mut Vec<u8>) -> Result<(), Error> {
        let arguments = std::iter::once(command)
            .chain(flags.iter().copied())
            .map(str::to_owned);
        super::super::run(
            arguments,
            kira_intervals::Hardware::detect()?.backend(),
            out,
        )
    }

    #[test]
    fn decimal_offsets_keep_large_coordinates_exact() {
        let offset = Offset::parse("-0.25", true).unwrap();
        assert_eq!(offset.distance(u64::MAX), -4_611_686_018_427_387_903);
        assert_eq!(Offset::parse("2.5", true).unwrap().distance(9), 22);
        assert!(Offset::parse("1.2", false).is_err());
    }

    #[test]
    fn valid_starts_include_final_base_and_never_cross_gaps() {
        let gaps = [
            Gaps::new(vec![(1, 4), (9, 11)]),
            Gaps::new(vec![]),
            Gaps::new(vec![(5, 9)]),
        ];
        let key = PlacementKey {
            contig: None,
            length: 3,
        };
        let placements = Placements::build(&gaps, key, 2);
        assert_eq!(placements.total, 3);
        let mut rng = Random(42);
        let mut hits = BTreeSet::new();
        for _ in 0..64 {
            let (contig, interval) = placements.choose(key, &mut rng).unwrap();
            hits.insert((contig, interval.start()));
        }
        assert_eq!(hits, BTreeSet::from([(0, 1), (2, 5), (2, 6)]));
    }

    #[test]
    fn resize_and_windows_respect_strand_and_contig_edges() {
        let dir = tempfile::tempdir().unwrap();
        let genome = dir.path().join("genome.sizes");
        let input = dir.path().join("features.bed");
        std::fs::write(&genome, "ctg\t20\n").unwrap();
        std::fs::write(&input, "ctg\t2\t8\tp\t0\t+\nctg\t15\t19\tn\t0\t-\n").unwrap();
        let genome = genome.to_str().unwrap();
        let input = input.to_str().unwrap();
        let mut out = Vec::new();
        invoke(
            "slop",
            &["-i", input, "-g", genome, "-l", "4", "-r", "1", "-s"],
            &mut out,
        )
        .unwrap();
        assert_eq!(out, b"ctg\t0\t9\tp\t0\t+\nctg\t14\t20\tn\t0\t-\n");
        out.clear();
        invoke("flank", &["-i", input, "-g", genome, "-b", "3"], &mut out).unwrap();
        assert_eq!(out, b"ctg\t0\t2\tp\t0\t+\nctg\t8\t11\tp\t0\t+\nctg\t12\t15\tn\t0\t-\nctg\t19\t20\tn\t0\t-\n");
        out.clear();
        invoke(
            "shift",
            &["-i", input, "-g", genome, "-p", "-5", "-m", "+3"],
            &mut out,
        )
        .unwrap();
        assert_eq!(out, b"ctg\t0\t3\tp\t0\t+\nctg\t18\t20\tn\t0\t-\n");
        out.clear();
        invoke("makewindows", &["-g", genome, "-n", "3"], &mut out).unwrap();
        assert_eq!(out, b"ctg\t0\t6\nctg\t6\t12\nctg\t12\t20\n");
    }

    #[test]
    fn shuffle_uses_only_valid_placements_and_sample_is_deterministic() {
        let dir = tempfile::tempdir().unwrap();
        let genome = dir.path().join("genome.sizes");
        let input = dir.path().join("features.bed");
        let mask = dir.path().join("mask.bed");
        std::fs::write(&genome, "ctg\t10\n").unwrap();
        std::fs::write(&input, "ctg\t0\t2\ta\nctg\t2\t4\tb\nctg\t4\t6\tc\n").unwrap();
        std::fs::write(&mask, "ctg\t0\t8\n").unwrap();
        let genome = genome.to_str().unwrap();
        let input = input.to_str().unwrap();
        let mask = mask.to_str().unwrap();
        let mut out = Vec::new();
        invoke(
            "shuffle",
            &[
                "-i", input, "-g", genome, "-excl", mask, "-chrom", "-seed", "3",
            ],
            &mut out,
        )
        .unwrap();
        assert_eq!(out, b"ctg\t8\t10\ta\nctg\t8\t10\tb\nctg\t8\t10\tc\n");
        out.clear();
        let mut second = Vec::new();
        let flags = ["-i", input, "-n", "2", "-seed", "3"];
        invoke("sample", &flags, &mut out).unwrap();
        invoke("sample", &flags, &mut second).unwrap();
        assert_eq!(out, second);
        let rows: Vec<_> = std::str::from_utf8(&out).unwrap().lines().collect();
        assert_eq!(rows.len(), 2);
        assert!(rows[0] < rows[1]);
    }
}
