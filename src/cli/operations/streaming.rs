//! Sorted coverage. Each source feature is discarded after updating live targets.
use super::*;
use crate::cli::counting::{self, Feature};
use kira_intervals::{
    blocks::{BlockedInterval, Projected},
    formats::{BlockPolicy, sam_blocks},
};
use std::{cmp::Reverse, collections::BinaryHeap};

mod ready;
use ready::Ready;

struct Depth {
    memory: Reservation,
    events: BTreeMap<u64, i64>,
    cursor: u64,
    depth: usize,
}

impl Depth {
    fn new(pool: &Pool) -> Self {
        Self {
            memory: pool.empty(Class::Active),
            cursor: 0,
            depth: 0,
            events: BTreeMap::new(),
        }
    }
    fn add(&mut self, span: Interval) -> Result<(), Error> {
        if span.is_empty() {
            return Ok(());
        }
        let extra = usize::from(!self.events.contains_key(&span.start()))
            + usize::from(!self.events.contains_key(&span.end()));
        self.memory.grow(extra * 64)?;
        *self.events.entry(span.start()).or_default() += 1;
        *self.events.entry(span.end()).or_default() -= 1;
        Ok(())
    }

    // Events at the next input start may be cancelled by that input.
    fn drain(
        &mut self,
        before: Option<u64>,
        mut emit: impl FnMut(u64, u64, usize) -> Result<(), Error>,
    ) -> Result<(), Error> {
        while let Some((&at, _)) = self.events.first_key_value() {
            if before.is_some_and(|limit| at >= limit) {
                break;
            }
            let (_, change) = self.events.pop_first().unwrap();
            self.memory.resize(self.events.len() * 64)?;
            if change == 0 {
                continue;
            }
            if at > self.cursor {
                emit(self.cursor, at, self.depth)?;
            }
            self.cursor = at;
            self.depth = (self.depth as i64 + change) as usize;
        }
        Ok(())
    }
}

struct Target {
    feature: Projected,
    count: usize,
    area: u128,
    breadth: u64,
    covered_end: u64,
    depth: Depth,
    histogram: Histogram,
    _active: Reservation,
    bytes: usize,
}

impl Target {
    fn new(feature: Projected, bytes: usize, pool: &Pool) -> Result<Self, Error> {
        Ok(Self {
            _active: pool.reserve(Class::Active, bytes)?,
            feature,
            count: 0,
            area: 0,
            breadth: 0,
            covered_end: 0,
            depth: Depth::new(pool),
            histogram: Histogram::new(pool),
            bytes,
        })
    }

    fn flush(&mut self, before: Option<u64>, hist: bool) -> Result<(), Error> {
        self.depth.drain(before, |start, end, depth| {
            if depth > 0 {
                self.breadth += end - start;
                if hist {
                    self.histogram.add(depth, (end - start).into())?;
                }
            }
            Ok(())
        })
    }
}

struct Report {
    request: CoverageRequest,
    hist: bool,
    positions: bool,
    counts: bool,
    mean: bool,
    high_precision: bool,
    totals: Histogram,
    pool: Pool,
    length: u128,
}

impl Report {
    fn positions_until(
        &self,
        out: Output<'_>,
        target: &mut Target,
        before: Option<u64>,
    ) -> Result<(), Error> {
        let (row, parts) = &target.feature;
        let query = self.request.domain(&row.interval, parts.as_ref());
        let mut emit = |start: u64, end: u64, depth: usize| -> Result<(), Error> {
            let first = query.parts.partition_point(|block| block.end() <= start);
            for block in query.parts[first..]
                .iter()
                .take_while(|block| block.start() < end)
            {
                for pos in start.max(block.start())..end.min(block.end()) {
                    report::write(
                        out,
                        &row.payload,
                        CoverageResult::Position {
                            offset: pos - row.interval.start() + 1,
                            depth,
                        },
                        self.high_precision,
                    )?;
                }
            }
            Ok(())
        };
        target.depth.drain(before, &mut emit)?;
        if before.is_none() {
            emit(target.depth.cursor, row.interval.end(), 0)?;
        }
        Ok(())
    }

    fn finish(&mut self, out: Output<'_>, mut target: Target) -> Result<(), Error> {
        let (row, parts) = &target.feature;
        let query = self.request.domain(&row.interval, parts.as_ref());
        let len = query.length;
        let name = &row.payload;
        if self.counts {
            report::write(
                out,
                name,
                CoverageResult::Count(target.count),
                self.high_precision,
            )?;
        } else if self.mean {
            report::write(
                out,
                name,
                CoverageResult::Mean {
                    area: target.area,
                    length: len,
                },
                self.high_precision,
            )?;
        } else if self.positions {
            self.positions_until(out, &mut target, None)?;
        } else {
            target.flush(None, self.hist)?;
            let name = &target.feature.0.payload;
            if self.hist {
                if len > target.breadth {
                    target.histogram.add(0, (len - target.breadth).into())?;
                }
                self.length += u128::from(len);
                for (depth, bases) in target.histogram.bins {
                    self.totals.add(depth, bases)?;
                    report::write(
                        out,
                        name,
                        CoverageResult::Bin {
                            depth,
                            bases,
                            length: len.into(),
                        },
                        self.high_precision,
                    )?;
                }
            } else {
                report::write(
                    out,
                    name,
                    CoverageResult::Breadth {
                        count: target.count,
                        covered: target.breadth,
                        length: len,
                    },
                    self.high_precision,
                )?;
            }
        }
        Ok(())
    }
}

#[derive(Default)]
struct Targets {
    // Input ordinals also walk active targets by start, so a short B feature
    // never scans targets previously admitted by a longer B feature to its right.
    live: BTreeMap<u64, Target>,
    expiring: BinaryHeap<Reverse<(u64, u64)>>,
    next_input: u64,
    next_output: u64,
    ready: Option<Ready>,
    buffers: Option<Reservation>,
}

impl Targets {
    fn admit(&mut self) -> u64 {
        let ordinal = self.next_input;
        self.next_input += 1;
        ordinal
    }

    fn finish(
        &mut self,
        ordinal: u64,
        target: Target,
        report: &mut Report,
        out: Output<'_>,
        budget: &mut usize,
    ) -> Result<(), Error> {
        *budget += target.bytes;
        if ordinal == self.next_output {
            report.finish(out, target)?;
            self.next_output += 1;
            // Every admitted ordinal missing from the active set is complete.
            let stop = self
                .live
                .first_key_value()
                .map_or(self.next_input, |(&id, _)| id);
            if stop > self.next_output {
                self.ready
                    .as_mut()
                    .unwrap()
                    .drain(self.next_output..stop, out)?;
                self.next_output = stop;
            }
            return Ok(());
        }
        if self.ready.is_none() {
            *budget = budget
                .checked_sub(ready::BUFFER_BYTES)
                .ok_or_else(|| invalid("ordered coverage spill buffers exceed --memory-limit"))?;
            // A later completion always has an ordinal at least this large.
            self.buffers = Some(report.pool.reserve(Class::Scratch, ready::BUFFER_BYTES)?);
            self.ready = Some(Ready::new(self.next_output + 1)?);
        }
        self.ready
            .as_mut()
            .unwrap()
            .push(ordinal, |out| report.finish(out, target))
    }

    fn finish_all(
        &mut self,
        report: &mut Report,
        out: Output<'_>,
        budget: &mut usize,
    ) -> Result<(), Error> {
        self.expiring.clear();
        while let Some((id, target)) = self.live.pop_first() {
            self.finish(id, target, report, out, budget)?;
        }
        Ok(())
    }
}

pub(super) fn targets(
    args: &Args,
    alignment: bool,
    text: bool,
    request: CoverageRequest,
    out: Output<'_>,
) -> Result<(), Error> {
    let a = args.require("-a")?;
    let b = args.require("-b")?;
    check_stdin([a, b].into_iter().chain(args.get("-g")))?;
    let dictionary = args.get("-g").map(|_| genome(args)).transpose()?;
    if !alignment && request.metric == Metric::Count && !request.split && !request.stranded {
        use kira_intervals::algorithms::{CountSweep, SweepJoin};
        let available = args
            .budget
            .after_genome(dictionary.as_deref().unwrap_or_default())?
            .remaining;
        let _dictionary = args.retained(available)?;
        let mut right =
            SweepJoin::new(records(args.reader(b, "--b-format")?.0)).with_active_limit(available);
        if let Some(dictionary) = dictionary {
            right = right.with_contig_order(Arc::new(
                dictionary
                    .into_iter()
                    .enumerate()
                    .map(|(rank, (name, _))| (name, rank))
                    .collect(),
            ));
        }
        let mut counter = CountSweep::new(right, args.memory())?;
        for row in records(args.reader(a, "--a-format")?.0) {
            let row = row?;
            report::write(
                out,
                &row.payload,
                CoverageResult::Count(counter.count(&row)?),
                false,
            )?;
        }
        return counter.finish();
    }
    let mut order = InputOrder::new(dictionary.as_deref());
    let ranks = order.ranks.clone();
    let rank = |name: &str| -> Result<usize, Error> {
        match &ranks {
            Some(map) => map
                .get(name)
                .copied()
                .ok_or_else(|| invalid(format!("unknown contig {name:?} in sorted input"))),
            None => Ok(0),
        }
    };
    let filter = Filter::new(args)?;
    let (reader, _) = args.reader(a, "--a-format")?;
    let mut rows = reader.projected(filter.split).map(|item| {
        let pair = item?;
        order.check(&pair.0, false)?;
        Ok::<_, Error>(pair)
    });
    let mut next = rows.next().transpose()?;
    let mut report = Report {
        request,
        hist: request.metric == Metric::Histogram,
        positions: request.metric == Metric::Positions,
        counts: request.metric == Metric::Count,
        mean: request.metric == Metric::Mean,
        high_precision: args.has("--high-precision"),
        totals: Histogram::new(args.memory()),
        pool: args.memory().clone(),
        length: 0,
    };
    let mut targets = Targets::default();
    let mut previous: Option<(usize, String, u64)> = None;
    let mut memory = args
        .budget
        .after_genome(dictionary.as_deref().unwrap_or_default())?
        .remaining;
    let _dictionary = args.retained(memory)?;
    let mut update = |feature: Feature<'_>, budget: &mut usize| -> Result<(), Error> {
        let key = rank(feature.contig)?;
        let start = feature.span.start();
        let here = (key, feature.contig);
        if let Some((prev, name, pos)) = &previous
            && (*prev, name.as_str(), *pos) > (key, feature.contig, start)
        {
            return Err(invalid("coverage B input is out of order"));
        }
        if previous
            .as_ref()
            .is_some_and(|(_, name, _)| name != feature.contig)
        {
            targets.finish_all(&mut report, out, budget)?;
        }
        if let Some((_, name, pos)) = &mut previous
            && name == feature.contig
        {
            *pos = start;
        } else {
            previous = Some((key, feature.contig.to_owned(), start));
        }
        while let Some(&Reverse((end, id))) = targets.expiring.peek() {
            if end > start {
                break;
            }
            targets.expiring.pop();
            let done = targets.live.remove(&id).unwrap();
            targets.finish(id, done, &mut report, out, budget)?;
        }
        while let Some((row, _)) = &next {
            let row_key = (rank(&row.contig)?, row.contig.as_str());
            if row_key > here || (row_key == here && row.interval.start() >= feature.span.end()) {
                break;
            }
            let finished = row_key < here || row.interval.end() <= start || row.interval.is_empty();
            let pair = next.take().unwrap();
            next = rows.next().transpose()?;
            let id = targets.admit();
            if finished {
                // A target that has already ended needs no active entry.
                targets.finish(
                    id,
                    Target::new(pair, 0, args.memory())?,
                    &mut report,
                    out,
                    budget,
                )?;
            } else {
                let bytes = 384
                    + pair.0.contig.len()
                    + pair.0.payload.len()
                    + pair.1.as_ref().map_or(0, |b| b.heap_bytes());
                *budget = budget
                    .checked_sub(bytes)
                    .ok_or_else(|| invalid("active coverage targets exceed --memory-limit"))?;
                targets.expiring.push(Reverse((pair.0.interval.end(), id)));
                targets
                    .live
                    .insert(id, Target::new(pair, bytes, args.memory())?);
            }
        }
        for (&id, target) in &mut targets.live {
            let row = &target.feature.0;
            if row.interval.start() >= feature.span.end() {
                break;
            }
            if !filter.strand_matches(row.strand, feature.strand) {
                continue;
            }
            // Unsplit intersections arrive by start. Only the rightmost
            // covered coordinate is needed to count previously unseen bases.
            if !filter.split && !report.hist && !report.positions {
                if let Some(common) = row.interval.intersection(feature.span) {
                    target.count += 1;
                    if report.mean {
                        target.area += u128::from(common.len());
                    } else if !report.counts {
                        target.breadth += extend_breadth(common, &mut target.covered_end);
                    }
                }
                continue;
            }

            if report.positions && id == targets.next_output {
                report.positions_until(out, target, Some(start))?;
            } else if !report.positions && !report.counts && !report.mean {
                target.flush(Some(start), report.hist)?;
            }
            let (row, parts) = &target.feature;
            let query = BlockedInterval::new(&row.interval, parts.as_ref());
            let mut hit = false;
            for part in block_intersections(query.parts, feature.blocks) {
                hit = true;
                if report.counts {
                    break;
                }
                if report.mean {
                    target.area += u128::from(part.len());
                } else {
                    target.depth.add(part)?;
                }
            }
            target.count += usize::from(hit);
        }
        Ok(())
    };
    if alignment {
        counting::visit(args, b, text, false, &mut memory, &mut update)?;
    } else {
        for pair in args.reader(b, "--b-format")?.0.projected(filter.split) {
            let (row, parts) = pair?;
            update(
                Feature {
                    contig: &row.contig,
                    strand: row.strand,
                    span: row.interval,
                    blocks: BlockedInterval::new(&row.interval, parts.as_ref()).parts,
                },
                &mut memory,
            )?;
        }
    }
    targets.finish_all(&mut report, out, &mut memory)?;
    if let Some(ready) = targets.ready {
        args.record_spill(ready.bytes());
    }
    for pair in next.into_iter().map(Ok).chain(rows) {
        report.finish(out, Target::new(pair?, 0, args.memory())?)?;
    }
    for (depth, bases) in report.totals.bins {
        report::write(
            out,
            "all",
            CoverageResult::Bin {
                depth,
                bases,
                length: report.length,
            },
            report.high_precision,
        )?;
    }
    Ok(())
}

pub(super) fn genome_depth(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let policy = BlockPolicy {
        split_skips: args.has("-split"),
        split_deletions: !args.has("-ignoreD"),
    };
    #[cfg(feature = "alignment")]
    let mut binary = None;
    let genome = if let Some(path) = args.get("-ibam") {
        args.one_of(&["-i", "-ibam"])?;
        if args.has("-g") || args.has("--format") {
            return Err(invalid("-ibam uses the alignment dictionary"));
        }
        #[cfg(not(feature = "alignment"))]
        {
            let _ = path;
            return Err(invalid("-ibam requires the alignment feature"));
        }
        #[cfg(feature = "alignment")]
        {
            let input = crate::cli::alignment::alignment_input(path, args)?;
            let dictionary = input
                .header()
                .reference_sequences()
                .iter()
                .map(|(key, r)| {
                    let name = std::str::from_utf8(key.as_ref())
                        .map_err(|_| invalid("invalid reference name"))?;
                    Ok::<_, Error>((
                        args.references.canonical(name).to_owned(),
                        r.length().get() as u64,
                    ))
                })
                .collect::<Result<Vec<_>, _>>()?;
            binary = Some(input);
            dictionary
        }
    } else {
        if args.has("--reference") {
            return Err(invalid("--reference requires -ibam"));
        }
        check_stdin([args.input()?, args.require("-g")?])?;
        genome(args)?
    };
    let limit = args.budget.after_genome(&genome)?.remaining;
    let ids: HashMap<_, _> = genome
        .iter()
        .enumerate()
        .map(|(i, (c, _))| (c.as_str(), i))
        .collect();
    let _dictionary = args.retained(limit)?;
    let mut depth = Depth::new(args.memory());
    let mut totals = Histogram::new(args.memory());
    let mut histogram = Histogram::new(args.memory());
    let mut total = 0u128;
    let mut id = 0;
    let mut last = 0;
    let mut feed = |row: Option<(&str, Interval, &[Interval])>| -> Result<(), Error> {
        let next = if let Some((contig, span, _)) = row {
            let &rank = ids
                .get(contig)
                .ok_or_else(|| invalid("unknown genome contig"))?;
            if rank < id || (rank == id && span.start() < last) {
                return Err(invalid("genomecov input is out of order"));
            }
            if span.end() > genome[rank].1 {
                return Err(invalid("interval exceeds genome length"));
            }
            last = span.start();
            rank
        } else {
            genome.len()
        };
        while id < genome.len() {
            let (contig, len) = &genome[id];
            let mut emit = |start: u64, end: u64, n: usize| -> Result<(), Error> {
                if args.has("-bg") || args.has("-bga") {
                    if n > 0 || args.has("-bga") {
                        writeln!(out, "{contig}\t{start}\t{end}\t{n}")?;
                    }
                } else if args.has("-d") || args.has("-dz") {
                    if n > 0 || args.has("-d") {
                        for p in start..end {
                            writeln!(out, "{contig}\t{}\t{n}", p + u64::from(args.has("-d")))?;
                        }
                    }
                } else {
                    histogram.add(n, (end - start).into())?;
                }
                Ok(())
            };
            if id == next {
                let (_, span, blocks) = row.unwrap();
                depth.drain(Some(span.start()), emit)?;
                for &part in blocks {
                    depth.add(part)?;
                }
                if depth.events.len() > limit / 64 {
                    return Err(invalid("active depth events exceed --memory-limit"));
                }
                break;
            }
            depth.drain(None, &mut emit)?;
            if depth.cursor < *len {
                emit(depth.cursor, *len, 0)?;
            }
            let complete = std::mem::replace(&mut histogram, Histogram::new(args.memory()));
            for (n, bases) in complete.bins {
                totals.add(n, bases)?;
                writeln!(
                    out,
                    "{contig}\t{n}\t{bases}\t{len}\t{}",
                    report_ratio(bases, (*len).into(), args.has("--high-precision"))
                )?;
            }
            total += u128::from(*len);
            depth = Depth::new(args.memory());
            id += 1;
        }
        Ok(())
    };
    #[cfg(feature = "alignment")]
    if let Some(mut input) = binary {
        while let Some(read) = input.next_mapped()? {
            let parts: Vec<_> = read.project(policy).collect();
            feed(Some((
                args.references.canonical(read.contig),
                read.interval(),
                &parts,
            )))?;
        }
    }
    if !args.has("-ibam") {
        let (reader, format) = args.reader(args.input()?, "--format")?;
        if args.has("-ignoreD") && format != Format::Sam {
            return Err(invalid("-ignoreD requires alignment input"));
        }
        for pair in reader.projected(policy.split_skips && format != Format::Sam) {
            let (row, blocks) = pair?;
            let sam;
            let parts = if format == Format::Sam {
                sam = sam_blocks(
                    row.payload
                        .split('\t')
                        .nth(5)
                        .ok_or_else(|| invalid("missing SAM CIGAR"))?,
                    row.interval.start(),
                    policy,
                )?;
                &sam[..]
            } else {
                BlockedInterval::new(&row.interval, blocks.as_ref()).parts
            };
            feed(Some((&row.contig, row.interval, parts)))?;
        }
    }
    feed(None)?;
    for (n, bases) in totals.bins {
        writeln!(
            out,
            "genome\t{n}\t{bases}\t{total}\t{}",
            report_ratio(bases, total, args.has("--high-precision"))
        )?;
    }
    Ok(())
}
