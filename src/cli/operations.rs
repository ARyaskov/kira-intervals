use super::{
    compact::{Feature, Names},
    intersect::{ClipOutput, Filter, write_clipped},
    *,
};
use kira_intervals::{
    Strand,
    algorithms::{IntervalIndex, coverage, merge, subtract, subtract_blocks},
    blocks::{block_intersections, extend_breadth},
    formats::split_geometry,
};
use std::collections::BTreeMap;

pub(super) fn genome(args: &Args) -> Result<Vec<(String, u64)>, Error> {
    super::transforms::genome(args, args.require("-g")?)
}

fn load_pair(args: &Args) -> Result<(Reader, Vec<Record>, MemoryBudget), Error> {
    let a = args.require("-a")?;
    let b = args.require("-b")?;
    check_stdin([a, b])?;
    let mut memory = args.budget.remaining;
    let (b, _) = args.load(b, "--b-format", &mut memory)?;
    let (a, _) = args.reader(a, "--a-format")?;
    Ok((a, b, MemoryBudget { remaining: memory }))
}

struct InputOrder<'a> {
    ranks: Option<HashMap<&'a str, usize>>,
    previous: Option<(String, Interval)>,
}

impl<'a> InputOrder<'a> {
    fn new(genome: Option<&'a [(String, u64)]>) -> Self {
        Self {
            ranks: genome.map(|rows| {
                rows.iter()
                    .enumerate()
                    .map(|(i, (name, _))| (name.as_str(), i))
                    .collect()
            }),
            previous: None,
        }
    }
    fn check(&mut self, row: &Record, disjoint: bool) -> Result<(), Error> {
        let name = row.contig.as_str();
        if self
            .ranks
            .as_ref()
            .is_some_and(|ranks| !ranks.contains_key(name))
        {
            return Err(invalid(format!("missing contig {name:?} in genome order")));
        }
        if let Some((prev, span)) = &self.previous {
            let out_of_order = if prev == name {
                row.interval.start() < if disjoint { span.end() } else { span.start() }
            } else if let Some(ranks) = &self.ranks {
                ranks[prev.as_str()] > ranks[name]
            } else {
                prev.as_str() > name
            };
            if out_of_order {
                return Err(invalid(format!(
                    "input is out of order or overlaps a previous interval at {name}:{}",
                    row.interval.start()
                )));
            }
        }
        self.previous = Some((name.to_owned(), row.interval));
        Ok(())
    }
}

fn merge_cluster(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    check_stdin(std::iter::once(args.input()?).chain(args.get("-g")))?;
    let dictionary = args.get("-g").map(|_| genome(args)).transpose()?;
    let (reader, _) = args.reader(args.input()?, "--format")?;
    let distance = args.number("-d", 0u64)?;
    let stranded = args.has("-s");
    let mut order = InputOrder::new(dictionary.as_deref());
    let mut contig = String::new();
    let mut active: [Option<(Interval, u64)>; 3] = [None; 3];
    let mut cluster = 0u64;
    let available = args
        .budget
        .after_genome(dictionary.as_deref().unwrap_or_default())?
        .remaining;
    let mut remaining = available;
    let mut pending = Vec::new();
    for row in records(reader) {
        let record = row?;
        order.check(&record, false)?;
        if record.contig != contig {
            if command == "merge" {
                for (span, _) in active.into_iter().flatten() {
                    pending.push(span);
                }
                pending.sort_unstable();
                for span in pending.drain(..) {
                    bed(out, &contig, span)?;
                }
                remaining = available;
            }
            active = [None; 3];
            contig.clone_from(&record.contig);
        }
        // Preserve source rows in cluster mode without changing the active run.
        if record.interval.is_empty() {
            if command == "cluster" {
                cluster += 1;
                writeln!(out, "{}\t{cluster}", record.payload)?;
            }
            continue;
        }
        let bucket = if stranded {
            match record.strand {
                Strand::Plus => 0,
                Strand::Minus => 1,
                Strand::Unknown if command == "merge" => continue,
                Strand::Unknown => 2,
            }
        } else {
            0
        };
        let span = record.interval;
        let id;
        match active[bucket] {
            Some((prior, cluster_id)) if prior.can_merge(span, distance) => {
                active[bucket] = Some((
                    Interval::new(prior.start(), prior.end().max(span.end()))?,
                    cluster_id,
                ));
                id = cluster_id;
            }
            prior => {
                if command == "merge"
                    && let Some((prior, _)) = prior
                {
                    if stranded {
                        remaining = remaining
                            .checked_sub(2 * std::mem::size_of::<Interval>())
                            .ok_or_else(|| invalid("stranded merge exceeds --memory-limit"))?;
                        pending.push(prior);
                    } else {
                        bed(out, &contig, prior)?;
                    }
                }
                cluster += 1;
                id = cluster;
                active[bucket] = Some((span, id));
            }
        }
        if command == "cluster" {
            writeln!(out, "{}\t{id}", record.payload)?;
        }
    }
    if command == "merge" {
        pending.extend(active.into_iter().flatten().map(|(span, _)| span));
        pending.sort_unstable();
        for span in pending {
            bed(out, &contig, span)?;
        }
    }
    Ok(())
}

fn complement(args: &Args, out: Output<'_>) -> Result<(), Error> {
    check_stdin([args.input()?, args.require("-g")?])?;
    let genome = genome(args)?;
    let bounds: BTreeMap<_, _> = genome
        .iter()
        .map(|(name, len)| (name.as_str(), *len))
        .collect();
    let mut memory = args.budget.after_genome(&genome)?.remaining;
    let (reader, _) = args.reader(args.input()?, "--format")?;
    let mut by_contig = compact::intervals(reader, &mut memory)?;
    let _held = args.retained(memory)?;
    for (name, spans) in &by_contig {
        for &span in spans {
            validate_bounds(&bounds, name, span)?;
        }
    }
    for (name, len) in genome {
        if args.has("-L") && !by_contig.contains_key(&name) {
            continue;
        }
        for part in subtract(
            Interval::new(0, len)?,
            by_contig.remove(&name).unwrap_or_default(),
        ) {
            bed(out, &name, part)?;
        }
    }
    Ok(())
}

fn validate_bounds(
    bounds: &BTreeMap<&str, u64>,
    contig: &str,
    interval: Interval,
) -> Result<(), Error> {
    let len = bounds
        .get(contig)
        .ok_or_else(|| invalid(format!("contig {:?} missing from genome", contig)))?;
    if interval.end() > *len {
        return Err(invalid(format!(
            "interval exceeds genome length for {:?}",
            contig
        )));
    }
    Ok(())
}

type AlignmentSpans = (Vec<Feature<()>>, Vec<Vec<Interval>>);

fn load_alignment_spans(
    args: &Args,
    path: &str,
    text: bool,
    memory: &mut usize,
) -> Result<AlignmentSpans, Error> {
    let mut names = Names::default();
    let mut rows = Vec::new();
    let mut blocks = Vec::new();
    let use_blocks = args.has("-split") || args.get("--unit") == Some("fragment");
    super::counting::visit(args, path, text, false, memory, |feature, budget| {
        let row = names.feature(
            budget,
            kira_intervals::formats::RecordView {
                contig: feature.contig,
                interval: feature.span,
                strand: feature.strand,
                payload: "",
            },
            (),
            0,
        )?;
        if use_blocks {
            *budget = budget
                .checked_sub(size_of_val(feature.blocks) + 32)
                .ok_or_else(|| invalid("alignment blocks exceed --memory-limit"))?;
            blocks.push(feature.blocks.to_vec());
        }
        rows.push(row);
        Ok(())
    })?;
    Ok((rows, blocks))
}

mod report;
mod streaming;
use kira_intervals::execution::{CoverageRequest, CoverageResult, Metric, Plan};
use report::report_ratio;

/// A bin owns its charge until the histogram is consumed or dropped.
struct Histogram {
    bins: BTreeMap<usize, u128>,
    memory: Reservation,
}
impl Histogram {
    fn new(pool: &Pool) -> Self {
        Self {
            bins: BTreeMap::new(),
            memory: pool.empty(Class::Scratch),
        }
    }
    fn add(&mut self, depth: usize, bases: u128) -> Result<(), Error> {
        match self.bins.entry(depth) {
            std::collections::btree_map::Entry::Occupied(mut bin) => *bin.get_mut() += bases,
            std::collections::btree_map::Entry::Vacant(bin) => {
                self.memory.grow(96)?;
                bin.insert(bases);
            }
        }
        Ok(())
    }

    fn merge(&mut self, other: Self) -> Result<(), Error> {
        for (depth, bases) in other.bins {
            self.add(depth, bases)?;
        }
        Ok(())
    }
}

fn endpoint_counts(args: &Args, alignment: bool, text: bool, out: Output<'_>) -> Result<(), Error> {
    let mut builder = kira_intervals::algorithms::EndpointBuilder::default();
    let mut remaining = args.budget.remaining;
    let mut insert = |contig: &str, span: Interval, memory: &mut usize| -> Result<(), Error> {
        if !span.is_empty() {
            *memory = memory
                .checked_sub(40 + contig.len())
                .ok_or_else(|| invalid("coverage endpoint arrays exceed --memory-limit"))?;
            builder.insert(contig, span);
        }
        Ok(())
    };
    let b = args.require("-b")?;
    if alignment {
        counting::visit(args, b, text, false, &mut remaining, |feature, memory| {
            insert(feature.contig, feature.span, memory)
        })?;
    } else {
        args.reader(b, "--b-format")?.0.visit_views(|entry| {
            if let EntryView::Record(row) = entry {
                insert(row.contig, row.interval, &mut remaining)?;
            }
            Ok(())
        })?;
    }
    let _index = args.retained(remaining)?;
    let index = builder.finish_with_threads(args.threads);
    let a = args.reader(args.require("-a")?, "--a-format")?.0;
    if args.threads == 1 {
        return a.visit_views(|entry| {
            if let EntryView::Record(row) = entry {
                report::write(
                    out,
                    row.payload,
                    CoverageResult::Count(index.count(row.contig, row.interval)),
                    false,
                )?;
            }
            Ok(())
        });
    }
    parallel::ordered_views(
        args,
        (remaining, 2048),
        |visit| a.visit_views(visit),
        0,
        || (),
        |(), entry, out| {
            if let EntryView::Record(row) = entry {
                report::write(
                    out,
                    row.payload,
                    CoverageResult::Count(index.count(row.contig, row.interval)),
                    false,
                )?;
            }
            Ok(())
        },
        out,
    )
}

fn join(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let a_path = args.require("-a")?;
    let b_path = args.require("-b")?;
    check_stdin([a_path, b_path])?;
    let binary_alignment = command == "coverage"
        && args
            .get("--b-format")
            .or_else(|| args.get("--format"))
            .map_or_else(
                || {
                    Path::new(b_path)
                        .extension()
                        .and_then(|ext| ext.to_str())
                        .is_some_and(|ext| {
                            ext.eq_ignore_ascii_case("bam") || ext.eq_ignore_ascii_case("cram")
                        })
                },
                |format| matches!(format, "bam" | "cram"),
            );
    let text_alignment = command == "coverage"
        && !binary_alignment
        && args
            .get("--b-format")
            .or_else(|| args.get("--format"))
            .map_or_else(
                || Format::infer(b_path).ok() == Some(Format::Sam),
                |f| f == "sam",
            );
    let alignment = binary_alignment || text_alignment;
    let by_block = match args.get("--denominator") {
        None | Some("span") => false,
        Some("blocks") if args.has("-split") => true,
        _ => return Err(invalid("--denominator expects span, or blocks with -split")),
    };
    if !binary_alignment && args.has("--reference") {
        return Err(invalid("--reference requires BAM/CRAM B input"));
    }
    if args.has("-g") && !args.has("-sorted") {
        return Err(invalid("coverage -g requires -sorted"));
    }
    if !alignment
        && command == "coverage"
        && [
            "--unit",
            "-p",
            "-q",
            "--primary-only",
            "--exclude-duplicates",
            "--exclude-qcfail",
            "--exclude-secondary",
            "--exclude-supplementary",
            "--missing-mapq",
        ]
        .iter()
        .any(|s| args.has(s))
    {
        return Err(invalid("alignment filters require SAM, BAM or CRAM input"));
    }
    let fragment = args.get("--unit") == Some("fragment");
    let precise = args.has("--high-precision");
    let request = CoverageRequest {
        metric: if args.has("-counts") {
            Metric::Count
        } else if args.has("-mean") {
            Metric::Mean
        } else if args.has("-d") {
            Metric::Positions
        } else if args.has("-hist") {
            Metric::Histogram
        } else {
            Metric::Breadth
        },
        split: args.has("-split"),
        block_denominator: by_block,
        fragment,
        sorted: args.has("-sorted"),
        stranded: args.has("-s") || args.has("-S"),
    };
    if command == "coverage" {
        match request.plan()? {
            Plan::Sweep => {
                return streaming::targets(args, alignment, text_alignment, request, out);
            }
            Plan::Endpoint => return endpoint_counts(args, alignment, text_alignment, out),
            Plan::Indexed => {}
            _ => unreachable!("coverage has no external or persistent inputs"),
        }
    }
    let mut budget = args.budget.remaining;
    let (a, a_format, b, blocks) = if alignment {
        let (rows, blocks) = load_alignment_spans(args, b_path, text_alignment, &mut budget)?;
        let (reader, format) = args.reader(a_path, "--a-format")?;
        (reader, format, rows, blocks)
    } else {
        let (reader, _) = args.reader(b_path, "--b-format")?;
        let mut rows = Vec::new();
        let mut blocks = Vec::new();
        let mut names = Names::default();
        for item in reader.projected(args.has("-split")) {
            let (row, parts) = item?;
            let row = names.feature(&mut budget, (&row).into(), (), 0)?;
            if args.has("-split") {
                let spans = parts.map_or_else(
                    || vec![row.interval],
                    kira_intervals::blocks::Blocks::into_parts,
                );
                budget = budget
                    .checked_sub(32 + size_of_val(spans.as_slice()))
                    .ok_or_else(|| invalid("blocks exceed --memory-limit"))?;
                blocks.push(spans);
            }
            rows.push(row);
        }
        let (a, a_format) = args.reader(a_path, "--a-format")?;
        (a, a_format, rows, blocks)
    };
    budget = budget
        .checked_sub(blocks.len().saturating_mul(size_of::<u64>()))
        .ok_or_else(|| invalid("block lengths exceed --memory-limit"))?;
    let lengths: Vec<u64> = blocks
        .iter()
        .map(|parts| parts.iter().map(|span| span.len()).sum())
        .collect();
    let _index = args.retained(budget)?;
    let index = Feature::index(&b, args.threads);
    let filter = Filter::new(args)?;
    let hist = request.metric == Metric::Histogram;
    let depth = hist || request.metric == Metric::Positions;
    let mean = request.metric == Metric::Mean;
    let breadth_only = command == "coverage" && !depth && !mean && !args.has("-counts");
    let ordered_breadth = breadth_only && !filter.split && !fragment;
    let event_cost: usize = if depth { 320 } else { 48 };
    let clip = ClipOutput::new(args)?;
    if args.has("-A") && args.has("--clip-output") {
        return Err(invalid("--clip-output requires clipped subtraction output"));
    }
    let reject = command == "subtract" && args.has("-A");
    let need_spans = !reject && !args.has("-counts") && !mean && !ordered_breadth;
    let mut summary = Histogram::new(args.memory());
    let collect_direct = need_spans && !args.has("-f") && !args.has("-F");
    let mut grand_length = 0u128;
    let max_parts = blocks.iter().map(Vec::len).max().unwrap_or(1);
    parallel::ordered_with_state(
        args,
        (budget, 2048),
        a.projected(filter.split),
        |(row, parts)| {
            let heap = parts
                .as_ref()
                .map_or(0, kira_intervals::blocks::Blocks::heap_bytes);
            let mut needed = heap;
            if need_spans {
                // A pair of ordered block lists creates at most m + n - 1 spans.
                let per_hit = event_cost.saturating_mul(
                    max_parts.saturating_sub(1) + parts.as_ref().map_or(1, |p| p.parts().len()),
                );
                let worst = per_hit.saturating_mul(b.len());
                let estimate = if worst > budget / (2 * (args.threads + 1)) {
                    per_hit.saturating_mul(index.count(&row.contig, row.interval))
                } else {
                    worst
                };
                needed = needed.saturating_add(estimate);
            }
            (
                row.contig.capacity() + row.payload.capacity() + heap,
                needed,
            )
        },
        (
            || (Histogram::new(args.memory()), 0u128),
            |(partial, length)| {
                grand_length += length;
                summary.merge(partial)
            },
        ),
        |(totals, total_length), (row, parts), out, budget| {
            let query = kira_intervals::blocks::BlockedInterval::new(&row.interval, parts.as_ref());
            let query_blocks = query.parts;
            let mut count = 0usize;
            let mut area = 0u128;
            let mut breadth = 0u64;
            let mut covered_end = 0u64;
            let mut spans = Vec::new();
            let _query = args.memory().reserve(
                Class::Active,
                2 * size_of::<kira_intervals::blocks::Projected>()
                    + row.contig.capacity()
                    + row.payload.capacity()
                    + parts
                        .as_ref()
                        .map_or(0, kira_intervals::blocks::Blocks::heap_bytes),
            )?;
            let mut events = args.memory().empty(Class::Scratch);
            let mut scratch = MemoryBudget { remaining: budget };
            scratch.reserve(
                parts
                    .as_ref()
                    .map_or(0, kira_intervals::blocks::Blocks::heap_bytes),
                "query blocks",
            )?;
            let mut status = Ok(());
            index.any(&row.contig, row.interval, |id, other| {
                if status.is_err() {
                    return true;
                }
                if !filter.strand_matches(row.strand, other.strand) {
                    return false;
                }
                let other_blocks = if filter.split || fragment {
                    blocks[id].as_slice()
                } else {
                    std::slice::from_ref(&other.interval)
                };
                let mut shared = 0;
                if !collect_direct {
                    shared = block_intersections(query_blocks, other_blocks)
                        .map(Interval::len)
                        .sum();
                    let other_length = lengths
                        .get(id)
                        .copied()
                        .unwrap_or_else(|| other.interval.len());
                    if shared == 0 || !filter.fractions(shared, query.length, other_length) {
                        return false;
                    }
                    count += 1;
                }
                if mean {
                    area += u128::from(shared);
                } else if ordered_breadth {
                    // IntervalIndex visits by start. Clipping to a fixed domain preserves that order.
                    let span = row.interval.intersection(other.interval).unwrap();
                    breadth += extend_breadth(span, &mut covered_end);
                } else if need_spans {
                    let before = spans.len();
                    for span in block_intersections(query_blocks, other_blocks) {
                        // Includes vector slack, sorted events, segments and optional zero runs.
                        status = scratch.reserve(event_cost, "overlap events");
                        if status.is_err() {
                            return true;
                        }
                        if spans.len() == spans.capacity() {
                            status = events.resize(
                                (spans.len() * 2)
                                    .max(4)
                                    .saturating_mul(size_of::<Interval>()),
                            );
                            if status.is_err() {
                                return true;
                            }
                        }
                        spans.push(span);
                    }
                    if collect_direct && spans.len() > before {
                        count += 1;
                    }
                }
                reject
            });
            status?;
            events.resize(spans.len().saturating_mul(event_cost))?;
            if command == "subtract" {
                if args.has("-A") {
                    if count == 0 {
                        writeln!(out, "{}", row.payload)?;
                    }
                } else {
                    let domains = if filter.split {
                        query_blocks
                    } else {
                        std::slice::from_ref(&row.interval)
                    };
                    subtract_blocks(domains, spans, |part| {
                        if write_clipped(out, (&row).into(), a_format, part, clip)? {
                            writeln!(out)?;
                        }
                        Ok(())
                    })?;
                    if row.interval.is_empty()
                        && write_clipped(out, (&row).into(), a_format, row.interval, clip)?
                    {
                        writeln!(out)?;
                    }
                }
                return Ok(());
            }
            if request.metric == Metric::Count {
                return report::write(out, &row.payload, CoverageResult::Count(count), precise);
            }
            let domain = request.domain(&row.interval, parts.as_ref());
            let span_length = domain.length;
            if depth {
                let segments = coverage(spans);
                let mut per_feature = Histogram::new(args.memory());
                let runs = with_zeros(row.interval, &segments)?;
                let mut remaining = domain.parts;
                for (run, depth) in runs {
                    // Walk both sorted partitions once. Keep genomic offsets for -d.
                    while let Some(&domain) = remaining.first() {
                        if domain.start() >= run.end() {
                            break;
                        }
                        if domain.end() <= run.end() {
                            remaining = &remaining[1..];
                        }
                        let Some(part) = run.intersection(domain) else {
                            continue;
                        };
                        if hist {
                            per_feature.add(depth, part.len().into())?;
                        } else {
                            for position in part.start()..part.end() {
                                report::write(
                                    out,
                                    &row.payload,
                                    CoverageResult::Position {
                                        offset: position - row.interval.start() + 1,
                                        depth,
                                    },
                                    precise,
                                )?;
                            }
                        }
                        if domain.end() > run.end() {
                            break;
                        }
                    }
                }
                if hist {
                    *total_length += u128::from(span_length);
                    for (depth, bases) in per_feature.bins {
                        totals.add(depth, bases)?;
                        report::write(
                            out,
                            &row.payload,
                            CoverageResult::Bin {
                                depth,
                                bases,
                                length: span_length.into(),
                            },
                            precise,
                        )?;
                    }
                }
            } else if mean {
                report::write(
                    out,
                    &row.payload,
                    CoverageResult::Mean {
                        area,
                        length: span_length,
                    },
                    precise,
                )?;
            } else {
                if !ordered_breadth {
                    breadth = merge(spans, 0).iter().map(|s| s.len()).sum();
                }
                report::write(
                    out,
                    &row.payload,
                    CoverageResult::Breadth {
                        count,
                        covered: breadth,
                        length: span_length,
                    },
                    precise,
                )?;
            }
            Ok(())
        },
        out,
    )?;
    if hist {
        for (depth, bases) in summary.bins {
            report::write(
                out,
                "all",
                CoverageResult::Bin {
                    depth,
                    bases,
                    length: grand_length,
                },
                precise,
            )?;
        }
    }
    Ok(())
}

fn with_zeros(
    domain: Interval,
    segments: &[kira_intervals::algorithms::CoverageSegment],
) -> Result<Vec<(Interval, usize)>, Error> {
    let mut output = Vec::new();
    let mut cursor = domain.start();
    for segment in segments {
        if cursor < segment.interval.start() {
            output.push((Interval::new(cursor, segment.interval.start())?, 0));
        }
        output.push((segment.interval, segment.depth));
        cursor = segment.interval.end();
    }
    if cursor < domain.end() {
        output.push((Interval::new(cursor, domain.end())?, 0));
    }
    Ok(output)
}

type GenomeCoverageInput = (Vec<(String, u64)>, BTreeMap<String, Vec<Interval>>, usize);

fn add_coverage(
    contigs: &mut BTreeMap<String, Vec<Interval>>,
    remaining: &mut usize,
    contig: &str,
    intervals: impl IntoIterator<Item = Interval>,
) -> Result<(), Error> {
    if !contigs.contains_key(contig) {
        *remaining = remaining
            .checked_sub(128 + contig.len())
            .ok_or_else(|| invalid("coverage contigs exceed --memory-limit"))?;
        contigs.insert(contig.to_owned(), Vec::new());
    }
    let spans = contigs
        .get_mut(contig)
        .expect("coverage contig was inserted");
    for span in intervals {
        *remaining = remaining
            .checked_sub(320)
            .ok_or_else(|| invalid("coverage events exceed --memory-limit"))?;
        spans.push(span);
    }
    Ok(())
}

fn genomecov_input(args: &Args) -> Result<GenomeCoverageInput, Error> {
    let policy = kira_intervals::formats::BlockPolicy {
        split_skips: args.has("-split"),
        split_deletions: !args.has("-ignoreD"),
    };
    let mut remaining;
    let mut contigs = BTreeMap::new();
    if let Some(path) = args.get("-ibam") {
        args.one_of(&["-i", "-ibam"])?;
        if args.has("-g") || args.has("--format") {
            return Err(invalid(
                "-ibam obtains format and reference dictionary from the alignment",
            ));
        }
        #[cfg(feature = "alignment")]
        {
            let mut input = super::alignment::alignment_input(path, args)?;
            let genome: Vec<_> = input
                .header()
                .reference_sequences()
                .iter()
                .map(|(name, reference)| {
                    let name = std::str::from_utf8(name.as_ref())
                        .map_err(|_| invalid("invalid UTF-8 reference name"))?;
                    Ok((
                        args.references.canonical(name).to_owned(),
                        reference.length().get() as u64,
                    ))
                })
                .collect::<Result<_, Error>>()?;
            remaining = args.budget.after_genome(&genome)?.remaining;
            if args.has("--unit") {
                counting::visit_with_policy(
                    args,
                    counting::Source::Binary(&mut input),
                    &mut remaining,
                    policy,
                    |feature, memory| {
                        add_coverage(
                            &mut contigs,
                            memory,
                            feature.contig,
                            feature.blocks.iter().copied(),
                        )
                    },
                )?;
                return Ok((genome, contigs, remaining));
            }
            while let Some(read) = input.next_mapped()? {
                add_coverage(
                    &mut contigs,
                    &mut remaining,
                    args.references.canonical(read.contig),
                    read.project(policy),
                )?;
            }
            return Ok((genome, contigs, remaining));
        }
        #[cfg(not(feature = "alignment"))]
        {
            let _ = path;
            return Err(invalid("genomecov -ibam requires the alignment feature"));
        }
    }
    if args.has("--reference") {
        return Err(invalid("--reference requires -ibam"));
    }
    check_stdin([args.input()?, args.require("-g")?])?;
    let genome = genome(args)?;
    remaining = args.budget.after_genome(&genome)?.remaining;
    let bounds: BTreeMap<_, _> = genome
        .iter()
        .map(|(name, len)| (name.as_str(), *len))
        .collect();
    if args.has("--unit") {
        counting::visit_with_policy(
            args,
            counting::Source::Sam(args.input()?),
            &mut remaining,
            policy,
            |feature, memory| {
                validate_bounds(&bounds, feature.contig, feature.span)?;
                add_coverage(
                    &mut contigs,
                    memory,
                    feature.contig,
                    feature.blocks.iter().copied(),
                )
            },
        )?;
        return Ok((genome, contigs, remaining));
    }
    let (reader, format) = args.reader(args.input()?, "--format")?;
    if args.has("-ignoreD") && format != Format::Sam {
        return Err(invalid("-ignoreD requires alignment input"));
    }
    reader.visit_views(|entry| {
        let EntryView::Record(row) = entry else {
            return Ok(());
        };
        validate_bounds(&bounds, row.contig, row.interval)?;
        if format == Format::Sam {
            let cigar = row
                .payload
                .split('\t')
                .nth(5)
                .ok_or_else(|| invalid("missing SAM CIGAR"))?;
            let blocks = kira_intervals::formats::sam_blocks(cigar, row.interval.start(), policy)?;
            add_coverage(&mut contigs, &mut remaining, row.contig, blocks)?;
        } else if args.has("-split") {
            add_coverage(
                &mut contigs,
                &mut remaining,
                row.contig,
                split_geometry(row.interval, row.payload, format)?,
            )?;
        } else {
            add_coverage(&mut contigs, &mut remaining, row.contig, [row.interval])?;
        }
        Ok(())
    })?;
    Ok((genome, contigs, remaining))
}

fn genomecov(args: &Args, out: Output<'_>) -> Result<(), Error> {
    args.one_of(&["-bg", "-bga", "-d", "-dz"])?;
    if args.has("-sorted") {
        if args.has("--unit") {
            return Err(invalid(
                "genomecov --unit requires grouping before depth calculation; omit -sorted",
            ));
        }
        return streaming::genome_depth(args, out);
    }
    let (genome, mut contigs, remaining) = genomecov_input(args)?;
    let _data = args.retained(remaining)?;
    let mut summary = Histogram::new(args.memory());
    let grand_total = genome.iter().map(|(_, len)| u128::from(*len)).sum::<u128>();
    let jobs = genome.into_iter().map(|(contig, len)| {
        let spans = contigs.remove(&contig).unwrap_or_default();
        Ok((contig, len, spans))
    });
    // Input intervals and event storage were charged before dispatch.
    parallel::ordered_with_state(
        args,
        (remaining, 1),
        jobs,
        |_| (0, 0),
        (
            || Histogram::new(args.memory()),
            |counts| summary.merge(counts),
        ),
        |counts, (contig, len, intervals), out, _| {
            let spans = coverage(intervals);
            for (span, depth) in with_zeros(Interval::new(0, len)?, &spans)? {
                if args.has("-bg") || args.has("-bga") {
                    if depth != 0 || args.has("-bga") {
                        writeln!(out, "{contig}\t{}\t{}\t{depth}", span.start(), span.end())?;
                    }
                } else if args.has("-d") || args.has("-dz") {
                    if depth != 0 || args.has("-d") {
                        for position in span.start()..span.end() {
                            writeln!(
                                out,
                                "{contig}\t{}\t{depth}",
                                position + u64::from(args.has("-d"))
                            )?;
                        }
                    }
                } else {
                    counts.add(depth, span.len().into())?;
                }
            }
            for (&depth, &count) in &counts.bins {
                writeln!(
                    out,
                    "{contig}\t{depth}\t{count}\t{len}\t{}",
                    report_ratio(count, u128::from(len), args.has("--high-precision"))
                )?;
            }
            Ok(())
        },
        out,
    )?;
    for (depth, count) in summary.bins {
        writeln!(
            out,
            "genome\t{depth}\t{count}\t{grand_total}\t{}",
            report_ratio(count, grand_total, args.has("--high-precision"))
        )?;
    }
    Ok(())
}

fn window(args: &Args, out: Output<'_>) -> Result<(), Error> {
    args.one_of(&["-c", "-u", "-v"])?;
    if args.has("-w") && (args.has("-l") || args.has("-r")) {
        return Err(invalid("-w cannot be used with -l or -r"));
    }
    args.one_of(&["-sm", "-Sm"])?;
    let width = args.number("-w", 1000u64)?;
    let left = args.number("-l", width)?;
    let right = args.number("-r", width)?;
    let (reader, b, memory) = load_pair(args)?;
    let _index = args.retained(memory.remaining)?;
    let index = IntervalIndex::with_threads(&b, args.threads, |_| true);
    for row in records(reader) {
        let row = row?;
        let (left, right) = if args.has("-sw") && row.strand == Strand::Minus {
            (right, left)
        } else {
            (left, right)
        };
        let span = Interval::new(
            row.interval.start().saturating_sub(left),
            row.interval.end().saturating_add(right),
        )?;
        if args.has("-c") && !args.has("-sm") && !args.has("-Sm") {
            writeln!(out, "{}\t{}", row.payload, index.count(&row.contig, span))?;
            continue;
        }
        let mut count = 0;
        let mut result = Ok(());
        index.any(&row.contig, span, |_, other| {
            let known = row.strand != Strand::Unknown && other.strand != Strand::Unknown;
            if (args.has("-sm") && (!known || row.strand != other.strand))
                || (args.has("-Sm") && (!known || row.strand == other.strand))
            {
                return false;
            }
            count += 1;
            if result.is_ok() && !args.has("-c") && !args.has("-u") && !args.has("-v") {
                result = writeln!(out, "{}\t{}", row.payload, other.payload);
            }
            args.has("-u") || args.has("-v") || result.is_err()
        });
        result?;
        if args.has("-c") {
            writeln!(out, "{}\t{count}", row.payload)?;
        }
        if (args.has("-u") && count != 0) || (args.has("-v") && count == 0) {
            writeln!(out, "{}", row.payload)?;
        }
    }
    Ok(())
}

struct Nearest<'a> {
    row: &'a Feature<Box<str>>,
    database: usize,
    ordinal: usize,
    distance: i128,
    priority: u8,
}

impl Nearest<'_> {
    fn rank(&self) -> (u8, u128) {
        (self.priority, self.distance.unsigned_abs())
    }
}

fn select_nearest(candidates: &mut Vec<Nearest<'_>>, limit: usize, ties: &str) {
    candidates.sort_unstable_by_key(|hit| {
        let ordinal = (hit.database, hit.ordinal);
        let tie_order = if ties == "last" {
            (usize::MAX - ordinal.0, usize::MAX - ordinal.1)
        } else {
            ordinal
        };
        (
            hit.rank(),
            if ties == "all" { hit.distance } else { 0 },
            tie_order,
        )
    });
    if ties == "all" {
        if let Some(rank) = candidates.get(limit - 1).map(Nearest::rank) {
            candidates.truncate(candidates.partition_point(|hit| hit.rank() <= rank));
        }
    } else {
        candidates.dedup_by(|next, previous| next.rank() == previous.rank());
        candidates.truncate(limit);
    }
}

fn closest(args: &Args, out: Output<'_>) -> Result<(), Error> {
    args.one_of(&["-d", "-D"])?;
    args.one_of(&["-names", "-filenames"])?;
    let ties = args.get("-t").unwrap_or("all");
    if !matches!(ties, "all" | "first" | "last") {
        return Err(invalid("-t must be all, first, or last"));
    }
    let direction = args.get("-D").unwrap_or("ref");
    if !matches!(direction, "ref" | "a" | "b") {
        return Err(invalid("-D must be ref, a, or b"));
    }
    if !args.has("-D")
        && ["-iu", "-id", "-fu", "-fd"]
            .iter()
            .any(|flag| args.has(flag))
    {
        return Err(invalid("directional flags require -D"));
    }
    let limit = args.number("-k", 1usize)?;
    if limit == 0 {
        return Err(invalid("-k must be positive"));
    }
    let min = args.number("--min-distance", 0u64)?;
    let max = args.number("--max-distance", u64::MAX)?;
    if min > max {
        return Err(invalid("minimum distance exceeds maximum distance"));
    }
    let databases = args.get("-mdb").unwrap_or("each");
    if !matches!(databases, "each" | "all") {
        return Err(invalid("-mdb must be each or all"));
    }

    let a = args.require("-a")?;
    let paths = args.list("-b");
    if paths.is_empty() {
        return Err(invalid("missing -b"));
    }
    if args.has("-names") && args.list("-names").len() != paths.len() {
        return Err(invalid("-names must contain one label per B input"));
    }
    check_stdin(std::iter::once(a).chain(paths.iter().map(String::as_str)))?;
    let mut memory = args.budget.remaining;
    let data = paths
        .iter()
        .map(|path| {
            let (reader, format) = args.reader(path, "--b-format")?;
            let mut rows = Vec::new();
            let mut names = Names::default();
            reader.visit_views(|entry| {
                if let EntryView::Record(row) = entry {
                    rows.push(names.feature(
                        &mut memory,
                        row,
                        Box::<str>::from(row.payload),
                        row.payload.len(),
                    )?);
                }
                Ok(())
            })?;
            Ok::<_, Error>((rows, format))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let declared = schema::RecordSchema::explicit_width(args)?;
    let mut right_schema: Option<schema::RecordSchema> = None;
    for (rows, format) in &data {
        let schema = schema::RecordSchema::from_text(
            *format,
            args.tsv_columns,
            rows.first().map(|row| row.payload.as_ref()),
            declared,
        )?;
        if let Some(previous) = right_schema {
            previous.require_compatible(schema)?;
        } else {
            right_schema = Some(schema);
        }
        for row in rows {
            schema.check(&row.payload)?;
        }
    }
    let right_schema = right_schema.expect("at least one B input");
    let filter = Filter::new(args)?;
    let strand_index = args.has("-s") || args.has("-S") || direction == "b";
    let strands: &[Option<Strand>] = if strand_index {
        &[
            Some(Strand::Plus),
            Some(Strand::Minus),
            Some(Strand::Unknown),
        ]
    } else {
        &[None]
    };
    let _index = args.retained(memory)?;
    let indices: Vec<_> = data
        .iter()
        .map(|(rows, _)| {
            strands
                .iter()
                .map(|&strand| {
                    IntervalIndex::projected(rows, args.threads, |row| {
                        strand.is_none_or(|s| s == row.strand).then(|| row.key())
                    })
                })
                .collect::<Vec<_>>()
        })
        .collect();
    let side_priority = |upstream| match upstream {
        true if args.has("-iu") => None,
        false if args.has("-id") => None,
        true if args.has("-fu") => Some(0),
        false if args.has("-fd") => Some(1),
        _ => Some(2),
    };
    let overlap_priority = (!args.has("-io")).then_some(2);
    let distance_column = args.has("-d") || args.has("-D");
    let labels: Vec<_> = paths
        .iter()
        .enumerate()
        .map(|(id, path)| {
            args.list("-names").get(id).cloned().unwrap_or_else(|| {
                if args.has("-filenames") {
                    path.clone()
                } else {
                    (id + 1).to_string()
                }
            })
        })
        .collect();
    let (reader, _) = args.reader(a, "--a-format")?;
    for entry in reader {
        let row = match entry? {
            Entry::Record(row) => row,
            Entry::Header(header) => {
                if args.has("-header") {
                    writeln!(out, "{header}")?;
                }
                continue;
            }
        };
        let mut scratch = args.memory().reserve(
            Class::Scratch,
            row.payload.capacity() + row.contig.capacity(),
        )?;
        let mut results = Vec::new();
        for (database, indexes) in indices.iter().enumerate() {
            let mut candidates = Vec::new();
            for (index, &strand) in indexes.iter().zip(strands) {
                if strand.is_some_and(|s| !filter.strand_matches(row.strand, s)) {
                    continue;
                }
                let reversed = (direction == "a" && row.strand == Strand::Minus)
                    || (direction == "b" && strand == Some(Strand::Plus));
                let search = kira_intervals::algorithms::NearestSearch {
                    min_distance: min,
                    max_distance: max,
                    max_ranks: limit,
                    left_priority: side_priority(!reversed),
                    right_priority: side_priority(reversed),
                    overlap_priority,
                };
                // Keep one winner per rank inside a strand partition when
                // the requested tie policy selects a single source record.
                let mut winner: Option<Nearest<'_>> = None;
                let mut status = Ok(());
                let mut retain = |candidate| {
                    if status.is_ok() {
                        status = scratch.grow(4 * size_of::<Nearest<'_>>());
                        if status.is_ok() {
                            candidates.push(candidate);
                        }
                    }
                };
                index.visit_nearest(
                    &row.contig,
                    row.interval,
                    search,
                    |ordinal, other, priority, distance| {
                        let left = other.interval.end() <= row.interval.start();
                        let signed = i128::from(distance);
                        let hit = Nearest {
                            row: other,
                            database,
                            ordinal,
                            priority,
                            distance: if left != reversed { -signed } else { signed },
                        };
                        if ties == "all" {
                            retain(hit);
                        } else {
                            if winner
                                .as_ref()
                                .is_some_and(|best| best.rank() != hit.rank())
                            {
                                retain(winner.take().unwrap());
                            }
                            if winner.as_ref().is_none_or(|best| {
                                if ties == "first" {
                                    hit.ordinal < best.ordinal
                                } else {
                                    hit.ordinal > best.ordinal
                                }
                            }) {
                                winner = Some(hit);
                            }
                        }
                    },
                );
                if let Some(hit) = winner {
                    retain(hit);
                }
                status?;
            }
            if databases == "each" {
                select_nearest(&mut candidates, limit, ties);
            }
            results.extend(candidates);
        }
        if databases == "all" {
            select_nearest(&mut results, limit, ties);
        }
        if results.is_empty() {
            write!(out, "{}", row.payload)?;
            if data.len() > 1 {
                write!(out, "\t.")?;
            }
            right_schema.write_null(out)?;
            if distance_column {
                write!(out, "\t-1")?;
            }
            writeln!(out)?;
        }
        for hit in results {
            write!(out, "{}", row.payload)?;
            if data.len() > 1 {
                write!(out, "\t{}", labels[hit.database])?;
            }
            write!(out, "\t{}", hit.row.payload)?;
            if distance_column {
                let distance = if args.has("-D") {
                    hit.distance
                } else {
                    hit.distance.abs()
                };
                write!(out, "\t{distance}")?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

fn map(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let column = args
        .number("-c", 5usize)?
        .checked_sub(1)
        .ok_or_else(|| invalid("-c must be positive"))?;
    let operation = args.get("-o").unwrap_or("sum");
    Aggregate::new(operation)?;
    args.one_of(&["-b", "--index"])?;
    if let Some(path) = args.get("--index") {
        let index = PersistentIndex::open_with_limit(path, args.memory().available())?;
        let _held = args.index_memory(&index)?;
        let _aliases = args.memory().reserve(
            Class::Index,
            if args.references.has_aliases() {
                index.contig_count().saturating_mul(80)
            } else {
                0
            },
        )?;
        let keys = IndexKeys::new(args, &index)?;
        let filter = Filter::new(args)?;
        let cached =
            index.numeric_column() == Some(column) && !matches!(operation, "distinct" | "collapse");
        let (reader, format) =
            super::alignment_join::Reader::open(args, args.require("-a")?, "--a-format", true)?;
        let reader = reader.inherit_projection(&index, format);
        return reader.visit_views(|entry| {
            let EntryView::Record(row) = entry else {
                return Ok(());
            };
            let mut values = Aggregate::new(operation)?;
            let mut found = false;
            let initial = args.memory().available();
            let mut remaining = initial;
            for hit in index.overlapping(keys.lookup(row.contig), row.interval) {
                if !filter.strand_matches(row.strand, hit.strand()) {
                    continue;
                }
                found = true;
                let number = if cached { hit.numeric() } else { None };
                let field = if number.is_some() {
                    ""
                } else {
                    hit.payload()
                        .split('\t')
                        .nth(column)
                        .ok_or_else(|| invalid(format!("B input lacks column {}", column + 1)))?
                };
                values.push_cached(field, number, &mut remaining)?;
            }
            let _scratch = args.memory().reserve(Class::Scratch, initial - remaining)?;
            write!(out, "{}\t", row.payload)?;
            if found {
                values.write(out)?;
            } else {
                out.write_all(args.get("-null").unwrap_or(".").as_bytes())?;
            }
            writeln!(out)?;
            Ok(())
        });
    }
    enum Field {
        Missing,
        Number(f64),
        Text(Box<str>),
    }
    let mut names = Names::default();
    let mut b = Vec::new();
    let mut budget = args.budget;
    check_stdin([args.require("-a")?, args.require("-b")?])?;
    let (right, _) = args.reader(args.require("-b")?, "--b-format")?;
    right.visit_views(|entry| {
        if let EntryView::Record(row) = entry {
            let field = match row.payload.split('\t').nth(column) {
                None => Field::Missing,
                Some(_) if operation == "count" => Field::Number(0.),
                Some(value) if matches!(operation, "distinct" | "collapse") => {
                    Field::Text(value.into())
                }
                Some(value) => match value.parse::<f64>() {
                    Ok(v) if v.is_finite() => Field::Number(v),
                    _ => Field::Text(value.into()),
                },
            };
            let bytes = match &field {
                Field::Text(s) => s.len(),
                _ => 0,
            };
            b.push(names.feature(&mut budget.remaining, row, field, bytes)?);
        }
        Ok(())
    })?;
    let (reader, _) = args.reader(args.require("-a")?, "--a-format")?;
    let _index = args.retained(budget.remaining)?;
    let index = Feature::index(&b, args.threads);
    let filter = Filter::new(args)?;
    for row in records(reader) {
        let row = row?;
        let mut values = Aggregate::new(operation)?;
        let mut remaining = budget.remaining;
        let mut found = false;
        let mut status = Ok(());
        index.visit(&row.contig, row.interval, |_, b| {
            if status.is_err() || !filter.strand_matches(row.strand, b.strand) {
                return;
            }
            found = true;
            status = match &b.payload {
                Field::Missing => Err(invalid(format!("B input lacks column {}", column + 1))),
                Field::Number(x) => values.push_cached("", Some(*x), &mut remaining),
                Field::Text(s) => values.push(s, &mut remaining),
            };
        });
        status?;
        let _scratch = args
            .memory()
            .reserve(Class::Scratch, budget.remaining - remaining)?;
        write!(out, "{}\t", row.payload)?;
        if found {
            values.write(out)?;
        } else {
            out.write_all(args.get("-null").unwrap_or(".").as_bytes())?;
        }
        writeln!(out)?;
    }
    Ok(())
}

fn jaccard(args: &Args, out: Output<'_>) -> Result<(), Error> {
    check_stdin([args.require("-a")?, args.require("-b")?])?;
    let mut memory = args.budget.remaining;
    let mut right = compact::intervals(
        args.reader(args.require("-b")?, "--b-format")?.0,
        &mut memory,
    )?;
    let left = compact::intervals(
        args.reader(args.require("-a")?, "--a-format")?.0,
        &mut memory,
    )?;
    let _held = args.retained(memory)?;
    let mut total = 0u128;
    let mut overlap = 0u128;
    let mut intersections = 0u128;
    for (name, a) in left {
        let a = merge(a, 0);
        let b = merge(right.remove(&name).unwrap_or_default(), 0);
        total += a
            .iter()
            .chain(&b)
            .map(|span| u128::from(span.len()))
            .sum::<u128>();
        let mut a = a.iter().peekable();
        let mut b = b.iter().peekable();
        while let (Some(&left), Some(&right)) = (a.peek().copied(), b.peek().copied()) {
            if let Some(span) = left.intersection(right) {
                overlap += u128::from(span.len());
                intersections += 1;
            }
            if left.end() <= right.end() {
                a.next();
            } else {
                b.next();
            }
        }
    }
    for b in right.into_values() {
        total += merge(b, 0)
            .iter()
            .map(|span| u128::from(span.len()))
            .sum::<u128>();
    }
    let union = total - overlap;
    writeln!(
        out,
        "intersection\tunion\tjaccard\tn_intersections\n{overlap}\t{union}\t{}\t{intersections}",
        report_ratio(overlap, union, args.has("--high-precision"))
    )?;
    Ok(())
}

mod tracks;
fn multitrack(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let paths = args.list("-i");
    if paths.len() < 2 {
        return Err(invalid("-i requires at least two inputs"));
    }
    check_stdin(paths.iter().map(String::as_str).chain(args.get("-g")))?;
    let names = args.list("-names");
    if !names.is_empty() && names.len() != paths.len() {
        return Err(invalid("-names must contain one label per input"));
    }
    if args.has("-empty") != args.has("-g") {
        return Err(invalid("-empty and -g must be used together"));
    }
    let union = command == "unionbedg";
    if !union && args.has("-filler") {
        return Err(invalid("-filler applies only to unionbedg"));
    }
    let genome = if args.has("-g") {
        genome(args)?
    } else {
        Vec::new()
    };
    let labels: Vec<_> = (0..paths.len())
        .map(|id| {
            names
                .get(id)
                .cloned()
                .unwrap_or_else(|| (id + 1).to_string())
        })
        .collect();
    if args.has("-header") {
        write!(out, "chrom\tstart\tend")?;
        if !union {
            write!(out, "\tnum\tlist")?;
        }
        for label in &labels {
            write!(out, "\t{label}")?;
        }
        writeln!(out)?;
    }
    tracks::combine(args, union, genome, &labels, out)
}

pub(super) fn run(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    match command {
        "merge" | "cluster" => merge_cluster(command, args, out),
        "complement" => complement(args, out),
        "subtract" | "coverage" => {
            args.one_of(&["-counts", "-mean", "-d", "-hist"])?;
            join(command, args, out)
        }
        "genomecov" => genomecov(args, out),
        "window" => window(args, out),
        "closest" => closest(args, out),
        "map" => map(args, out),
        "jaccard" => jaccard(args, out),
        "multiinter" | "unionbedg" => multitrack(command, args, out),
        _ => Err(invalid(format!("unsupported command {command:?}"))),
    }
}
