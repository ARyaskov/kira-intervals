use super::{CoverageRequest, CoverageResult, Fraction, JoinRequest, Metric, Plan};
use crate::{
    Error, Interval, Record, Strand,
    algorithms::{CoverageSegment, EndpointBuilder, EndpointIndex, IntervalIndex, coverage, merge},
    blocks::{BlockedInterval, OverlapMetrics, block_intersections, extend_breadth},
    memory::{Class, Pool, Reservation},
    reference::ReferenceDictionary,
};
use std::{collections::BTreeMap, ops::ControlFlow};

fn invalid(message: &str) -> Error {
    Error::Invalid(message.into())
}

/// Borrowed feature and optional sorted, disjoint blocks in genomic coordinates.
#[derive(Clone, Copy)]
pub struct Feature<'a> {
    pub record: &'a Record,
    blocks: Option<&'a [Interval]>,
}

impl<'a> Feature<'a> {
    pub fn new(record: &'a Record) -> Self {
        Self {
            record,
            blocks: None,
        }
    }

    /// Attach already projected blocks. An empty slice covers zero bases.
    pub fn with_blocks(mut self, blocks: &'a [Interval]) -> Result<Self, Error> {
        let extent = self.record.interval;
        if blocks
            .iter()
            .any(|b| b.is_empty() || b.start() < extent.start() || b.end() > extent.end())
            || blocks.windows(2).any(|w| w[0].end() > w[1].start())
        {
            return Err(invalid(
                "blocks must be positive, ordered and disjoint inside the span",
            ));
        }
        self.blocks = Some(blocks);
        Ok(self)
    }

    fn geometry(&self, split: bool) -> BlockedInterval<'_> {
        if split && let Some(blocks) = self.blocks {
            BlockedInterval::from_parts(blocks)
        } else {
            BlockedInterval::new(&self.record.interval, None)
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum StrandFilter {
    #[default]
    Any,
    Same,
    Opposite,
}

impl StrandFilter {
    pub fn matches(self, a: Strand, b: Strand) -> bool {
        match self {
            Self::Any => true,
            Self::Same | Self::Opposite => {
                a != Strand::Unknown && b != Strand::Unknown && (a == b) == (self == Self::Same)
            }
        }
    }
}

#[derive(Clone, Copy, Default)]
pub struct OverlapFilter {
    pub strand: StrandFilter,
    pub split: bool,
    pub minimum_left: Fraction,
    pub minimum_right: Fraction,
    pub either: bool,
}

impl OverlapFilter {
    pub fn fractions(self, overlap: u64, left: u64, right: u64) -> bool {
        let left = self.minimum_left.accepts(overlap, left);
        let right = self.minimum_right.accepts(overlap, right);
        if self.either {
            left || right
        } else {
            left && right
        }
    }

    fn filtered(self) -> bool {
        self.split
            || self.strand != StrandFilter::Any
            || !self.minimum_left.is_zero()
            || !self.minimum_right.is_zero()
    }

    fn includes(self, a: Feature<'_>, b: Feature<'_>) -> Option<OverlapMetrics> {
        if !self.strand.matches(a.record.strand, b.record.strand) {
            return None;
        }
        let metrics = a.geometry(self.split).overlap(b.geometry(self.split));
        (metrics.shared_bases != 0
            && self.fractions(
                metrics.shared_bases,
                metrics.left_bases,
                metrics.right_bases,
            ))
        .then_some(metrics)
    }
}

/// Physical plans for interval collections supplied by the caller.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Algorithm {
    #[default]
    Auto,
    Indexed,
    Endpoint,
}

impl Algorithm {
    fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Indexed => "indexed",
            Self::Endpoint => "endpoint",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntersectionOutput {
    Hits,
    Count,
    Exists,
}

#[derive(Clone, Copy)]
pub struct IntersectionRequest {
    pub filter: OverlapFilter,
    pub algorithm: Algorithm,
    pub output: IntersectionOutput,
}

#[derive(Debug, PartialEq, Eq)]
pub enum IntersectionEvent {
    Hit { right: usize, shared_bases: u64 },
    Count(usize),
    Exists(bool),
}

#[derive(Clone, Copy)]
pub struct CoverageOptions {
    pub metric: Metric,
    pub filter: OverlapFilter,
    pub block_denominator: bool,
    pub algorithm: Algorithm,
}

#[derive(Clone, Copy, Debug)]
pub enum CoverageEvent {
    Target {
        left: usize,
        value: CoverageResult,
    },
    TotalBin {
        depth: usize,
        bases: u128,
        length: u128,
    },
}

/// Shared managed memory, canonical names and index build concurrency.
pub struct ExecutionContext {
    references: ReferenceDictionary,
    threads: usize,
}

impl ExecutionContext {
    /// Build a context using the supplied dictionary and its memory pool.
    pub fn new(references: ReferenceDictionary, threads: usize) -> Result<Self, Error> {
        if !(1..=256).contains(&threads) {
            return Err(invalid("threads must be between 1 and 256"));
        }
        Ok(Self {
            references,
            threads,
        })
    }

    pub fn references(&self) -> &ReferenceDictionary {
        &self.references
    }

    pub fn memory(&self) -> &Pool {
        self.references.memory()
    }

    fn prepare<'a>(
        &'a self,
        request: JoinRequest,
        algorithm: Algorithm,
        records: &'a [Feature<'a>],
    ) -> Result<(Index<'a>, Reservation), Error> {
        let plan = request.plan(algorithm.name())?;
        let mut memory = self.memory().empty(Class::Index);
        let index = match plan {
            Plan::Endpoint => {
                let mut builder = EndpointBuilder::default();
                for feature in records {
                    let row = feature.record;
                    if !row.interval.is_empty() {
                        memory.grow(128 + self.references.canonical(&row.contig).len())?;
                        builder.insert(self.references.canonical(&row.contig), row.interval);
                    }
                }
                Index::Endpoint(builder.finish_with_threads(self.threads))
            }
            Plan::Indexed => {
                for feature in records {
                    if !feature.record.interval.is_empty() {
                        memory
                            .grow(160 + self.references.canonical(&feature.record.contig).len())?;
                    }
                }
                Index::Indexed(IntervalIndex::projected(records, self.threads, |r| {
                    Some((
                        self.references.canonical(&r.record.contig),
                        r.record.interval,
                    ))
                }))
            }
            _ => unreachable!("borrowed requests only select in-memory plans"),
        };
        Ok((index, memory))
    }

    /// Emit in left input order. Right hits use index coordinate order and source ordinals.
    /// A callback error stops traversal and releases managed memory.
    pub fn intersect(
        &self,
        request: IntersectionRequest,
        left: &[Feature<'_>],
        right: &[Feature<'_>],
        mut emit: impl FnMut(usize, IntersectionEvent) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let (index, _memory) = self.prepare(
            JoinRequest {
                sorted: false,
                persistent: false,
                summary_only: request.output != IntersectionOutput::Hits,
                filtered: request.filter.filtered(),
            },
            request.algorithm,
            right,
        )?;
        for (id, &a) in left.iter().enumerate() {
            let key = self.references.canonical(&a.record.contig);
            let common = |b| request.filter.includes(a, b);
            let result = match (&index, request.output) {
                (Index::Endpoint(index), output) => {
                    let count = index.count(key, a.record.interval);
                    if output == IntersectionOutput::Count {
                        IntersectionEvent::Count(count)
                    } else {
                        IntersectionEvent::Exists(count != 0)
                    }
                }
                (Index::Indexed(index), IntersectionOutput::Exists) => IntersectionEvent::Exists(
                    index.any(key, a.record.interval, |_, b| common(*b).is_some()),
                ),
                (Index::Indexed(index), IntersectionOutput::Count) => {
                    let mut count = 0;
                    index.visit(key, a.record.interval, |_, b| {
                        count += usize::from(common(*b).is_some())
                    });
                    IntersectionEvent::Count(count)
                }
                (Index::Indexed(index), IntersectionOutput::Hits) => {
                    if let ControlFlow::Break(e) =
                        index.try_visit(key, a.record.interval, |right, b| {
                            let Some(metrics) = common(*b) else {
                                return ControlFlow::Continue(());
                            };
                            match emit(
                                id,
                                IntersectionEvent::Hit {
                                    right,
                                    shared_bases: metrics.shared_bases,
                                },
                            ) {
                                Ok(()) => ControlFlow::Continue(()),
                                Err(e) => ControlFlow::Break(e),
                            }
                        })
                    {
                        return Err(e);
                    }
                    continue;
                }
            };
            emit(id, result)?;
        }
        Ok(())
    }

    /// Emit metric rows in target order, with aggregate bins after target rows.
    pub fn coverage(
        &self,
        request: CoverageOptions,
        targets: &[Feature<'_>],
        features: &[Feature<'_>],
        mut emit: impl FnMut(CoverageEvent) -> Result<(), Error>,
    ) -> Result<(), Error> {
        CoverageRequest {
            metric: request.metric,
            split: request.filter.split,
            block_denominator: request.block_denominator,
            fragment: false,
            stranded: request.filter.strand != StrandFilter::Any,
            sorted: false,
        }
        .plan()?;
        let (index, _memory) = self.prepare(
            JoinRequest {
                sorted: false,
                persistent: false,
                summary_only: request.metric == Metric::Count,
                filtered: request.filter.filtered(),
            },
            request.algorithm,
            features,
        )?;
        let mut totals = Histogram::new(self.memory());
        let mut total_length = 0u128;
        for (left, &target) in targets.iter().enumerate() {
            let mut report = |value| emit(CoverageEvent::Target { left, value });
            let key = self.references.canonical(&target.record.contig);
            let span = target.record.interval;
            let domain = target.geometry(request.block_denominator);
            let Index::Indexed(index) = &index else {
                let Index::Endpoint(index) = &index else {
                    unreachable!()
                };
                report(CoverageResult::Count(index.count(key, span)))?;
                continue;
            };
            let mut reduction = Reduction {
                count: 0,
                area: 0,
                covered: 0,
                covered_end: 0,
                spans: Vec::new(),
                memory: self.memory().empty(Class::Scratch),
            };
            let result = index.try_visit(key, span, |_, feature| {
                reduction.hit(request, target, *feature)
            });
            if let ControlFlow::Break(error) = result {
                return Err(error);
            }
            match request.metric {
                Metric::Count => report(CoverageResult::Count(reduction.count))?,
                Metric::Mean => report(CoverageResult::Mean {
                    area: reduction.area,
                    length: domain.length,
                })?,
                Metric::Breadth => {
                    let covered = if request.filter.split {
                        merge(reduction.spans, 0).iter().map(|x| x.len()).sum()
                    } else {
                        reduction.covered
                    };
                    report(CoverageResult::Breadth {
                        count: reduction.count,
                        covered,
                        length: domain.length,
                    })?;
                }
                Metric::Histogram | Metric::Positions => {
                    let segments = coverage(reduction.spans);
                    let mut bins = Histogram::new(self.memory());
                    for (interval, depth) in depth_runs(domain.parts, &segments) {
                        if request.metric == Metric::Histogram {
                            bins.add(depth, interval.len().into())?;
                        } else {
                            for pos in interval.start()..interval.end() {
                                report(CoverageResult::Position {
                                    offset: pos - span.start() + 1,
                                    depth,
                                })?;
                            }
                        }
                    }
                    if request.metric == Metric::Histogram {
                        total_length += u128::from(domain.length);
                        for (&depth, &bases) in &bins.values {
                            totals.add(depth, bases)?;
                            report(CoverageResult::Bin {
                                depth,
                                bases,
                                length: domain.length.into(),
                            })?;
                        }
                    }
                }
            }
        }
        for (depth, bases) in totals.values {
            emit(CoverageEvent::TotalBin {
                depth,
                bases,
                length: total_length,
            })?;
        }
        Ok(())
    }
}

enum Index<'a> {
    Endpoint(EndpointIndex),
    Indexed(IntervalIndex<'a, Feature<'a>>),
}

struct Reduction {
    count: usize,
    area: u128,
    covered: u64,
    covered_end: u64,
    spans: Vec<Interval>,
    memory: Reservation,
}

impl Reduction {
    fn hit(
        &mut self,
        options: CoverageOptions,
        target: Feature<'_>,
        feature: Feature<'_>,
    ) -> ControlFlow<Error> {
        if let Some(metrics) = options.filter.includes(target, feature) {
            self.count += 1;
            self.area += u128::from(metrics.shared_bases);
            if options.metric == Metric::Breadth && !options.filter.split {
                if let Some(span) = target.record.interval.intersection(feature.record.interval) {
                    // Index traversal preserves start order, including after clipping.
                    self.covered += extend_breadth(span, &mut self.covered_end);
                }
            } else if matches!(
                options.metric,
                Metric::Breadth | Metric::Histogram | Metric::Positions
            ) {
                let a = target.geometry(options.filter.split);
                let b = feature.geometry(options.filter.split);
                for hit in block_intersections(a.parts, b.parts) {
                    // Include interval vector slack, the two boundaries and depth run storage.
                    if let Err(e) = self.memory.grow(256) {
                        return ControlFlow::Break(e);
                    }
                    self.spans.push(hit);
                }
            }
        }
        ControlFlow::Continue(())
    }
}

struct Histogram {
    memory: Reservation,
    values: BTreeMap<usize, u128>,
}

impl Histogram {
    fn new(pool: &Pool) -> Self {
        Self {
            memory: pool.empty(Class::Scratch),
            values: BTreeMap::new(),
        }
    }
    fn add(&mut self, depth: usize, bases: u128) -> Result<(), Error> {
        use std::collections::btree_map::Entry;
        match self.values.entry(depth) {
            Entry::Occupied(mut entry) => *entry.get_mut() += bases,
            Entry::Vacant(entry) => {
                self.memory.grow(if depth == 0 { 512 } else { 256 })?;
                entry.insert(bases);
            }
        }
        Ok(())
    }
}

fn depth_runs<'a>(
    domains: &'a [Interval],
    segments: &'a [CoverageSegment],
) -> impl Iterator<Item = (Interval, usize)> + 'a {
    let mut domains = domains.iter().copied();
    let mut cursor = domains.next();
    let mut index = 0;
    std::iter::from_fn(move || {
        while let Some(domain) = cursor {
            if domain.is_empty() {
                cursor = domains.next();
                continue;
            }
            while segments
                .get(index)
                .is_some_and(|s| s.interval.end() <= domain.start())
            {
                index += 1;
            }
            let (end, depth) = match segments.get(index) {
                Some(s) if s.interval.start() <= domain.start() => {
                    (s.interval.end().min(domain.end()), s.depth)
                }
                Some(s) => (s.interval.start().min(domain.end()), 0),
                None => (domain.end(), 0),
            };
            cursor = if end < domain.end() {
                Some(Interval::new(end, domain.end()).expect("ordered remainder"))
            } else {
                domains.next()
            };
            return Some((
                Interval::new(domain.start(), end).expect("ordered boundaries"),
                depth,
            ));
        }
        None
    })
}
