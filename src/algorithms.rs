//! Deterministic operations on zero-based half-open intervals.
//!
//! An empty interval contributes neither overlaps nor covered bases. The
//! algorithms in this module are independent of record serialization.

use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BinaryHeap, HashMap};
use std::iter::Fuse;
use std::ops::ControlFlow;
use std::sync::Arc;

use crate::{
    Error, Interval, Record,
    blocks::{Blocks, IntoProjected, Projected},
};

mod count_sweep;
pub use count_sweep::CountSweep;

static INDEX_WORKERS_CREATED: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// Total contig build workers started in this process.
pub fn index_workers_created() -> usize {
    INDEX_WORKERS_CREATED.load(std::sync::atomic::Ordering::Relaxed)
}

// Independent buckets may contain very different numbers of entries.
fn build_contigs<K, T: Send>(
    buckets: &mut HashMap<K, T>,
    threads: usize,
    cost: impl Fn(&T) -> usize,
    build: impl Fn(&mut T) + Sync,
) {
    let n = threads.clamp(1, 256).min(buckets.len());
    if n < 2 {
        buckets.values_mut().for_each(build);
        return;
    }
    let entries = buckets.values().map(&cost).sum::<usize>();
    let n = n.min(entries / 1024);
    if n < 2 {
        buckets.values_mut().for_each(build);
        return;
    }
    let mut buckets: Vec<_> = buckets.values_mut().collect();
    buckets.sort_unstable_by_key(|bucket| Reverse(cost(bucket)));
    let mut loads = BinaryHeap::from_iter((0..n).map(|i| Reverse((0usize, i))));
    let mut partitions: Vec<Vec<&mut T>> = (0..n).map(|_| Vec::new()).collect();
    for bucket in buckets {
        let mut load = loads.peek_mut().expect("at least one partition");
        let Reverse((weight, partition)) = *load;
        *load = Reverse((weight.saturating_add(cost(bucket)), partition));
        partitions[partition].push(bucket);
    }
    std::thread::scope(|scope| {
        for partition in partitions {
            let build = &build;
            scope.spawn(move || partition.into_iter().for_each(build));
            INDEX_WORKERS_CREATED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    });
}

#[derive(Debug)]
struct Entry {
    interval: Interval,
    record: usize,
}

#[derive(Debug, Default)]
struct ContigIndex {
    entries: Vec<Entry>,
    // Each entry is the midpoint of one subtree. The corresponding value
    // stores the largest end coordinate anywhere in that subtree.
    max_ends: Vec<u64>,
    ends: std::sync::OnceLock<Vec<(u64, usize)>>,
}

impl ContigIndex {
    fn build(&mut self) {
        self.entries.sort_unstable_by_key(|entry| {
            (entry.interval.start(), entry.interval.end(), entry.record)
        });
        self.max_ends.resize(self.entries.len(), 0);
        build_max_ends(&self.entries, &mut self.max_ends);
    }

    fn ends(&self) -> &[(u64, usize)] {
        self.ends.get_or_init(|| {
            let mut ends: Vec<_> = self
                .entries
                .iter()
                .enumerate()
                .map(|(position, entry)| (entry.interval.end(), position))
                .collect();
            ends.sort_unstable();
            ends
        })
    }
}

/// An immutable per-contig overlap and endpoint index borrowing source records.
///
/// The index retains one entry per nonempty source record, including duplicates.
/// Its construction uses O(n) auxiliary storage and O(n log n) time. Traversal
/// reports hits in ascending start, end, and original record position order.
#[derive(Debug)]
pub struct IntervalIndex<'a, T = Record> {
    records: &'a [T],
    contigs: HashMap<&'a str, ContigIndex>,
}

/// Filters for ordered endpoint traversal. Lower priority values rank first.
/// An absent side priority disables that side. Overlaps have a separate
/// priority because they are neither upstream nor downstream.
#[derive(Clone, Copy, Debug)]
pub struct NearestSearch {
    pub min_distance: u64,
    pub max_distance: u64,
    pub max_ranks: usize,
    pub left_priority: Option<u8>,
    pub right_priority: Option<u8>,
    pub overlap_priority: Option<u8>,
}

impl<'a> IntervalIndex<'a> {
    /// Index the records. Empty records never produce overlap or nearest hits.
    pub fn new(records: &'a [Record]) -> Self {
        Self::with_filter(records, |_| true)
    }

    /// Index a subset while retaining source ordinals.
    pub fn with_filter(records: &'a [Record], keep: impl FnMut(&Record) -> bool) -> Self {
        Self::with_threads(records, 1, keep)
    }

    /// Build independent contigs concurrently after assigning source ordinals.
    pub fn with_threads(
        records: &'a [Record],
        threads: usize,
        mut keep: impl FnMut(&Record) -> bool,
    ) -> Self {
        Self::projected(records, threads, |row| {
            keep(row).then_some((row.contig.as_str(), row.interval))
        })
    }
}

impl<'a, T> IntervalIndex<'a, T> {
    /// Borrow arbitrary rows and index their coordinates once. Returning None
    /// omits a row without changing the ordinals of subsequent rows.
    pub fn projected(
        records: &'a [T],
        threads: usize,
        mut project: impl FnMut(&'a T) -> Option<(&'a str, Interval)>,
    ) -> Self {
        let mut contigs = HashMap::<&str, ContigIndex>::new();
        for (record, value) in records.iter().enumerate() {
            if let Some((name, interval)) = project(value)
                && !interval.is_empty()
            {
                contigs
                    .entry(name)
                    .or_default()
                    .entries
                    .push(Entry { interval, record });
            }
        }
        build_contigs(
            &mut contigs,
            threads,
            |bucket| bucket.entries.len(),
            ContigIndex::build,
        );
        Self { records, contigs }
    }

    /// Visit overlaps without allocating a hit buffer.
    ///
    /// The callback receives the zero-based source record position and a
    /// borrowed record. A subtree can be skipped when all its records end at
    /// or before the query start, or start at or after the query end.
    pub fn visit(&self, contig: &str, query: Interval, mut visitor: impl FnMut(usize, &'a T)) {
        let _: ControlFlow<()> = self.try_visit(contig, query, |id, r| {
            visitor(id, r);
            ControlFlow::Continue(())
        });
    }

    /// Stop the traversal immediately when the visitor breaks, preserving its result.
    pub fn try_visit<B>(
        &self,
        contig: &str,
        query: Interval,
        mut visitor: impl FnMut(usize, &'a T) -> ControlFlow<B>,
    ) -> ControlFlow<B> {
        if !query.is_empty()
            && let Some(index) = self.contigs.get(contig)
        {
            return visit_subtree(&index.entries, &index.max_ends, query, &mut |entry| {
                visitor(entry.record, &self.records[entry.record])
            });
        }
        ControlFlow::Continue(())
    }

    /// Test a predicate only until its first matching overlap.
    pub fn any(
        &self,
        contig: &str,
        query: Interval,
        mut matches: impl FnMut(usize, &'a T) -> bool,
    ) -> bool {
        self.try_visit(contig, query, |id, r| {
            if matches(id, r) {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            }
        })
        .is_break()
    }

    pub fn exists(&self, contig: &str, query: Interval) -> bool {
        self.any(contig, query, |_, _| true)
    }

    /// Count overlapping records without enumerating hits. The first endpoint query per contig
    /// builds the sorted ends in O(n log n). Subsequent counts take O(log n).
    ///
    /// For a nonempty query, every indexed record ending by the query start is
    /// among the records starting before the query end.
    pub fn count(&self, contig: &str, query: Interval) -> usize {
        if query.is_empty() {
            return 0;
        }
        self.contigs.get(contig).map_or(0, |index| {
            let starts_before_end = index
                .entries
                .partition_point(|entry| entry.interval.start() < query.end());
            let ends_by_start = index
                .ends()
                .partition_point(|&(end, _)| end <= query.start());
            starts_before_end - ends_by_start
        })
    }

    /// Visit the first requested number of distinct (priority, distance)
    /// ranks, including every tie. Bounds are inclusive. Search begins at
    /// the requested minimum on each side and stops after the last rank.
    pub fn visit_nearest(
        &self,
        contig: &str,
        query: Interval,
        search: NearestSearch,
        mut visit: impl FnMut(usize, &'a T, u8, u64),
    ) {
        if query.is_empty() || search.max_ranks == 0 || search.min_distance > search.max_distance {
            return;
        }
        let Some(index) = self.contigs.get(contig) else {
            return;
        };

        let offset = search.min_distance.saturating_sub(1);
        let mut left = query
            .start()
            .checked_sub(offset)
            .filter(|_| search.left_priority.is_some() && search.max_distance > 0)
            .map_or(0, |bound| {
                index.ends().partition_point(|&(end, _)| end <= bound)
            });
        let mut right = query
            .end()
            .checked_add(offset)
            .filter(|_| search.right_priority.is_some() && search.max_distance > 0)
            .map_or(index.entries.len(), |bound| {
                index
                    .entries
                    .partition_point(|entry| entry.interval.start() < bound)
            });
        let mut overlap = search
            .overlap_priority
            .filter(|_| search.min_distance == 0)
            .map(|priority| (priority, 0));

        let mut ranks = 0;
        let mut previous = None;
        loop {
            let left_rank = left.checked_sub(1).map(|i| {
                (
                    search.left_priority.unwrap(),
                    query.start() - index.ends()[i].0 + 1,
                )
            });
            let right_rank = index.entries.get(right).map(|entry| {
                (
                    search.right_priority.unwrap(),
                    entry.interval.start() - query.end() + 1,
                )
            });
            let Some(rank) = [left_rank, right_rank, overlap]
                .into_iter()
                .flatten()
                .filter(|&(_, distance)| distance <= search.max_distance)
                .min()
            else {
                break;
            };
            if previous != Some(rank) && ranks == search.max_ranks {
                break;
            }
            let (priority, distance) = rank;
            if overlap == Some(rank) {
                overlap = None;
                let mut found = false;
                self.visit(contig, query, |ordinal, record| {
                    found = true;
                    visit(ordinal, record, priority, distance);
                });
                if !found {
                    continue;
                }
            } else {
                let entry = if left_rank == Some(rank) {
                    left -= 1;
                    &index.entries[index.ends()[left].1]
                } else {
                    let entry = &index.entries[right];
                    right += 1;
                    entry
                };
                visit(
                    entry.record,
                    &self.records[entry.record],
                    priority,
                    distance,
                );
            }
            if previous != Some(rank) {
                previous = Some(rank);
                ranks += 1;
            }
        }
    }

    /// Return all equally nearest records on the contig, in index order.
    ///
    /// The tuple contains the source record position, borrowed record, and
    /// unsigned distance. Overlaps have distance zero, adjacent intervals
    /// have distance one, and other intervals have distance equal to the
    /// intervening gap plus one. Empty queries have no nearest hits.
    pub fn closest(&self, contig: &str, query: Interval) -> Vec<(usize, &'a T, u64)> {
        if query.is_empty() {
            return Vec::new();
        }
        let Some(index) = self.contigs.get(contig) else {
            return Vec::new();
        };

        let mut hits = Vec::new();
        self.visit(contig, query, |position, record| {
            hits.push((position, record, 0))
        });
        if !hits.is_empty() {
            return hits;
        }

        let left_end = index
            .ends()
            .partition_point(|&(end, _)| end <= query.start());
        let left = index.ends()[..left_end].last().map(|&(end, _)| {
            let first = index.ends()[..left_end].partition_point(|&(value, _)| value < end);
            (query.start() - end + 1, &index.ends()[first..left_end])
        });

        let right_start = index
            .entries
            .partition_point(|entry| entry.interval.start() < query.end());
        let right = index.entries.get(right_start).map(|entry| {
            let start = entry.interval.start();
            let tail = &index.entries[right_start..];
            let count = tail.partition_point(|entry| entry.interval.start() == start);
            (start - query.end() + 1, &tail[..count])
        });

        let best_distance = left
            .map(|(distance, _)| distance)
            .into_iter()
            .chain(right.map(|(distance, _)| distance))
            .min();

        if let Some((distance, candidates)) = left
            && Some(distance) == best_distance
        {
            hits.extend(candidates.iter().map(|&(_, entry)| {
                let record = index.entries[entry].record;
                (record, &self.records[record], distance)
            }));
        }
        if let Some((distance, candidates)) = right
            && Some(distance) == best_distance
        {
            hits.extend(
                candidates
                    .iter()
                    .map(|entry| (entry.record, &self.records[entry.record], distance)),
            );
        }
        hits
    }
}

/// A compact, payload-free index for ordinary nonempty overlap counts.
///
/// Each contig stores independently sorted start and end arrays. Building
/// takes O(n log n) time, retaining two coordinates per nonempty record
/// and one copy of each contig name. Each query takes O(log n) time.
#[derive(Debug)]
pub struct EndpointIndex {
    contigs: HashMap<String, Endpoints>,
}

#[derive(Debug, Default)]
struct Endpoints {
    starts: Vec<u64>,
    ends: Vec<u64>,
}

/// Collect endpoints without retaining record payloads or repeated names.
#[derive(Default)]
pub struct EndpointBuilder {
    contigs: HashMap<String, Endpoints>,
}

impl EndpointBuilder {
    pub fn insert(&mut self, contig: &str, interval: Interval) {
        if interval.is_empty() {
            return;
        }
        let endpoints = match self.contigs.get_mut(contig) {
            Some(bucket) => bucket,
            None => self.contigs.entry(contig.to_owned()).or_default(),
        };
        endpoints.starts.push(interval.start());
        endpoints.ends.push(interval.end());
    }

    pub fn finish(self) -> EndpointIndex {
        self.finish_with_threads(1)
    }

    /// Sort independent endpoint arrays concurrently.
    pub fn finish_with_threads(mut self, threads: usize) -> EndpointIndex {
        build_contigs(
            &mut self.contigs,
            threads,
            |bucket| bucket.starts.len(),
            |endpoints| {
                endpoints.starts.sort_unstable();
                endpoints.ends.sort_unstable();
            },
        );
        EndpointIndex {
            contigs: self.contigs,
        }
    }
}

impl EndpointIndex {
    /// Consume records incrementally and discard their payloads and strands.
    pub fn from_records(
        input: impl IntoIterator<Item = Result<Record, Error>>,
    ) -> Result<Self, Error> {
        let mut builder = EndpointBuilder::default();
        for row in input {
            let row = row?;
            builder.insert(&row.contig, row.interval);
        }
        Ok(builder.finish())
    }

    /// Count nonempty overlaps, including duplicate records.
    pub fn count(&self, contig: &str, query: Interval) -> usize {
        if query.is_empty() {
            return 0;
        }
        self.contigs.get(contig).map_or(0, |endpoints| {
            endpoints
                .starts
                .partition_point(|&start| start < query.end())
                - endpoints.ends.partition_point(|&end| end <= query.start())
        })
    }
}

fn build_max_ends(entries: &[Entry], max_ends: &mut [u64]) -> u64 {
    if entries.is_empty() {
        return 0;
    }
    let middle = entries.len() / 2;
    let (left, rest) = max_ends.split_at_mut(middle);
    let (midpoint, right) = rest.split_at_mut(1);
    let max_left = build_max_ends(&entries[..middle], left);
    let max_right = build_max_ends(&entries[middle + 1..], right);
    let max_end = entries[middle].interval.end().max(max_left).max(max_right);
    midpoint[0] = max_end;
    max_end
}

fn visit_subtree<B>(
    entries: &[Entry],
    max_ends: &[u64],
    query: Interval,
    visitor: &mut impl FnMut(&Entry) -> ControlFlow<B>,
) -> ControlFlow<B> {
    let middle = entries.len() / 2;
    if entries.is_empty() || max_ends[middle] <= query.start() {
        return ControlFlow::Continue(());
    }

    let entry = &entries[middle];
    visit_subtree(&entries[..middle], &max_ends[..middle], query, visitor)?;
    if entry.interval.start() < query.end() {
        if entry.interval.end() > query.start() {
            visitor(entry)?;
        }
        visit_subtree(
            &entries[middle + 1..],
            &max_ends[middle + 1..],
            query,
            visitor,
        )?;
    }
    ControlFlow::Continue(())
}

/// A streaming overlap join over lexicographically sorted contigs and starts.
///
/// A query may end before a previous query ends. Right-hand records read
/// while processing that earlier query remain accessible until the left
/// start passes their end. Querying the active map only scans records with
/// starts before the current end. Right-hand ties follow source order.
///
/// For `n` left records, `m` right records, `k` reported hits and peak active
/// set `w`, time is O((n + m) log(w + 2) + k) and memory is O(w).
pub struct SweepJoin<I> {
    input: Fuse<I>,
    next: Option<(usize, Projected)>,
    left_order: InputOrder,
    right_order: InputOrder,
    active: BTreeMap<(u64, usize), Projected>,
    expirations: BinaryHeap<Reverse<(u64, u64, usize)>>,
    contigs: Option<Arc<HashMap<String, usize>>>,
    max_active_bytes: usize,
    active_bytes: usize,
}

impl<I: Iterator<Item = Result<Record, Error>>> SweepJoin<I> {
    /// Prepare a join over the right-hand input. Reading starts on first use.
    pub fn new(input: I) -> Self {
        Self::from_projected(input)
    }
}

impl<R: IntoProjected, I: Iterator<Item = Result<R, Error>>> SweepJoin<I> {
    pub fn from_projected(input: I) -> Self {
        Self {
            input: input.fuse(),
            next: None,
            left_order: InputOrder::default(),
            right_order: InputOrder::default(),
            active: BTreeMap::new(),
            expirations: BinaryHeap::new(),
            contigs: None,
            max_active_bytes: usize::MAX,
            active_bytes: 0,
        }
    }

    /// Use the given unique contig ranks in place of lexicographic contig ordering.
    pub fn with_contig_order(mut self, order: Arc<HashMap<String, usize>>) -> Self {
        self.contigs = Some(order);
        self
    }

    /// Limit the estimated managed storage of live right-hand records.
    ///
    /// The lookahead record and reader buffers are additional. A dense active
    /// set that exceeds the limit returns an error.
    pub fn with_active_limit(mut self, bytes: usize) -> Self {
        self.max_active_bytes = bytes;
        self
    }

    /// Process one left-hand record and visit overlapping right-hand records.
    ///
    /// Stop using the join after an input or callback error.
    pub fn visit(
        &mut self,
        query: &Record,
        mut visitor: impl FnMut(&Record) -> Result<(), Error>,
    ) -> Result<(), Error> {
        self.visit_projected(query, |r, _| visitor(r))
    }
    /// Visit a cached projection without decoding the right-hand payload again.
    pub fn visit_projected(
        &mut self,
        query: &Record,
        mut visitor: impl FnMut(&Record, Option<&Blocks>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let contig_changed = self.left_order.contig != query.contig;
        self.left_order
            .observe(query, "left", self.contigs.as_deref())?;
        if contig_changed {
            self.active.clear();
            self.expirations.clear();
            self.active_bytes = 0;
        }

        let query_start = query.interval.start();
        let query_end = query.interval.end();
        while let Some(&Reverse((end, start, position))) = self.expirations.peek() {
            if end > query_start {
                break;
            }
            self.expirations.pop();
            if let Some(record) = self.active.remove(&(start, position)) {
                self.active_bytes -= active_record_bytes(&record);
            }
        }
        if query.interval.is_empty() {
            return Ok(());
        }
        loop {
            if self.next.is_none() {
                self.next = self.read_next()?;
            }
            let Some((position, (record, _))) = self.next.as_ref() else {
                break;
            };
            let order = if let Some(ranks) = &self.contigs {
                ranks[&record.contig].cmp(&ranks[&query.contig])
            } else {
                record.contig.cmp(&query.contig)
            };
            let interval = record.interval;
            let start = interval.start();
            let end = interval.end();
            if order == Ordering::Greater || (order == Ordering::Equal && start >= query_end) {
                break;
            }
            let position = *position;
            let (_, record) = self.next.take().expect("the lookahead record is present");
            if order == Ordering::Equal && end > query_start && !interval.is_empty() {
                self.active_bytes = self
                    .active_bytes
                    .checked_add(active_record_bytes(&record))
                    .filter(|&bytes| bytes <= self.max_active_bytes)
                    .ok_or_else(|| {
                        Error::Invalid("sorted sweep active set exceeds memory limit".into())
                    })?;
                self.active.insert((start, position), record);
                self.expirations.push(Reverse((end, start, position)));
            }
        }
        for (_, record) in self.active.range(..(query_end, 0)) {
            visitor(&record.0, record.1.as_ref())?;
        }
        Ok(())
    }

    /// Consume and validate the remainder of the right-hand input.
    pub fn finish(mut self) -> Result<(), Error> {
        while self.read_next()?.is_some() {}
        Ok(())
    }

    fn read_next(&mut self) -> Result<Option<(usize, Projected)>, Error> {
        self.input
            .next()
            .transpose()?
            .map(|record| {
                let record = record.into_projected();
                let position =
                    self.right_order
                        .observe(&record.0, "right", self.contigs.as_deref())?;
                Ok((position, record))
            })
            .transpose()
    }
}

fn active_record_bytes((record, blocks): &Projected) -> usize {
    std::mem::size_of::<Projected>()
        .saturating_add(blocks.as_ref().map_or(0, Blocks::heap_bytes))
        .saturating_add(96)
        .saturating_add(record.payload.capacity())
        .saturating_add(record.contig.capacity())
}

#[derive(Default)]
struct InputOrder {
    contig: String,
    start: u64,
    count: usize,
}

impl InputOrder {
    fn observe(
        &mut self,
        record: &Record,
        side: &str,
        ranks: Option<&HashMap<String, usize>>,
    ) -> Result<usize, Error> {
        let position = self.count;
        self.count = self
            .count
            .checked_add(1)
            .ok_or_else(|| Error::Invalid(format!("{side} input has too many records")))?;
        let start = record.interval.start();
        let order = if let Some(ranks) = ranks {
            let rank = ranks.get(&record.contig).ok_or_else(|| {
                Error::Invalid(format!(
                    "{side} input has unknown contig {:?}",
                    record.contig
                ))
            })?;
            ranks
                .get(&self.contig)
                .map_or(Ordering::Greater, |previous| rank.cmp(previous))
        } else {
            record.contig.cmp(&self.contig)
        };
        if position > 0
            && (order == Ordering::Less || (order == Ordering::Equal && start < self.start))
        {
            return Err(Error::Invalid(format!(
                "{side} input record {} is out of order at {}:{start}",
                self.count, record.contig
            )));
        }
        if self.contig != record.contig {
            self.contig.clone_from(&record.contig);
        }
        self.start = start;
        Ok(position)
    }
}

/// Merge a single contig's nonempty intervals into ascending, disjoint runs.
///
/// Intervals whose gap is at most `distance` are joined. A distance of zero
/// therefore merges adjacent intervals as well as overlapping intervals.
pub fn merge(intervals: impl IntoIterator<Item = Interval>, distance: u64) -> Vec<Interval> {
    let mut runs: Vec<_> = intervals
        .into_iter()
        .filter(|interval| !interval.is_empty())
        .collect();
    runs.sort_unstable_by_key(|interval| (interval.start(), interval.end()));

    let mut written = 0;
    for read in 0..runs.len() {
        let next = runs[read];
        if written > 0 {
            let previous = &mut runs[written - 1];
            if previous.can_merge(next, distance) {
                *previous = span(previous.start(), previous.end().max(next.end()));
                continue;
            }
        }
        runs[written] = next;
        written += 1;
    }
    runs.truncate(written);
    runs
}

/// Remove a set of mask intervals from a query on the same contig.
///
/// The returned fragments are nonempty and in ascending coordinate order.
/// Overlapping masks remove each base once.
pub fn subtract(query: Interval, masks: impl IntoIterator<Item = Interval>) -> Vec<Interval> {
    let mut fragments = Vec::new();
    if !query.is_empty() {
        subtract_blocks(&[query], masks, |part| {
            fragments.push(part);
            Ok(())
        })
        .expect("one valid query and an infallible visitor");
    }
    fragments
}

/// Subtract the union of masks from sorted, disjoint query blocks.
/// Adjacent query blocks retain their boundaries. The mask cursor is shared
/// across blocks, even when a single mask spans several gaps.
pub fn subtract_blocks(
    domains: &[Interval],
    masks: impl IntoIterator<Item = Interval>,
    mut emit: impl FnMut(Interval) -> Result<(), Error>,
) -> Result<(), Error> {
    if domains.windows(2).any(|w| w[0].end() > w[1].start()) {
        return Err(Error::Invalid(
            "subtraction requires sorted, disjoint blocks".into(),
        ));
    }
    let masks = merge(masks, 0);
    let mut remaining = masks.as_slice();
    for &domain in domains {
        let mut cursor = domain.start();
        while let Some((&mask, tail)) = remaining.split_first() {
            if mask.start() >= domain.end() {
                break;
            }
            if mask.start() > cursor {
                emit(span(cursor, mask.start()))?;
            }
            cursor = cursor.max(mask.end());
            if cursor >= domain.end() {
                break;
            }
            remaining = tail;
        }
        if cursor < domain.end() {
            emit(span(cursor, domain.end()))?;
        }
    }
    Ok(())
}

/// A nonempty, constant-depth coverage segment.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct CoverageSegment {
    /// Coordinates on the common input contig.
    pub interval: Interval,
    /// Number of input intervals covering each base of the segment.
    pub depth: usize,
}

/// Generate ascending runs of nonzero coverage for a single contig.
///
/// Time is O(n log n) and auxiliary storage is O(n), independent of the
/// coordinate span. Adjacent segments at the same depth are coalesced.
pub fn coverage(intervals: impl IntoIterator<Item = Interval>) -> Vec<CoverageSegment> {
    let mut events = Vec::new();
    for interval in intervals {
        if !interval.is_empty() {
            events.push((interval.start(), true));
            events.push((interval.end(), false));
        }
    }
    // At equal coordinates process ends before starts. Every end has an
    // earlier start, so depth cannot underflow.
    events.sort_unstable();

    let mut segments: Vec<CoverageSegment> = Vec::new();
    let mut depth = 0;
    let mut cursor = 0;
    for (coordinate, start) in events {
        if coordinate > cursor && depth > 0 {
            if let Some(last) = segments.last_mut()
                && last.depth == depth
                && last.interval.end() == cursor
            {
                last.interval = span(last.interval.start(), coordinate);
            } else {
                segments.push(CoverageSegment {
                    interval: span(cursor, coordinate),
                    depth,
                });
            }
        }
        if start {
            depth += 1;
        } else {
            depth -= 1;
        }
        cursor = coordinate;
    }
    segments
}

fn span(start: u64, end: u64) -> Interval {
    Interval::new(start, end).expect("derived interval boundaries are ordered")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Strand;

    fn record(contig: &str, start: u64, end: u64) -> Record {
        Record {
            contig: contig.to_string(),
            interval: span(start, end),
            strand: Strand::Unknown,
            payload: String::new(),
        }
    }

    #[test]
    fn visit_only_keeps_ends_unallocated() {
        let rows = [record("a", 1, 5), record("b", 1, 3)];
        let index = IntervalIndex::new(&rows);
        index.visit("a", span(0, 4), |pos, _| assert_eq!(pos, 0));
        assert!(index.contigs["a"].ends.get().is_none());
        assert_eq!(index.count("a", span(0, 4)), 1);
        assert!(index.contigs["a"].ends.get().is_some());
        assert!(index.contigs["b"].ends.get().is_none());
    }

    #[test]
    fn indexed_and_endpoint_results_match_brute_force_on_nested_and_generated_intervals() {
        let mut records = vec![
            record("chr2", 0, u64::MAX),
            record("chr1", 0, u64::MAX),
            record("chr1", 11, 99),
            record("chr1", 11, 99),
            record("chr1", 17, 17),
            record("chr1", u64::MAX - 1, u64::MAX),
        ];
        let mut state = 37_u64;
        for position in 0..256 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let start = (state >> 32) % 257;
            let end = start + (state >> 48) % 100;
            let contig = if position % 3 == 0 { "chr2" } else { "chr1" };
            records.push(record(contig, start, end));
        }

        let index = IntervalIndex::new(&records);
        let endpoints = EndpointIndex::from_records(records.iter().cloned().map(Ok)).unwrap();
        let mut queries: Vec<Interval> = (0..350)
            .flat_map(|start| {
                [
                    span(start, start),
                    span(start, start + 1),
                    span(start, start + 19),
                ]
            })
            .collect();
        queries.push(span(u64::MAX - 2, u64::MAX));
        for contig in ["chr1", "chr2", "absent"] {
            for &query in &queries {
                let mut expected: Vec<_> = records
                    .iter()
                    .enumerate()
                    .filter(|(_, record)| {
                        let start = record.interval.start().max(query.start());
                        let end = record.interval.end().min(query.end());
                        record.contig == contig && start < end
                    })
                    .map(|(position, record)| {
                        (record.interval.start(), record.interval.end(), position)
                    })
                    .collect();
                expected.sort_unstable();

                let mut actual = Vec::new();
                index.visit(contig, query, |position, record| {
                    actual.push((record.interval.start(), record.interval.end(), position));
                });
                assert_eq!(actual, expected);
                assert_eq!(index.count(contig, query), expected.len());
                assert_eq!(endpoints.count(contig, query), expected.len());
            }
        }
    }

    #[test]
    fn closest_checks_both_endpoints_and_keeps_all_ties() {
        let records = [
            record("chr1", 9, 14),
            record("chr1", 1, 5),
            record("chr1", 0, 16),
            record("chr1", 18, 20),
            record("chr1", 18, 21),
            record("chr1", 17, 17),
        ];
        let index = IntervalIndex::new(&records);
        let positions_and_distances = |query| {
            index
                .closest("chr1", query)
                .into_iter()
                .map(|(position, _, distance)| (position, distance))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            positions_and_distances(span(16, 18)),
            [(2, 1), (3, 1), (4, 1)]
        );
        assert_eq!(positions_and_distances(span(14, 15)), [(2, 0)]);
        assert!(positions_and_distances(span(17, 17)).is_empty());
    }

    #[test]
    fn sweep_matches_index_when_query_ends_move_backward() {
        let query_records = [
            record("chr1", 0, 400),
            record("chr1", 4, 5),
            record("chr1", 5, 7),
            record("chr1", 7, 7),
            record("chr1", 7, 9),
            record("chr1", 30, 350),
            record("chr3", 0, 50),
        ];
        let mut right = [
            record("chr1", 1, 7),
            record("chr1", 1, 9),
            record("chr1", 7, 7),
            record("chr1", 7, 8),
            record("chr1", 12, 17),
            record("chr1", 300, 700),
            record("chr2", 300, 700),
            record("chr3", 2, 6),
        ];
        for (position, record) in right.iter_mut().enumerate() {
            record.payload = position.to_string();
        }
        let index = IntervalIndex::new(&right);
        let mut sweep = SweepJoin::new(right.iter().cloned().map(Ok));
        for query in query_records {
            let mut expected = Vec::new();
            index.visit(&query.contig, query.interval, |_, record| {
                expected.push(record.payload.clone());
            });
            let mut actual = Vec::new();
            sweep
                .visit(&query, |record| {
                    actual.push(record.payload.clone());
                    Ok(())
                })
                .unwrap();
            assert_eq!(actual, expected);
        }
        sweep.finish().unwrap();
    }

    #[test]
    fn sweep_validates_unused_right_tail_and_left_order() {
        let input = [record("chr1", 4, 8), record("chr1", 2, 3)];
        let mut sweep = SweepJoin::new(input.into_iter().map(Ok));
        sweep.visit(&record("chr1", 0, 1), |_| Ok(())).unwrap();
        assert!(
            matches!(sweep.finish(), Err(Error::Invalid(message)) if message.contains("right input record 2"))
        );

        let mut sweep = SweepJoin::new(std::iter::empty());
        sweep.visit(&record("chr2", 0, 1), |_| Ok(())).unwrap();
        let result = sweep.visit(&record("chr1", 4, 5), |_| Ok(()));
        assert!(
            matches!(result, Err(Error::Invalid(message)) if message.contains("left input record 2"))
        );
    }

    #[test]
    fn merge_and_subtract_match_base_sets_for_small_coordinates() {
        for seed in 0..64 {
            let source = [
                span(seed % 9, 10 + seed % 4),
                span(seed % 7, 7 + seed % 3),
                span(11, 19),
                span(13, 13),
            ];
            let merged = merge(source, 0);
            let fragments = subtract(span(0, 23), source);
            assert_eq!(merge(merged.iter().copied(), 0), merged);
            for position in 0..23 {
                let contains =
                    |interval: Interval| interval.start() <= position && position < interval.end();
                let present = source.iter().copied().any(contains);
                assert_eq!(
                    merged
                        .iter()
                        .copied()
                        .filter(|&item| contains(item))
                        .count(),
                    usize::from(present)
                );
                assert_eq!(
                    fragments
                        .iter()
                        .copied()
                        .filter(|&item| contains(item))
                        .count(),
                    usize::from(!present)
                );
            }
        }
        assert_eq!(
            merge([span(0, 1), span(u64::MAX - 1, u64::MAX)], u64::MAX),
            [span(0, u64::MAX)]
        );
    }

    #[test]
    fn sparse_coverage_counts_duplicates_and_coalesces_equal_depth() {
        let near_max = u64::MAX - 5;
        assert_eq!(
            coverage([
                span(0, 4),
                span(4, 8),
                span(1, 3),
                span(1, 3),
                span(8, 8),
                span(near_max, u64::MAX)
            ]),
            [
                CoverageSegment {
                    interval: span(0, 1),
                    depth: 1
                },
                CoverageSegment {
                    interval: span(1, 3),
                    depth: 3
                },
                CoverageSegment {
                    interval: span(3, 8),
                    depth: 1
                },
                CoverageSegment {
                    interval: span(near_max, u64::MAX),
                    depth: 1
                },
            ],
        );
    }
}
