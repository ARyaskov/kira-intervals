use super::*;
use crate::memory::{Class, Pool, Reservation};
use std::collections::VecDeque;

/// Sorted count-only sweep. All expired intervals started before every future
/// nonempty query end. Only starts ahead of the current start need a rank.
pub struct CountSweep<I> {
    stream: SweepJoin<I>,
    ends: BinaryHeap<Reverse<u64>>,
    future: VecDeque<u64>,
    memory: Reservation,
}

impl<R: IntoProjected, I: Iterator<Item = Result<R, Error>>> CountSweep<I> {
    /// Start from an unused sorted stream with its order and active limits.
    pub fn new(stream: SweepJoin<I>, pool: &Pool) -> Result<Self, Error> {
        if stream.left_order.count != 0 {
            return Err(Error::Invalid(
                "count sweep requires an unused input".into(),
            ));
        }
        Ok(Self {
            stream,
            ends: BinaryHeap::new(),
            future: VecDeque::new(),
            memory: pool.empty(Class::Active),
        })
    }

    pub fn count(&mut self, query: &Record) -> Result<usize, Error> {
        let s = &mut self.stream;
        if s.left_order.contig != query.contig {
            self.ends.clear();
            self.future.clear();
        }
        s.left_order.observe(query, "left", s.contigs.as_deref())?;
        let (lo, hi) = (query.interval.start(), query.interval.end());
        if lo == hi {
            return Ok(0);
        }
        while self.ends.peek().is_some_and(|e| e.0 <= lo) {
            self.ends.pop();
        }
        while self.future.front().is_some_and(|start| *start <= lo) {
            self.future.pop_front();
        }
        loop {
            if s.next.is_none() {
                s.next = s.read_next()?;
            }
            let Some((_, (row, _))) = &s.next else { break };
            let order = match &s.contigs {
                Some(ranks) => ranks[&row.contig].cmp(&ranks[&query.contig]),
                None => row.contig.cmp(&query.contig),
            };
            let span = row.interval;
            if order == Ordering::Greater || (order.is_eq() && span.start() >= hi) {
                break;
            }
            s.next = None;
            if order.is_lt() || span.end() <= lo || span.is_empty() {
                continue;
            }
            let capacity = |len: usize, cap: usize| if len == cap { (cap * 2).max(4) } else { cap };
            let ends = capacity(self.ends.len(), self.ends.capacity());
            let starts = if span.start() > lo {
                capacity(self.future.len(), self.future.capacity())
            } else {
                self.future.capacity()
            };
            let bytes = (starts + ends).saturating_mul(size_of::<u64>());
            if bytes > s.max_active_bytes {
                return Err(Error::Invalid(
                    "sorted sweep active set exceeds memory limit".into(),
                ));
            }
            self.memory.resize(bytes)?;
            self.ends.push(Reverse(span.end()));
            if span.start() > lo {
                self.future.push_back(span.start());
            }
        }
        Ok(self.ends.len() - (self.future.len() - self.future.partition_point(|x| *x < hi)))
    }

    /// Validate the unused suffix of the database.
    pub fn finish(self) -> Result<(), Error> {
        self.stream.finish()
    }
}
