use super::*;
use crate::memory::{Class, Pool, Reservation};
use std::{
    collections::{BTreeMap, VecDeque},
    fs::File,
    io::{Read, Seek, Write},
};

// Store absolute prefix counts for starts, so query ends can move in either
// direction while starts are discarded as the left edge advances.
#[derive(Default)]
struct Edges {
    ends: BTreeMap<u64, usize>,
    starts: VecDeque<(u64, usize)>,
    started: usize,
    active: usize,
    expired: usize,
}

impl Edges {
    fn expire(&mut self, lo: u64) {
        while self
            .ends
            .first_key_value()
            .is_some_and(|(&end, _)| end <= lo)
        {
            self.active -= self.ends.pop_first().expect("first endpoint exists").1;
        }
        while self.starts.front().is_some_and(|&(start, _)| start <= lo) {
            self.expired = self.starts.pop_front().expect("first start exists").1;
        }
    }

    fn charge(&self, span: Interval, lo: u64) -> usize {
        let distinct_ends = self.ends.len() + usize::from(!self.ends.contains_key(&span.end()));
        let distinct_start = span.start() > lo
            && self
                .starts
                .back()
                .is_none_or(|&(start, _)| start != span.start());
        let mut capacity = self.starts.capacity();
        if distinct_start && self.starts.len() == capacity {
            capacity = capacity.saturating_mul(2).max(4);
        }
        distinct_ends
            .saturating_mul(64)
            .saturating_add(capacity.saturating_mul(size_of::<(u64, usize)>()))
    }

    fn push(&mut self, span: Interval, lo: u64, count: usize) {
        *self.ends.entry(span.end()).or_default() += count;
        self.active += count;
        if span.start() > lo {
            self.started += count;
            if let Some(previous) = self.starts.back_mut()
                && previous.0 == span.start()
            {
                previous.1 = self.started;
            } else {
                self.starts.push_back((span.start(), self.started));
            }
        }
    }

    fn count(&self, hi: u64) -> usize {
        let before = self.starts.partition_point(|&(start, _)| start < hi);
        let eligible = before
            .checked_sub(1)
            .map_or(self.expired, |i| self.starts[i].1);
        self.active - (self.started - eligible)
    }

    fn spill(self) -> Result<DiskEdges, Error> {
        let mut disk = DiskEdges(tempfile::tempfile()?);
        for (end, count) in self.ends {
            disk.write(true, end, count)?;
        }
        let mut previous = self.expired;
        for (start, prefix) in self.starts {
            disk.write(false, start, prefix - previous)?;
            previous = prefix;
        }
        Ok(disk)
    }
}

// A sequential disk fallback runs only after the in-memory endpoint budget
// is exhausted. Each query scans the endpoint log with fixed scratch space.
struct DiskEdges(File);

impl DiskEdges {
    fn write(&mut self, end: bool, coordinate: u64, count: usize) -> Result<(), Error> {
        let mut row = [0; 17];
        row[0] = u8::from(end);
        row[1..9].copy_from_slice(&coordinate.to_le_bytes());
        row[9..].copy_from_slice(&(count as u64).to_le_bytes());
        self.0.write_all(&row)?;
        Ok(())
    }

    fn push(&mut self, span: Interval, lo: u64, count: usize) -> Result<(), Error> {
        self.write(true, span.end(), count)?;
        if span.start() > lo {
            self.write(false, span.start(), count)?;
        }
        Ok(())
    }

    fn count(&mut self, lo: u64, hi: u64) -> Result<usize, Error> {
        let bytes = self.0.stream_position()?;
        self.0.rewind()?;
        let mut ends = 0;
        let mut starts = 0;
        let mut remaining = bytes / 17;
        let mut buffer = [0; 17 * 64];
        while remaining != 0 {
            let take = remaining.min(64) as usize;
            self.0.read_exact(&mut buffer[..take * 17])?;
            for row in buffer[..take * 17].as_chunks::<17>().0 {
                let coordinate = u64::from_le_bytes(row[1..9].try_into().expect("endpoint"));
                let count = u64::from_le_bytes(row[9..].try_into().expect("count")) as usize;
                if row[0] == 1 && coordinate > lo {
                    ends += count;
                } else if row[0] == 0 && coordinate >= hi {
                    starts += count;
                }
            }
            remaining -= take as u64;
        }
        Ok(ends - starts)
    }
}

/// Sorted count-only sweep. All expired intervals started before every future
/// nonempty query end. Only starts ahead of the current start need a rank.
pub struct CountSweep<I> {
    stream: SweepJoin<I>,
    edges: Edges,
    disk: Option<DiskEdges>,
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
            edges: Edges::default(),
            disk: None,
            memory: pool.empty(Class::Active),
        })
    }

    pub fn count(&mut self, query: &Record) -> Result<usize, Error> {
        let s = &mut self.stream;
        if s.left_order.contig != query.contig {
            self.edges = Edges::default();
            self.disk = None;
            self.memory.resize(0)?;
        }
        s.left_order.observe(query, "left", s.contigs.as_deref())?;
        let (lo, hi) = (query.interval.start(), query.interval.end());
        if lo == hi {
            return Ok(0);
        }
        self.edges.expire(lo);
        // Fold equal adjacent rows before touching the tree or disk. Reading
        // through SweepJoin still validates every source row and its order.
        let mut pending: Option<(Interval, usize)> = None;
        let limit = s.max_active_bytes;
        let mut store = |span: Interval, count: usize| -> Result<(), Error> {
            if let Some(disk) = &mut self.disk {
                return disk.push(span, lo, count);
            }
            let charge = self.edges.charge(span, lo);
            if charge > limit || self.memory.resize(charge).is_err() {
                let mut disk = std::mem::take(&mut self.edges).spill()?;
                self.memory.resize(0)?;
                disk.push(span, lo, count)?;
                self.disk = Some(disk);
            } else {
                self.edges.push(span, lo, count);
            }
            Ok(())
        };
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
            if let Some((last, count)) = pending.as_mut() {
                if *last == span {
                    *count += 1;
                    continue;
                }
                store(*last, *count)?;
            }
            pending = Some((span, 1));
        }
        if let Some((span, count)) = pending {
            store(span, count)?;
        }
        if let Some(disk) = &mut self.disk {
            disk.count(lo, hi)
        } else {
            Ok(self.edges.count(hi))
        }
    }

    /// Validate the unused suffix of the database.
    pub fn finish(self) -> Result<(), Error> {
        self.stream.finish()
    }
}
