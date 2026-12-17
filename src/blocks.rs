//! Geometry for ordered, nonoverlapping reference blocks.
use crate::{Interval, Record};

/// Blocks computed once while decoding a feature.
#[derive(Debug)]
pub struct Blocks {
    parts: Vec<Interval>,
    length: u64,
}

impl Blocks {
    pub(crate) fn decoded(parts: Vec<Interval>) -> Self {
        Self {
            length: parts.iter().map(|b| b.len()).sum(),
            parts,
        }
    }
    pub(crate) fn stored(parts: Vec<Interval>, length: u64) -> Self {
        Self { parts, length }
    }

    pub fn into_parts(self) -> Vec<Interval> {
        self.parts
    }
    pub fn parts(&self) -> &[Interval] {
        &self.parts
    }
    pub fn length(&self) -> u64 {
        self.length
    }
    pub fn heap_bytes(&self) -> usize {
        self.parts.capacity() * size_of::<Interval>()
    }
}

/// None represents an unblocked interval. An explicit empty list covers no bases.
pub type Projected = (Record, Option<Blocks>);

pub trait IntoProjected {
    fn into_projected(self) -> Projected;
}
impl IntoProjected for Record {
    fn into_projected(self) -> Projected {
        (self, None)
    }
}
impl IntoProjected for Projected {
    fn into_projected(self) -> Projected {
        self
    }
}

#[derive(Clone, Copy)]
pub struct BlockedInterval<'a> {
    pub parts: &'a [Interval],
    pub length: u64,
}
impl<'a> BlockedInterval<'a> {
    pub fn new(span: &'a Interval, blocks: Option<&'a Blocks>) -> Self {
        match blocks {
            Some(blocks) => Self {
                parts: blocks.parts(),
                length: blocks.length(),
            },
            None => Self {
                parts: std::slice::from_ref(span),
                length: span.len(),
            },
        }
    }
    pub fn from_parts(parts: &'a [Interval]) -> Self {
        Self {
            parts,
            length: parts.iter().map(|b| b.len()).sum(),
        }
    }
    pub fn overlap(self, other: Self) -> OverlapMetrics {
        OverlapMetrics {
            shared_bases: block_intersections(self.parts, other.parts)
                .map(Interval::len)
                .sum(),
            left_bases: self.length,
            right_bases: other.length,
        }
    }
}

#[derive(Debug, PartialEq, Eq)]
pub struct OverlapMetrics {
    pub shared_bases: u64,
    pub left_bases: u64,
    pub right_bases: u64,
}

pub fn block_intersections<'a>(
    left: &'a [Interval],
    right: &'a [Interval],
) -> impl Iterator<Item = Interval> + 'a {
    // Skip long disjoint prefixes without searching tiny block lists.
    let skip = |blocks: &[Interval], other: &[Interval]| {
        if blocks.len() > 16
            && let Some(first) = other.first()
        {
            blocks.partition_point(|part| part.end() <= first.start())
        } else {
            0
        }
    };
    let (left, right) = (&left[skip(left, right)..], &right[skip(right, left)..]);
    intersect_ordered_blocks(left.iter().copied(), right.iter().copied())
}

/// Intersect ordered, nonoverlapping block streams.
pub fn intersect_ordered_blocks(
    left: impl Iterator<Item = Interval>,
    right: impl Iterator<Item = Interval>,
) -> impl Iterator<Item = Interval> {
    let mut left = left.peekable();
    let mut right = right.peekable();
    std::iter::from_fn(move || {
        while let (Some(a), Some(b)) = (left.peek().copied(), right.peek().copied()) {
            if a.end() <= b.end() {
                left.next();
            } else {
                right.next();
            }
            if let Some(span) = a.intersection(b) {
                return Some(span);
            }
        }
        None
    })
}

/// Extend the union length with an interval in nondecreasing start order.
pub fn extend_breadth(span: Interval, end: &mut u64) -> u64 {
    let added = span.end().saturating_sub(span.start().max(*end));
    *end = (*end).max(span.end());
    added
}
