//! Genomic interval processing using zero-based, half-open coordinates.
//!
//! ```
//! use kira_intervals::Interval;
//!
//! let outer = Interval::new(10, 20)?;
//! assert!(outer.overlaps(Interval::new(15, 18)?));
//! assert!(!outer.overlaps(Interval::new(20, 22)?));
//! # Ok::<(), kira_intervals::Error>(())
//! ```

pub mod algorithms;
#[cfg(feature = "alignment")]
pub mod alignment;
pub mod blocks;
pub mod execution;
pub mod formats;
mod hardware;
pub mod memory;
pub mod persistent;
pub mod reference;

pub use hardware::{Backend, Hardware};
use std::{fmt, io};

/// An error encountered while validating hardware, processing data, or performing I/O.
#[derive(Debug)]
#[non_exhaustive]
pub enum Error {
    UnsupportedHardware,
    Invalid(String),
    Io(io::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedHardware => f.write_str(
                "kira-intervals requires x86_64 with AVX2 and OS support, or aarch64 with Advanced SIMD",
            ),
            Self::Invalid(message) => f.write_str(message),
            Self::Io(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            _ => None,
        }
    }
}

impl From<io::Error> for Error {
    fn from(error: io::Error) -> Self {
        Self::Io(error)
    }
}

/// A checked zero-based, half-open range. Empty ranges never overlap.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Interval {
    start: u64,
    end: u64,
}

impl Interval {
    pub fn new(start: u64, end: u64) -> Result<Self, Error> {
        if end < start {
            return Err(Error::Invalid(format!(
                "interval end {end} is before start {start}"
            )));
        }
        Ok(Self { start, end })
    }

    /// Convert a one-based inclusive range (such as GFF or GTF).
    pub fn from_inclusive(start: u64, end: u64) -> Result<Self, Error> {
        if start == 0 || end < start {
            return Err(Error::Invalid(format!(
                "invalid one-based interval {start}-{end}"
            )));
        }
        Self::new(start - 1, end)
    }

    pub const fn start(self) -> u64 {
        self.start
    }
    pub const fn end(self) -> u64 {
        self.end
    }
    pub const fn len(self) -> u64 {
        self.end - self.start
    }
    pub const fn is_empty(self) -> bool {
        self.start == self.end
    }

    pub const fn overlaps(self, other: Self) -> bool {
        !self.is_empty() && !other.is_empty() && self.start < other.end && other.start < self.end
    }

    /// Whether two nonempty spans overlap or are separated by at most this gap.
    /// Empty spans never join distinct features, even at a positive distance.
    pub fn can_merge(self, other: Self, distance: u64) -> bool {
        !self.is_empty()
            && !other.is_empty()
            && self
                .start
                .max(other.start)
                .saturating_sub(self.end.min(other.end))
                <= distance
    }

    pub fn intersection(self, other: Self) -> Option<Self> {
        self.overlaps(other).then(|| Self {
            start: self.start.max(other.start),
            end: self.end.min(other.end),
        })
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum Strand {
    Plus,
    Minus,
    #[default]
    Unknown,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Record {
    pub contig: String,
    pub interval: Interval,
    pub strand: Strand,
    pub payload: String,
}
