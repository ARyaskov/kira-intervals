//! Pure execution decisions shared by library requests and the CLI.
//! Planning precedes acquisition of indexes, workers and input streams.
mod fraction;
mod runtime;

pub use fraction::Fraction;
pub use runtime::{
    Algorithm, CoverageEvent, CoverageOptions, ExecutionContext, Feature, IntersectionEvent,
    IntersectionOutput, IntersectionRequest, OverlapFilter, StrandFilter,
};

use crate::{
    Error, Interval,
    blocks::{BlockedInterval, Blocks},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Plan {
    Indexed,
    Endpoint,
    Sweep,
    Persistent,
    External,
}

#[derive(Debug, Clone, Copy)]
pub struct JoinRequest {
    pub sorted: bool,
    pub persistent: bool,
    pub summary_only: bool,
    pub filtered: bool,
}
impl JoinRequest {
    pub fn plan(self, algorithm: &str) -> Result<Plan, Error> {
        let endpoint = self.summary_only && !self.filtered;
        let Self {
            sorted, persistent, ..
        } = self;
        match algorithm {
            "auto" | "indexed" if persistent && !sorted => Ok(Plan::Persistent),
            "auto" | "sweep" if sorted && !persistent => Ok(Plan::Sweep),
            "auto" | "endpoint" if endpoint && !sorted && !persistent => Ok(Plan::Endpoint),
            "auto" | "indexed" if !sorted && !persistent => Ok(Plan::Indexed),
            "external" if !persistent && !sorted => Ok(Plan::External),
            _ => Err(Error::Invalid(format!(
                "algorithm {algorithm:?} is incompatible with these options"
            ))),
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Metric {
    Count,
    Mean,
    Breadth,
    Histogram,
    Positions,
}

#[derive(Clone, Copy, Debug)]
pub struct CoverageRequest {
    pub metric: Metric,
    pub split: bool,
    pub block_denominator: bool,
    pub fragment: bool,
    pub stranded: bool,
    pub sorted: bool,
}
impl CoverageRequest {
    pub fn plan(self) -> Result<Plan, Error> {
        if self.block_denominator && !self.split {
            return Err(Error::Invalid(
                "--denominator expects span, or blocks with -split".into(),
            ));
        }
        if self.sorted && self.fragment {
            return Err(Error::Invalid(
                "fragment grouping requires the indexed coverage path; omit -sorted".into(),
            ));
        }
        JoinRequest {
            sorted: self.sorted,
            persistent: false,
            summary_only: self.metric == Metric::Count,
            filtered: self.split || self.fragment || self.stranded,
        }
        .plan("auto")
    }
    /// The genomic offsets for positional output are relative to the original span.
    pub fn domain<'a>(self, span: &'a Interval, parts: Option<&'a Blocks>) -> BlockedInterval<'a> {
        BlockedInterval::new(span, parts.filter(|_| self.block_denominator))
    }
}

/// Result of reducing the overlaps for a single target.
#[derive(Clone, Copy, Debug)]
pub enum CoverageResult {
    Count(usize),
    Mean {
        area: u128,
        length: u64,
    },
    Breadth {
        count: usize,
        covered: u64,
        length: u64,
    },
    Bin {
        depth: usize,
        bases: u128,
        length: u128,
    },
    Position {
        offset: u64,
        depth: usize,
    },
}
