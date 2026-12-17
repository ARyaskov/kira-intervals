# Typed Rust execution

Use `kira_intervals::execution::ExecutionContext` to run intersection and
coverage on borrowed features. Supply a `ReferenceDictionary` with the same
aliases used when reading data. Set the dictionary's managed memory limit
before constructing the context. The context uses that pool for its indexes
and reductions. Caller-owned inputs and callback outputs are outside the pool.

Use `Feature::new` for an interval span and `with_blocks` for checked, ordered
blocks on that span. Coordinates are zero-based and half-open. The
`OverlapFilter` specifies strands, block geometry and fraction thresholds.
`Fraction::parse` is also used by the CLI for interval thresholds.

`IntersectionRequest` selects hits, counts or existence. The endpoint
algorithm supports unfiltered counts and existence. The interval index
supports all three outputs. Hits give the right-hand source ordinal and the
overlap length in bases. Left and right ordinals are zero-based. Results use
target order with hits in coordinate order for each target.

`CoverageOptions` selects counts, covered breadth, mean depth as exact area
and length, histogram bins, or per-position depth. Coverage fractions apply
to features before accumulation. In split mode, select a span or block
denominator explicitly. Per-base offsets relative to the outer span remain
one-based. Aggregate histogram bins follow the ordered target rows.

The library takes already decoded and grouped features. The CLI remains
responsible for opening streams, external sorting, mate grouping, persistent
snapshots and formatting. Errors from the callback terminate processing.
Callers publishing a complete dataset should only commit the output after
execution succeeds. The current borrowed execution plans build their index
using the configured threads and visit targets serially.
