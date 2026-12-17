# Rust library API

Library entry points never exit the process or print to stdout.
Call `Hardware::detect()` to validate deployment hardware. The text reader
performs that check itself. Data structures that only use scalar Rust
algorithms take ordinary intervals and records.

```rust
use kira_intervals::{Interval, Record, Strand, algorithms::IntervalIndex};

let rows = [Record {
    contig: "chr1".into(),
    interval: Interval::new(12, 20)?,
    strand: Strand::Plus,
    payload: "chr1\t12\t20".into(),
}];
let index = IntervalIndex::new(&rows);
let mut covered = 0;
index.visit("chr1", Interval::new(18, 23)?, |_, hit| {
    covered += hit.interval.intersection(Interval::new(18, 23).unwrap()).unwrap().len();
});
assert_eq!(covered, 2);
```

- `IntervalReader::next_view` projects one validated line while borrowing
  the payload and canonical name. Use `visit_views` for the entire stream
  and the owned iterator to retain records.
- `IntervalIndex::with_threads` and `EndpointBuilder::finish_with_threads`
  build independent contigs concurrently. The secondary end array of an
  `IntervalIndex` is constructed on demand per contig.
- `IntervalIndex` borrows indexed records and emits borrowed hits with source
  ordinals. Use `EndpointIndex::from_records` when the record identities and
  payloads are unnecessary.
- `SweepJoin` accepts a fallible sorted right-hand iterator and sees one query
  at a time. Its callback can emit results immediately. Call `finish` to
  validate unconsumed input.
- `merge`, `subtract` and `coverage` operate on coordinates independent of I/O.
  Coverage emits nonzero constant-depth runs. Merge and subtraction collapse
  masks before producing new intervals.
- `persistent::IndexBuilder` writes new files atomically.
  `PersistentIndex::query` yields borrowed views. Safe buffered opening
  accepts an optional byte limit. See the [mapping contract](INDEX_FORMAT.md).
- With the `alignment` feature, `alignment::AlignmentReader` streams KIRA
  records. A borrowed alignment provides a contig, strand, span, CIGAR and
  block iterator for applications that already work with alignments.

Algorithms and readers are independent of CLI argument handling. Use
shared immutable indexes with application-owned threads where the data
lifetimes permit. The crate does not configure a global thread pool.
