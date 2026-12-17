# Architecture

`Interval` validates unsigned 64-bit ranges. `formats::IntervalReader` reads
entries with a bounded line buffer and converts text coordinates at the input
boundary. Its source payload is retained when a command emits complete records.
The optional alignment module exposes checked borrowed views of records
decoded directly by noodles.

The CLI chooses an endpoint index for unrestricted count-only intersection,
a sorted sweep on explicit sorted input, a persistent reader when supplied,
or a static interval tree for ordinary unsorted overlap output. The A source
streams into each reader. `explain` reports the selected path, SIMD backend,
thread count, configured memory estimate, file sizes when available, and index
usage. Files on stdin have unknown size. Sorted sweeps keep the active B set
and a lookahead record, validate the unused B tail, and can use genome dictionary
order. Coverage accumulates interval boundaries and emits constant-depth
runs or streams bases on demand.

External sort spills stable runs into a private temporary directory and merges
with bounded fan-in. Explicit external intersection sorts both inputs using
that path, then streams the sorted files through the sweep. Persistent indexes use a portable, checksummed format
with atomic replacement and borrowed query results. A buffered open is the
CLI default. Mapped opening is available through an explicitly unsafe library
constructor whose contract requires immutability of the underlying file.

Static in-memory trees retain source records. Their secondary end arrays
are initialized lazily for count and nearest queries. A borrowed reader
view lets single-threaded count and validation paths reuse one line buffer.
Parallel queries use bounded chunks of owned input. The caller decodes
while workers compute and serialize. A FIFO drains chunks in input order,
spilling large output to temporary files. Each slot has separate input,
scratch and output allowances from the same remaining command budget.
Oversized queries run alone after earlier results drain. Sorted streams
retain a single owner for the active set. There is an
independent endpoint-only representation for count workloads and a median
tree on disk. Genome-wide sparse coverage and advanced closest modes can
retain per-contig candidate data or perform a scan. Output comparisons are
deterministic for a given resolved set of input files and flags.
