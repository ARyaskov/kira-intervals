# BigWig signal summaries

Build with the optional bigwig feature. The command
`kira-intervals signal -a regions.bed -b track.bw` reads a local BigWig
directly at full resolution. Each output row preserves the target fields
and adds four tab-separated columns in this order.

1. Number of bases with a recorded value, including explicit zeros.
2. Integral of the signal, weighted by the clipped width of each run.
3. Mean over recorded bases, or a dot when no bases are recorded.
4. Mean over the entire span with missing values treated as zero, or
   a dot for an empty target.

By default a target is its half-open genomic span.
Unknown references and targets outside declared lengths are errors.
The index decoder manages its own read buffers outside the CLI memory
pool. Existing UCSC conversion and fetch commands remain available.

Select `-split` to aggregate only BED12 blocks or split SAM intervals.
The denominator for the fourth column then uses the total block length.
With `--moments` three more columns report the minimum, maximum and
population variance across bases with recorded values. They are missing
when no value is recorded. Missing bases do not enter the variance.

Use `--sorted` for targets in canonical lexicographic contig order with
nondecreasing starts. The reader reuses a bounded tile of full-resolution
runs across nearby queries and produces rows in input order. Long blocks
stream directly to the accumulator. Neither mode uses the BigWig zoom
levels.
