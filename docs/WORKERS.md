# Parallel execution

Use `--threads N` to opt into parallel work. Parallel interval reports
create workers as chunks are dispatched. Each worker keeps a writer
buffer, returns its reusable input vector, and has at most one job
outstanding. The coordinator consumes results and errors in input order.
Oversized output still spills to disk. A short input that fits in the
first chunk runs on the caller.

Chunk size starts at up to 512 rows. As workers complete chunks, the
coordinator adjusts the row target toward two milliseconds of measured
rendering time. This target never raises any of the existing memory or
row limits. Work that exceeds a worker's scratch limit runs on the caller
after earlier jobs complete. Coverage workers reduce depth bins per
chunk and the coordinator merges them in source order.

Index construction distributes contigs by estimated entry count, largest
first, to the least loaded partition. Builds with fewer than 2,048
entries or only one contig run serially. External sort creates reusable
workers for its run partitions when enough records and memory are
available. The coordinator combines the sorted partitions into one disk
run per memory chunk using a shared writer. The final merge still breaks
ties in input order.

The `workers_created` field of `--stats` reports the cumulative number of
threads started by interval report pools, external sort pools, and
contig index construction in the command process.

Endpoint and persistent intersect reports and endpoint coverage can
transfer decoded rows between threads in reusable text slabs. One
descriptor per row points to the payload and contig, and contiguous
records on the same contig share its stored name. Oversized rows render
on the caller after earlier output drains. The chunk controller also
uses source admission and FIFO wait and drain times on these paths.
