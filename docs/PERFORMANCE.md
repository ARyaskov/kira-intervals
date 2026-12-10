# Performance

These measurements used Linux x86-64, an Intel Core i7-12700, AVX2, 20
available logical processors, and approximately 30.6 GiB visible memory.
Both tools ran single-threaded. The source and result files were on tmpfs
with warm cache. Values are medians of three matched-output runs after
warm-up. Source inputs and methodology are in [Benchmarks](BENCHMARKS.md)
and the individual samples are [machine-readable](../benchmarks/i7-12700-uniform.json).

| Operation | Dataset | Competitor | Version | Competitor s | KIRA s | Speedup | Competitor KiB | KIRA KiB | RSS ratio | Threads | CPU | SIMD | Verification |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| intersect count | uniform, 100,000 B, 100,000 A | BEDTools | v2.31.1-zip-src | 0.7954 | 0.0325 | 24.44x | 39,628 | 4,748 | 8.35x | 1 | 12th Gen Intel(R) Core(TM) i7-12700 | AVX2 | byte-for-byte |
| intersect sorted count | uniform, 100,000 B, 100,000 A | BEDTools | v2.31.1-zip-src | 0.0408 | 0.0315 | 1.30x | 6,968 | 3,148 | 2.21x | 1 | 12th Gen Intel(R) Core(TM) i7-12700 | AVX2 | byte-for-byte |
| coverage | uniform, 100,000 B, 100,000 A | BEDTools | v2.31.1-zip-src | 0.7533 | 0.0756 | 9.96x | 42,600 | 21,120 | 2.02x | 1 | 12th Gen Intel(R) Core(TM) i7-12700 | AVX2 | byte-for-byte |
| sort | uniform, 100,000 B | BEDTools | v2.31.1-zip-src | 0.0679 | 0.0355 | 1.91x | 36,808 | 16,268 | 2.26x | 1 | 12th Gen Intel(R) Core(TM) i7-12700 | AVX2 | contig/start order plus complete record multiset |

The sorted row excludes prior sorting for both tools. On this input the
sorted path misses the 1.5x lower speedup target. Build and query phases,
warm I/O, startup and output all contribute to the end-to-end rows.

## Library phase timing

The independent library harness used 100,000 records and 100,000 queries
on one contig. Median seconds are from three warm runs. All paths returned
the same count for each individual query.

| Phase | Seconds |
| --- | ---: |
| In-memory augmented index build | 0.006504 |
| Endpoint index build | 0.004219 |
| Persistent build including atomic file write | 0.013723 |
| Persistent buffered open and validation | 0.003186 |
| Persistent mapped open and validation | 0.001704 |
| In-memory hit enumeration | 0.015035 |
| Endpoint counts | 0.007394 |
| Persistent buffered enumeration | 0.024020 |
| Persistent mapped enumeration | 0.023960 |

The file size was 5,861,263 bytes. Reopening preserves the work of index
construction. Mapped per-query traversal is slower than the in-memory
traversal in this workload. The [raw timings](../benchmarks/i7-12700-library.tsv)
include observed minimum and maximum values.

## Open measurements

The measured SIMD path is byte scanning on AVX2. Neither NEON performance
nor AVX-512, allocation counts, cold-cache or NVMe behavior, scalability
past one thread, and comparative throughput on public biological data
were measured. Compare endpoint layouts and the persistent traversal on
nested or skewed datasets before adding a SIMD or tree backend. Profile
input decoding and output serialization on realistic compressed workflows
before tuning producer queues or buffer sizes.
