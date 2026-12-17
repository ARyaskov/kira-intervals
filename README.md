# kira-intervals

Genomic interval arithmetic for the command line and Rust applications. The
library exposes interval queries, exact overlap counts, sorted streaming joins,
sparse coverage and persistent indexes. The executable provides familiar
BEDTools-style commands and accepts tab-separated BED, bedGraph, GFF3, GTF, VCF
SAM and configurable TSV through its text reader. BEDPE is available for
validation, statistics, endpoint conversion and paired joins. Optional KIRA alignment support adds SAM, BAM
and reference-backed CRAM conversion and alignment counting. The sequence
commands read FASTA with optional indexed access. See the
[interoperability guide](docs/INTEROPERABILITY.md) for indexed HTS queries,
BCF, binary tracks, transcript projection and optional runtime dependencies.

## Install

Use Rust **1.100.1**, x86-64 with **AVX2** or ARM64 with **Advanced SIMD**
(including Apple M1), and at least **4 GiB RAM**. The target platforms are
Linux, Windows and macOS. The release artifacts and crates.io package are
prepared for publication through the release workflow.

```sh
cargo install --path . --locked
cargo install --path . --locked --features alignment
```

## Use

```sh
kira-intervals intersect -a reads.bed -b genes.bed -wa -wb
kira-intervals intersect -a reads.bed -b genes.bed -c
kira-intervals intersect -a stdin -b genes.sorted.bed -sorted -c < reads.sorted.bed
kira-intervals sort -i unsorted.bed --memory-limit 128M --tmp-dir /scratch
kira-intervals index --input genes.gtf.gz --output genes.kint
kira-intervals query --index genes.kint --region chr1:100000-200000
```

Use `kira-intervals --help` for the command list and
`kira-intervals COMMAND --help` for each option inventory. The
[compatibility guide](docs/COMPATIBILITY.md) describes output order, formats,
verified combinations and migration differences. Coordinates are unsigned
64-bit, zero-based and half-open inside the library and in KINT query regions.
See [KINT projection and compatibility](docs/INDEX_FORMAT.md) for index
versions and [indexed FASTA validation](docs/FASTA.md) for checking
reference files and sidecars.

```rust
use kira_intervals::{Error, Interval, algorithms::EndpointIndex};

fn example(index: &EndpointIndex) -> Result<usize, Error> {
    Ok(index.count("chr1", Interval::new(100_000, 200_000)?))
}
```

See [Library API](docs/LIBRARY_API.md) for construction and reuse.

## Performance and scope

On the measured 100,000-record synthetic workload on an Intel Core i7-12700,
unsorted overlap counts took 33 ms and approximately 4.6 MiB peak RSS, versus
795 ms and 38.7 MiB for BEDTools v2.31.1. The result applies to that workload.
The [benchmark report](docs/PERFORMANCE.md) includes sorted counts, coverage,
sorting, memory, and verification methods. The [validation guide](docs/VALIDATION.md)
covers matched revision benchmarks and independent scientific comparisons.

The default build reuses `kira-simd` for AVX2 byte scanning. The `alignment`
feature reuses `kira-bam` for alignment I/O. See the
[KIRA integration inventory](docs/KIRA_INTEGRATION.md) and
[algorithm references](docs/ALGORITHMS.md). Read
[hardware and resource limits](docs/HARDWARE.md) before scaling up. Parallel query execution, disk-backed active sets for dense joins, and
complete BEDTools compatibility remain open.

MIT license.
