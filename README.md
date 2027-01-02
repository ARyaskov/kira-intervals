# kira-intervals

Use `kira-intervals` to find overlaps between genomic regions, count reads over
features and calculate coverage. Its BEDTools-style CLI and Rust library support
peak annotation, sequencing QC and comparisons of variant calls with gene models.

## Install

Install from [crates.io](https://crates.io/crates/kira-intervals) with Rust 1.100.1 or newer.

```sh
cargo install kira-intervals --locked
kira-intervals --help
```

For alignment and bigWig support, use this command instead.

```sh
cargo install kira-intervals --locked --features alignment,bigwig
```

Use Rust **1.100.1**, x86-64 with **AVX2** or ARM64 with **Advanced SIMD**
(including Apple M1), and at least **4 GiB RAM**. The target platforms are
Linux, Windows and macOS. The release artifacts and crates.io package are
prepared by the [release workflow](docs/RELEASING.md) on version tags and
published GitHub Releases.

## Supported formats

The CLI accepts tab-separated BED, bedGraph, GFF3, GTF, VCF,
SAM and configurable TSV through its text reader. BEDPE is available for
validation, statistics, endpoint conversion and paired joins. Optional alignment support adds SAM, BAM
and reference-backed CRAM conversion and alignment counting. The sequence
commands read FASTA with optional indexed access. See the
[interoperability guide](docs/INTEROPERABILITY.md) for indexed HTS queries,
BCF, binary tracks, transcript projection and optional runtime dependencies.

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

See [Library API](docs/LIBRARY_API.md) for construction and reuse,
including [streaming batch queries](docs/INDEX_FORMAT.md#ordered-library-batches).

## Data exchange

- [Regional reads](docs/REGIONAL.md) support indexed alignment and
  variant batches with the alignment feature.
- [BigWig signal summaries](docs/SIGNAL.md) use the optional bigwig feature.
- [Interval tables](docs/TABLES.md) exchange coordinates and strand with
  Bioframe and PyRanges.
- [Annotation models](docs/ANNOTATION.md) produce transcript or gene BED12
  rows for [read and fragment assignment](docs/ASSIGNMENT.md).
- [Join schemas](docs/RESULT_SCHEMA.md) describe BEDTools bin ordering.
  [Workflow reporting](docs/HARDWARE.md#workflow-reporting) documents JSON
  diagnostics on stderr.

## Performance and scope

On the measured 100,000-record synthetic workload on an Intel Core i7-12700,
unsorted overlap counts took 33 ms and approximately 4.6 MiB peak RSS, versus
795 ms and 38.7 MiB for BEDTools v2.31.1. The result applies to that workload.
The [benchmark report](docs/PERFORMANCE.md) includes sorted counts, coverage,
sorting, memory, and verification methods. The [validation guide](docs/VALIDATION.md)
covers matched revision benchmarks and independent scientific comparisons.

The default build reuses `kira-simd` for AVX2 byte scanning. The `alignment`
feature uses `noodles` for alignment I/O. See the
[KIRA integration inventory](docs/KIRA_INTEGRATION.md) and
[algorithm references](docs/ALGORITHMS.md). Read
[hardware and resource limits](docs/HARDWARE.md) before scaling up. See [worker scheduling](docs/WORKERS.md),
the [performance matrix](docs/PERFORMANCE_MATRIX.md) and the
[extended scientific checks](docs/SCIENTIFIC_EXTENDED.md). Dense joins
must still fit the active set in memory. The compatibility inventory
covers specific BEDTools commands and options.

MIT license.
