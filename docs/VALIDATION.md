# Validation and revision benchmarks

See the [extended scientific suite](SCIENTIFIC_EXTENDED.md) for
additional numerical, regional, assignment and signal checks. Use
the [performance matrix](PERFORMANCE_MATRIX.md) for seeded workload
generation, resource metrics and complete output checksums.

## Independent checks

Build the release executable with all features enabled. The scientific
runner requires Python 3.11 or newer, BEDTools, SAMtools, BCFtools,
bgzip, tabix and mosdepth on PATH. The --ucsc option also exercises the
UCSC tools bedToBigBed, bigBedToBed, bedGraphToBigWig and bigWigToBedGraph.
Supply the gzipped UCSC hg38 genePred table, its source, Rscript and
GenomicRanges for the annotation check. Keep reference data outside Git.

    cargo build --locked --release --all-features
    python3 scripts/scientific_validation.py target/release/kira-intervals \
        --report science.json --ucsc --gencode wgEncodeGencodeBasicV49.txt.gz \
        --source https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeBasicV49.txt.gz

The report includes invoked commands, reference versions, source and output
SHA-256 hashes, feature counts and statistical checks. Byte comparisons
reject an empty reference and mismatches including a single changed field.
The two seeded placement checks use 22,000 draws each over 11 allowed
starts. The chi-square threshold of 40 with ten degrees of freedom is a
regression detector. It cannot establish uniformity for arbitrary masks.

On macOS ARM64 the runner passed 27 checks using BEDTools 2.31.1,
SAMtools, BCFtools and HTSlib 1.25, mosdepth 0.3.14 (the available
Bioconda build for osx-arm64 with HTSlib 1.24), and GenomicRanges 1.66.0.
For GENCODE v49 basic on GRCh38 chr21, the runner compared every stranded
overlap count for 3,265 transcript spans against 27,585 exons, including
repeated exon coordinates. The reference table SHA-256 was
f7f63e50d8967b435aec919964d009a72d9c7f72d24e6f68d699c55ad8debae2.
GenomicRanges uses one-based closed intervals, so the reference script
adds one to BED starts and preserves ends. SAMtools depth and mosdepth
include duplicates in this comparison and exclude deletions and skips.
Variant checks cover POS, REF, END and SVLEN. FORMAT/LEN is separately
tested against VCF 4.5 expectations. These checks include small generated
BAM and CRAM files and a CSI coordinate above 512 MiB. They do not cover
full whole-genome alignment cohorts.

## Matched performance comparison

    python3 scripts/benchmark/revisions.py BEFORE AFTER --report performance.json

The benchmark requires Unix wait4 and Python 3.11 or newer. Use release
binaries built with the same compiler, profile and features. It checks
a SHA-256 of complete nonempty stdout before reporting a speed ratio.
Index construction is outside query timing. Each version builds its own
index from the same text. Sorted coverage is enabled explicitly for the
candidate. Inputs are local and generated from the same deterministic
fixtures. The commands and peak resident sizes are in the JSON report.

Local wall times in milliseconds on macOS ARM64, Rust 1.100.1, comparing
56df962 to the optimized implementation. The coverage rows include the
follow-up in 55f9229. Other rows use 58a2415. The follow-up only changed
the sorted coverage loop.

| Workload | Before | After | Ratio |
| --- | ---: | ---: | ---: |
| closest, 8,000 by 8,000, k=5, strand and direction | 3525.96 | 31.22 | 112.95x |
| coverage, 2,000 targets by 200,000 features | 61.97 | 33.95 | 1.83x |
| coverage counts | 40.15 | 38.47 | 1.04x |
| coverage mean | 49.36 | 34.44 | 1.43x |
| genomecov bedGraph | 43.71 | 41.96 | 1.04x |
| split intersection, 1,000 by 1,000 BED12 | 186.34 | 37.00 | 5.04x |
| KINT counts, 1,000 queries by 5,000 hits | 364.58 | 6.12 | 59.53x |
| shuffle, 8,000 rows and 4,000 masks | 127.04 | 9.44 | 13.45x |
| getfasta, two small queries on 32 Mb | 64.79 | 5.72 | 11.32x |
| multiinter, two 8,000-row inputs | 17.33 | 12.83 | 1.35x |
| unionbedg, two 8,000-row inputs | 16.66 | 12.95 | 1.29x |

These are single observations, with one additional paired coverage measurement
after warming both executables. The first invocation of the newly copied
optimized executable took 283.56 ms for coverage. The warm measurement
reduced peak RSS from 35.48 to 6.33 MiB. Small differences in short runs can
be noise. No speed guarantee follows for other hardware, input distributions
or full-genome workloads.
