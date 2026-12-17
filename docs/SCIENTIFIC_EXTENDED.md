# Extended scientific validation

Run the supplemental checks after building the executable with
`--all-features`. The runner requires Python 3.11 or newer and uses
BEDTools and SAMtools on PATH.

```sh
python3 scripts/scientific_extended.py --self-test
python3 scripts/scientific_extended.py target/release/kira-intervals \
  --report scientific-extended.json
```

The suite creates its fixtures in a temporary directory. It records the
tool versions, executable and source SHA-256 hashes, commands, and output
hashes for completed checks. An external-tool failure or mismatch fails the
run and is recorded in the JSON report. The self-test verifies that the
numeric comparator rejects changes to coordinates and counts, partial
results, nonfinite values, and underflow of a nonzero result.

| Path | Independent comparison |
| --- | --- |
| `closest -d` with each tie policy | Enumerated half-open coordinate distances and BEDTools |
| Regular KINT and sectioned KSEC regional reads | Direct selection from the original BED rows with duplicate records retained |
| `map` sum, mean and median | Python `math.fsum`, `statistics.mean`, and `statistics.median` |
| `groupby -o mean` | Python Decimal at precision 400, including finite means of overflowing sums |
| Fragment grouping in four input modes | Per-template unions of covered positions from SAMtools-decoded BAM |
| `multicov -split` threshold of one | Collocated boundary cases distinguish inclusive native and strict BEDTools semantics |
| `genomecov -dz` depth | Per-base Python coverage from decoded records, BEDTools, and SAMtools depth |
| Indexed FASTA extraction with reverse strand | Python slicing and reverse complement, compared with SAMtools faidx |

The suite also compares multi-database BED join schemas and bin order
against BEDTools. Pass --ucsc to require bedGraphToBigWig and
bigWigToBedGraph. That mode checks the decoded values and integrates
them base by base for 350 target intervals, including gaps, explicit
zeros, negative signals and empty spans, against native signal output.

The [original validation suite](VALIDATION.md) also covers
strand-aware transcript overlaps with GenomicRanges, coverage against
mosdepth, and VCF, BCF, BGZF, and binary track interoperability. Run both
suites when checking a release. The synthetic expectations fix specific
coordinate, numerical, and filtering semantics. The reports identify the
tested public commands and versions.

## CI coverage

The compatibility workflow runs the seeded Python checks, BEDTools and the
expanded independent scientific comparisons on every pull request. It
builds the official 1.25 SAMtools and BCFtools archives with release asset
checksums and runs the regional Rust tests with
`KIRA_REQUIRE_HTS_TEST_TOOLS=1`. Missing tools in that job cause failure.

Scheduled, manually dispatched and release runs also exercise mosdepth,
UCSC, and GenomicRanges using a checksum-verified GENCODE Basic V49 snapshot.
The GenomicRanges run uses Bioconductor 3.24 (R 4.6), pinned by container
digest. A separate Python check reads and filters interval tables through
Bioframe and PyRanges. Scientific reports list completed comparisons and
oracle versions. UCSC's binary checksums identify the versions executed by
the workflow. UCSC and external annotation comparisons are intentionally
omitted from the shorter per-PR run.
