# BEDTools compatibility

The pinned oracle is [BEDTools v2.31.1](https://github.com/arq5x/bedtools2/releases/tag/v2.31.1).
The differential script compares complete stdout bytes and requires success
from both executables. Its 69-case alignment-enabled inventory passed on Linux x86-64. This
percentage applies to that inventory. It does not cover every flag,
combination, format or possible input. The separate benchmark confirms exact
stdout for counts and coverage and checks both coordinate order and the
complete record multiset for sorting.

## Interval and quantitative commands

| Command | Available options and ordering |
| --- | --- |
| `intersect` | `-wa -wb -wo -wao -loj -u -v -c -C -f -F -r -e -s -S -split -sorted -g -header -names -filenames -sortout`. A order is retained. Within B, indexed hits are ordered by start, end and source position, and swept hits by start and source position. `-sortout` combines indexed B join output in coordinate order. With `-sorted`, use `-g` for a contig order other than lexicographic. `--index` supports stored records and count predicates, with a reduced flag set. `--algorithm external` sorts both inputs using scratch space and emits sorted A order. |
| `sort` | `-i -g -header --algorithm --tmp-dir`. Stable contig/start order. `-g` follows the dictionary. |
| `merge`, `cluster` | `-i -d -s -g`. Require contig/start order, lexical by default or specified by `-g`. Merge skips empty intervals and emits BED3 in coordinate order. Cluster retains each empty row with its own ID, leaving the current nonempty cluster unchanged. |
| `subtract` | `-a -b -A -f -F -r -e -s -S -split`. A order, then increasing fragment coordinates. |
| `complement` | `-i -g -L`. Genome dictionary order. |
| `closest` | `-a -b -d -D -k -t -io -iu -id -fu -fd -mdb -s -S -names -filenames -header`, plus `--min-distance` and `--max-distance`. A order, followed by database order for `-mdb each`, then selection rank. Signed ties are emitted upstream before downstream when all ties are requested. |
| `window` | `-a -b -w -l -r -sw -sm -Sm -c -u -v`. A order followed by B coordinate order. |
| `coverage` | `-a -b -counts -mean -d -hist -split -s -S -sorted -g`. A order followed by ascending position or depth. The unit of count is an input feature. Breadth is the union of covered bases. |
| `genomecov` | `-i -g -bg -bga -d -dz -split -ignoreD -sorted`, or `-ibam` with an alignment-enabled build. Genome dictionary order, then ascending coordinate or depth. |
| `multiinter`, `unionbedg` | `-i -names -header -empty -g`, with `-filler` for unionbedg. Inputs must be independently sorted. The streaming merge coalesces adjacent and overlapping intervals within each multiinter file. Overlapping signal values in a single unionbedg track are rejected. Coordinate order, using genome order for `-empty`. |
| `map` | `-a -b -c -o -null -s -S`. A order, B coordinate order for collapsed aggregations. |
| `jaccard` | `-a -b`. A single summary row over merged sets. |

For intersection, the ordinary output flags `-wa` and `-wb` can be used
alone or together. The modes `-wo -wao -loj -u -v -c -C` are mutually
exclusive. `-C` implies one count per database with multiple B files.
`-s -S` and `-r -F` are exclusive. `-r` and `-e` are exclusive.
`-sortout` is for indexed text joins. Full payload modes keep original
fields. When A coordinates are clipped, output uses BED coordinates and
retains independent BED name, score and strand fields where applicable.
Geometry-dependent BED7+ fields are omitted on clipped rows. `-split`
uses logical records with their shared block length. The no-payload
intersection mode emits the envelope intersection.

## Transformations, sequence and alignment

| Command | Available options and ordering |
| --- | --- |
| `slop`, `flank` | `-i -g -b -l -r -pct -s -header`. Input order. |
| `shift` | `-i -g -s -p -m -pct -header`. Input order. |
| `makewindows` | `-b -g -w -s -n -i -reverse`. Input or genome order and ascending windows. |
| `sample` | `-i -n -seed --seed -header`. Uniform reservoir sampling without replacement, emitted in source order. |
| `random`, `shuffle` | `-g -seed --seed`. Random adds `-l -n`. Shuffle adds `-i -excl -chrom -chromFirst -header`. Default seed is zero. Random emits draw order; shuffle preserves record order. Uniformity applies to eligible starts, subject to the selected chromosome policy. |
| `groupby` | `-i -g -c -o -inheader -outheader`. Aggregates consecutive equal keys in source order. |
| `expand` | `-i -c`. Expands selected lists in order, requiring equal lengths. |
| `getfasta` | `-fi -bed -fo -s -name -name+ -nameOnly -split -tab -bedOut -fullHeader -rna`. Region order. |
| `maskfasta` | `-fi -bed -fo -mc -soft -fullHeader`. FASTA order. |
| `nuc` | `-fi -bed -pattern -s -seq -C -fullHeader`. Region order. |
| `bamtobed` | `-i --reference -split -splitD -bed12 -cigar`. Alignment order, then block order. |
| `bedtobam` | `-i -g -mapq -bed12 -ubam`. Input order with dictionary-ordered header. |
| `multicov` | `-bed -bams -q -f --reference -split -s -S -r -D -F -p`. BED order with one count column per alignment file. |

See [coverage policies](COVERAGE.md) for `--unit`, `--denominator`,
alignment filters, and the `multicov --bedtools` threshold convention.

The last three commands and binary coverage input require the `alignment` feature. Alignment regions
use checked reference bounds. BAM output accepts alignment-length fields
that fit the upstream BAM writer. FASTA lookup is strict about missing
contigs and out-of-bounds coordinates. The FASTA implementation may normalize
wrapping. Format-specific geometry cannot be preserved when generic
transformations move BED7+ records. Such transformations return errors.
Split BAM coverage counts a read once even if multiple blocks hit A. The
BEDTools v2.31.1 oracle counts two hits for a single spliced read when both
blocks meet the query in the inspected fixture. The breadth and depth from
that fixture agree.
Seeded output is reproducible within KIRA. BEDTools uses different RNG
sequences. `map` and `groupby` support count, distinct, collapse, sum, min,
max, mean and median.

## KIRA commands and formats

- `index` writes a KINT file with optional assembly and source provenance.
  `query` returns the original payload in indexed order, or BED3 with
  `--bed`. `inspect` reports record count and provenance.
- `validate` consumes an input for structural checks. `stats` reports
  record count and span bases. `convert --to bed` emits BED3 with optional
  split blocks.
- `batch` shares an opened index across a versioned TSV manifest. Start with
  `kira-intervals-batch<TAB>1` and follow with rows containing ID, operation
  (`count`, `exists`, or `query`) and a zero-based region. Output is in
  manifest order, with each output row prefixed by ID.
- `explain` takes intersection arguments. Its output describes the engine
  selection and file characteristics without reading interval contents.

Text interval inputs accept BED3–BED12, bedGraph, GFF3, GTF, VCF, SAM, and TSV.
`--columns CONTIG,START,END[,STRAND]` selects one-based TSV field indices.
`--aliases FILE` maps exact contig names for matching and derived output
across text, decoded alignments, FASTA, genome dictionaries and KINT.
Alias chains and ambiguous canonical names in a reference directory are errors.
Its rows contain an alias and canonical name separated by a tab. Original
payload output keeps the source name. BEDPE is available in the paired library
parser and through `validate`, `stats`, and `convert --ends first|second|both`.
Format inference uses the filename. Use `--format`, `--a-format` or
`--b-format` where applicable to override it. `-` and `stdin` select standard
input. Gzip is detected by magic bytes and validates concatenated members.
This also decodes BGZF as gzip, without requiring the BGZF-specific terminal
marker or furnishing virtual offsets. `--gzip` compresses compatible text
stdout. Genome dictionaries accept the first two columns of a sizes or FAI
file. See [seed policies](SHUFFLE.md) for --seed auto and --replicate.

See [interoperability](INTEROPERABILITY.md) for --bgzf output, BCF,
Tabix access, paired-record joins and binary alignment intersection.
BAM-specific intersection flags
`-bed` and `-ubam` are unsupported on `intersect`. The native bedtobam
command has its own `-ubam` flag. Full GFF/VCF semantic validation, absolute
BEDTools output ordering, signed multi-database edge cases, and the
zero-width compatibility convention do not have general guarantees.
Unsupported options give errors.

## Indexed FASTA

getfasta and nuc automatically use a neighboring .fai for regular FASTA
and an additional .gzi for BGZF. The read-ahead window covers nearby
requests without changing output order. Keep both indexes in sync with
the reference. Structural checks cannot detect every stale index.
Standard input, missing FAI, maskfasta and -fullHeader use the sequential
reader. The indexed reader validates only accessed sequence bytes.
