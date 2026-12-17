# VCF geometry validation

The VCF reader checks the ALT grammar and parses `INFO/END`,
`INFO/SVLEN` and sample `FORMAT/LEN` in each projection, including
`--variant-overlap pos`. Paired breakends require two matching brackets,
a remote reference and position, and a replacement sequence on one side.
A single breakend uses a dot on one side of its replacement sequence.
The remote position may be zero to denote a telomere. Local positions
must be positive to produce an interval.

Use `validate --strict -i FILE.vcf` to check cross-field geometry even
when the requested projection is POS-only. Strict validation checks
modern reserved-field semantics when the file declares VCF 4.5 or
later in the 4.x series. It checks consistency of END with REF, SVLEN
and LEN and rejects attempts to infer multiple missing structural
lengths from one END. Legacy signed SVLEN and applicable END fallbacks
remain supported. This validation covers row-local geometry and does not
resolve mate links, check the reference sequence or validate the full
header and all genotype fields.

The affected projection returns one interval per VCF row. If multiple
alternate alleles contribute a contiguous, nonempty range, the interval
describes that range and omits separate point locations from insertions
and breakends. If the nonempty ranges are disjoint or the row has only
distinct points, the affected projection returns an error. Split such
records into allele-level rows if each location must be preserved.

See the [GA4GH VCF 4.5 specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf)
for ALT syntax, breakends, structural variants and reference blocks.
