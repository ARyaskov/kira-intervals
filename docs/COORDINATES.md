# Coordinate semantics

Internal and KINT coordinates represent `[start, end)` over `u64`. A
nonempty pair overlaps exactly when `a.start < b.end && b.start < a.end`.
Adjacent intervals do not overlap. Merge combines adjacent intervals by
default. Empty intervals are retained as records and yield zero overlaps and
zero covered bases. BEDTools can expand zero-width records in certain
commands. KIRA uses explicit empty ranges instead.

- BED, bedGraph and `query --region CONTIG:START-END` are already zero-based
  and half-open.
- GFF3 and GTF convert `[start, end]` at one-based coordinates to
  `[start - 1, end)`. GFF3 interval iteration stops at an embedded FASTA section.
- VCF uses POS minus one and REF length. An explicit non-breakend INFO/END
  supplies the one-based inclusive upper bound. Breakends describe the local
  REF span. Insertions described by an anchored REF include that anchor.
- SAM uses reference consumption by M, D, N, = and X. Split blocks cut at N
  and omit gaps. The alignment feature also supports deletion splitting
  through `bamtobed -splitD`. For SAM, BAM and CRAM, `genomecov` excludes
  deletions unless `-ignoreD` is set and excludes skips only with `-split`.
  Unmapped records have no interval.
- BED12 blocks must be positive, ordered, nonoverlapping, and inside the
  outer span. The split intersection counts a logical record pair once and
  computes its total shared block bases.
- Nearest distance is zero for overlaps, otherwise the intervening gap plus
  one. Signed distances are oriented by the reference or the specified
  record strand.
- Contig names match exactly, including case. Assembly is a persistent index
  metadata label. Cross-file reference identity validation is a caller responsibility. Explicit text aliases apply one
  exact lookup to the matching key.
- BEDPE retains two half-open endpoints, including explicitly unmapped
  ends. TSV can select zero-based genomic coordinates from arbitrary fields.
