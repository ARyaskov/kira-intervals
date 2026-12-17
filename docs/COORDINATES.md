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
- VCF defaults to the full record span. See [VCF projections](VARIANTS.md)
  for `--variant-overlap pos|record|affected`, structural alleles and gVCF.
- SAM uses reference consumption by M, D, N, = and X. Split blocks cut at N
  and omit gaps. The alignment feature also supports deletion splitting
  through `bamtobed -splitD`. For SAM, BAM and CRAM, `genomecov` excludes
  deletions unless `-ignoreD` is set and excludes skips only with `-split`.
  Unmapped records have no interval. Mapped records must consume at least
  one reference base. SAM, BAM and CRAM reject intervals beyond the
  declared reference length and require a mapped reference to appear in
  its input dictionary when one is present. SAM without @SQ lines remains
  supported with unknown lengths. Explicit aliases apply to matching
  across streams after each alignment is checked against its own header.
  Alignments crossing the origin of a reference declared with TP:circular
  return an unsupported-geometry error.
- BED12 blocks must be positive, ordered, nonoverlapping, and inside the
  outer span. The split intersection counts a logical record pair once and
  computes its total shared block bases.
- Nearest distance is zero for overlaps, otherwise the intervening gap plus
  one. Signed distances are oriented by the reference or the specified
  record strand.
- Contig names match exactly after one explicit alias lookup. The CLI shares
  a reference dictionary across inputs. It rejects conflicting declared lengths
  and assembly labels from SAM/BAM/CRAM, VCF contig declarations, genome sizes,
  FASTA and KINT where available. Missing metadata cannot establish identity.
  Use `--assembly NAME` to label an index or require a matching label when
  opening it. For KINT, lengths cannot be recovered from interval endpoints.
- BEDPE retains two half-open endpoints, including explicitly unmapped
  ends. TSV can select zero-based genomic coordinates from arbitrary fields.
