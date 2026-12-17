# Ambiguous region assignment

The `multicov` command supports `--assignment all|none|fractional`. Apply
this policy to eligible BED rows after the existing flags, strand rules,
block projection, and overlap thresholds.

- `all` counts a unit once for every eligible row. This is the default and
  emits integer counts.
- `none` counts a unit if exactly one row is eligible. It emits integer
  counts.
- `fractional` adds one divided by the number of eligible rows to each
  eligible row. It emits decimal counts computed with compensated binary64
  summation. A unit with no eligible rows contributes zero.

Each BED row is one recipient, including duplicate rows or rows with the
same name. Use disjoint gene identifiers and one BED12 row per gene from
`transcripts --model gene` for gene-level output with `multicov -split`.
`--unit fragment` decides assignment once from the combined geometry of
the accepted primary mates. `--unit read` accepts primary alignment
records. These options address assignment of a record or fragment to
overlapping regions. They do not classify multimapping from the `NH`
tag or search competing alignment loci, and they do not produce
featureCounts or HTSeq summary rows. `--bedtools` requires `all` because
it preserves the BEDTools counting contract.
