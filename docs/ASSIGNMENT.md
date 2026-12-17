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
overlapping regions. The separate mapping policy below uses NH. Summary rows
follow the KIRA schema. `--bedtools` requires `all` because
it preserves the BEDTools counting contract.

## Template scope and multiple loci

Use `--unit fragment --fragment-scope template` to assign all retained primary
mates in one file and read group as a single unit, including mates on different
references. The default `contig` scope assigns each reference separately.
Use `--discordant exclude` with template scope to exclude pairs with retained
mates on different references. A retained single mate remains eligible. On one
reference the first mate defines strand and the union defines the footprint.
Across references each mate supplies the strand and footprint for its reference.
Overlap thresholds are tested against the footprint on the target reference.

`--multimapping all|none|fractional` applies separately from region assignment.
The default `all` keeps unit weight one. `none` rejects units with NH greater
than one. `fractional` weights each retained unit by one over NH. For fragments,
the largest available NH on the retained mates is used. Use
`--missing-nh include|exclude|error` to control units with no available NH.
The default `include` uses weight one. When both axes use fractional assignment,
a unit with NH=2 and three eligible region rows contributes 1/6 to each row.
Flag and MAPQ filters apply before NH and feature assignment. The NH tag records
the number of alignments reported by the producer. KIRA does not reconstruct
excluded loci, so filtering a secondary alignment may reduce the total retained
weight.

`--assignment-summary` writes one tab-separated diagnostic row per input file
to stderr. After the `assignment` label and one-based sample number, fields
report units after alignment filters, units assigned to a feature, units without
a compatible feature, ambiguous units, missing NH, multiple mappings, units
rejected by NH policy, cross-reference units and rejected cross-reference units.
Discordance is evaluated first, then NH, then region eligibility. Early rejection
excludes a unit from later fields. Use the default profile for BEDTools counting.

## Alternative loci

Use `--unit fragment --fragment-scope template --multimapping loci` to keep
primary and secondary alignments, excluding supplementary segments. A locus
is identified by read group, QNAME and positive HI. NH is required and must
agree across the template. A unique hit may omit HI. Duplicate mate slots,
more loci than NH, missing HI on multiple hits and conflicting NH are errors.
Each retained locus contributes 1/NH before region assignment. With
`--assignment-summary`, missing_weight sums (NH - observed loci) / NH across
observed templates after alignment filters, before region or discordance
filters. Templates removed entirely cannot be inferred. Existing fractional
mode keeps its primary-only fragment policy and maximum retained NH.
