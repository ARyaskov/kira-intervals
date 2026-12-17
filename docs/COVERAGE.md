# Coverage and counting policies

## Target bases

The default `coverage --denominator span` uses the entire A interval,
including introns. With `-split`, only shared blocks contribute covered bases.
Use `-split --denominator blocks` for a target consisting of the union of A
blocks. Breadth, mean depth and the feature and global histograms all use
that target. Per-base output omits introns but keeps the original one-based
offset from the A start. Counts measure features touching the target.

## Alignment units

For SAM, BAM and CRAM, `coverage` and `multicov` support the following modes.

| Option | Contribution |
| --- | --- |
| `--unit alignment` (default) | One contribution per retained mapped alignment. |
| `--unit read` | Primary alignments only, with each mate contributing independently. |
| `--unit fragment` | Union the retained primary mates on each contig. Count a template once per overlapping target, and overlapping mate bases once for depth. |

Use `-split` to exclude reference skips. Deletions remain in these commands'
reference spans. Fragment mode preserves gaps between disjoint mates. The
grouping key consists of canonical contig, read group and QNAME within a file.
It supports coordinate and name order and stores groups within the managed
memory budget. Repeated primary mate slots, unnamed pairs and ambiguous
first/last flags are errors. Unpaired reads contribute individually. If only
one mate passes the filters on a contig it contributes its own bases and
strand. Otherwise the first mate defines the fragment strand.

## Filters

Apply filters before grouping. Unmapped alignments never contribute.
`--primary-only` excludes both secondary and supplementary alignments.
Use `--exclude-secondary` or `--exclude-supplementary` independently for
finer control. `-p` requires the proper-pair flag. In `coverage` use
`--exclude-duplicates` and `--exclude-qcfail` to remove those classes.
In `multicov` both classes are excluded unless enabled with `-D` and `-F`,
respectively. Alignment-specific options require an alignment B input.

`-q N` applies an inclusive minimum mapping quality. MAPQ 255 means unavailable.
Without a positive threshold missing qualities pass. With a positive threshold
they fail. Override either default using `--missing-mapq include|exclude`.

## Fraction thresholds

Native `multicov -f F` requires at least F of the target and `-r` also
requires at least F of the alignment or fragment. With `-split`, the
denominators are the summed block lengths.

`multicov --bedtools` follows the BEDTools 2.31.1 comparison convention.
Its split path requires strictly more than F of the alignment footprint
and, with `-r`, strictly more than F of the target blocks. The unsplit
comparison uses the target first and accepts equality. This option also
keeps MAPQ 255 by default. With `-S`, an unstranded target differs from either
mapped strand in this mode. The native mode requires a known target strand.
The compatibility switch does not change the counting unit or imply
compatibility with every BEDTools feature.

## Sorted inputs

Use `coverage -sorted` to stream coordinate-sorted A and B records in the
same contig order (lexical by default, or provided by -g). Counts and means
need no depth events. Breadth and histograms drain completed events.
Per-position output drains the first active target as input advances.
Nested targets can remain pending behind earlier rows to preserve A order.
Arbitrary-order mate grouping requires the indexed path. Omit -sorted for
fragment counting. The default command still accepts unsorted input.

With genomecov -sorted, input order follows the supplied genome sizes or
the alignment header. Future blocks of spliced reads stay pending until
their coordinates are reached. Disorder can be detected after partial
output. Always check the exit code.
