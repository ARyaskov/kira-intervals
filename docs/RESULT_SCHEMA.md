# Outer join record schemas

`intersect -loj`, `intersect -wao`, and `closest` keep the original
columns of matched B records. They emit the same number of B columns
when a query has no match. A B file must have a consistent field count
across its interval records. Multiple B files must have the same format,
field count and coordinate layout for these operations.

For an empty B file, the schema is known for bedGraph, GFF3, and GTF.
Use `--b-fields N` for an empty variable-width B file. The B format
and any TSV columns still apply. An explicit width is verified against
any records that are present. For a sorted streaming join, a width error
in a later B record can be reported after earlier output has been written.
Check the exit status before consuming the result.

TSV uses the start and end columns specified by `--columns` for the
negative coordinate placeholders. KINT v4 stores this mapping, so an
indexed TSV outer join produces the same placeholders as a text outer
join. Rebuild older TSV indexes to use their payloads in outer joins.
An index with mixed payload widths remains usable for queries and counts.

SAM outer join misses use the mandatory fields of an unplaced, unmapped
record. The FLAG is 4, reference positions are zero, and the unavailable
MAPQ is 255. Optional column placeholders are dots. The combined outer
join row is tabular output. See the [SAM format specification](https://samtools.github.io/hts-specs/SAMv1.pdf).

## BEDTools bin order

For unsorted BED databases, use `intersect --bedtools-order` with
`-wa -wb`, `-wb`, `-wo`, `-wao` or `-loj`. This profile visits the smallest
enclosing bins first, then positions of bins and original database
and row ordinals, matching BEDTools 2.31.1 on ordinary positive-length
BED intervals. It requires consistent B widths, assumes BED3 for an
empty database without an explicit width and rejects empty B intervals
or B ends above 2^35. The usual KIRA overlap and fraction policies
still apply. This ordering requires per-query scratch memory. Use
the separate `-sortout` option for coordinate order across databases.
