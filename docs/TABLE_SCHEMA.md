# Lossless BED table exchange

The table command accepts `--schema bed-v1` in both directions for Bioframe,
PyRanges, and GenomicRanges. It adds metadata columns to the ordinary
interval coordinates and strand. GenomicRanges uses `--coordinates hts`
and represents unknown strand as `*`. Empty half-open intervals have no
inclusive representation.

The standard BED fields are available as named columns. The original
unknown strand spelling is retained when the table strand remains unknown. `KiraBedWidthV1`
distinguishes omitted fields from fields containing an empty string.
`KiraCoordinatesV1` records the table coordinate convention. Thick
coordinates remain in the BED convention and block starts remain relative.
`KiraBedExtraV1` stores fields beyond BED12 as consecutive byte-length
prefixed strings. Rows keep their original relative order and BED columns
are restored in their original order, independent of table column ordering.

When round-tripping through a dataframe, carry all Kira columns. Disable
automatic missing-value substitution in these columns and retain their
text representation if exact score and other field spelling matters. The
coordinates must remain integers and edits must preserve valid BED geometry.
Headers and comments from the source BED file are outside this row schema.
