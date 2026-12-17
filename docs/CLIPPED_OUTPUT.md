# Clipped interval output

`intersect` and `subtract` support `--clip-output` when they emit clipped
intervals. Choose `bed3` or `bed6` for a fixed-width span. Use `bed12` to
clip the original blocks and coding boundaries as well. BED12 omits spans
without any surviving block, including empty intervals. A plain interval
becomes one block. Use `original` to append the half-open start and end of
the clipped span to the original A record.

This option applies to A only. Additional columns requested with
`intersect -wb` follow the A schema. Original-record and summary modes
such as `-wa`, `-wo`, and `-c` have their own output contracts.
Without a schema choice the legacy variable-width behavior is preserved.
