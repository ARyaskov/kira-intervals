# Coordinate transforms for annotation files

For GFF3 and GTF, `shift`, `slop`, `flank`, and `shuffle` emit BED6 by
default. `--annotation-output bed3` emits only geometry. These projections
omit annotation headers, feature types, phase and relationships.

`--annotation-output model` preserves annotation fields and translates
connected models as a unit in `shift` and `shuffle`. GFF3 uses ID and Parent
edges. GTF uses gene and transcript IDs. A shared child connects its parents.
The enclosing model must fit the destination without clipping. Shuffle masks
apply to the enclosing model, including any gaps. Percentage shifts use the
length of the enclosing model. Rows retain input order and old sequence
directives are omitted.

`--annotation-output raw` opts in to legacy per-record coordinate edits
while retaining the original attributes. Use raw output only when the caller
can revalidate or regenerate affected annotations.
