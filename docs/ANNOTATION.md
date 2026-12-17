# Annotation models

`transcripts -i annotation.gff3` keeps the original BED12 projection
of GFF3 exon rows with direct `Parent` attributes. Select hierarchy-aware
projection with `--model transcript` or `--model gene`. The hierarchy
reader selects GTF automatically for `.gtf` inputs (including compressed
inputs). Use `--annotation-format gff3|gtf` for unrecognized suffixes or
standard input.

```sh
kira-intervals transcripts -i annotation.gff3 --model transcript
kira-intervals transcripts -i annotation.gtf --model gene --missing-parent infer
```

Genes receive the union of exon blocks from their transcripts. Output uses
zero-based, half-open BED12 coordinates, ordered by model identifier. The
thick bounds are the envelope of the CDS blocks; a model without CDS has
equal thick bounds at its start. CDS and UTR blocks must be inside exons.
For a transcript with no exon rows, the union of its CDS and UTR blocks
provides its footprint. Introns and unannotated bases are omitted. Gene
BED12 thick bounds are a summary across its transcript isoforms.

The reader accepts children before parents, supports multiple GFF3 parents,
and decodes percent-escaped identifiers before linkage. GTF uses the
`gene_id` and `transcript_id` attributes. A GFF3 feature with a declared ID
can have multiple rows when all rows agree on the feature type and parents.
Gene and transcript declarations must be unique. The reader rejects cycles,
incorrect parent types, conflicting contigs and strands, and child spans
outside declared parent spans. A valid parentless transcript can appear in
transcript output. Gene output contains rows only for genes linked to a
transcript footprint.

`--missing-parent error` rejects unknown referenced parents by default.
`--missing-parent infer` constructs missing models from the known parent
identifiers and child geometry. GTF can infer a missing transcript and its
gene from exon-level attributes. GFF3 can infer a missing model's type and
span from its children; links above that model require explicit records.
`--missing-parent skip` drops unresolved links, preserving each valid
branch of a feature with multiple parents. A part with no parent identifier
can only be skipped. Other feature classes are outside the hierarchy reader's
gene, transcript, exon, CDS and UTR model.
