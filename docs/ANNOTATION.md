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

## Provider profiles

Use `--annotation-profile refseq` with RefSeq GFF3 to allow direct CDS
children of genes, exon children of declared pseudogenes and immunoglobulin
or T-cell receptor V, D, J and C gene segments as transcript-like nodes. A direct
CDS contributes to the gene's coding footprint. It does not create a transcript
row. Use `--annotation-profile ensembl` with Ensembl-style GTF. Gene and
transcript identifiers remain separate and are used verbatim.

Both provider profiles validate CDS phase values and check adjacent CDS segments
in transcription order. Both profiles reject overlap of CDS and UTR
within a transcript. Gene output summarizes isoforms whose CDS and UTR can
overlap one another. The `strict` profile preserves the existing hierarchy and
interval checks. With either provider profile, `--verbose` reports the number
of output transcript footprints inferred from CDS and UTR rows.

Named CDS chains are checked independently within the RefSeq and Ensembl
profiles. GFF3 uses the CDS ID and GTF uses the protein ID within its
transcript. Anonymous CDS parts are checked together within their parent
model. Conflicting phase values on identical spans fail validation. A
recognized RefSeq translation exception permits overlapping segments and
phase shifts across one- or two-base gaps.

## Sequence regions

GFF3 readers enforce both endpoints of each `##sequence-region` declaration.
Declare each region once in the header. Use an `Is_circular=true` landmark
spanning the whole sequence before any of its origin-crossing features.
Circular features may start within the sequence and cover at most one full
traversal. Interval operations retain the unrolled GFF3 coordinate system.
For overlaps across the origin, project wrapped features into two intervals
relative to the same landmark before performing linear interval operations.

GFF3 `###` ends an annotation component. Parts may precede parents within
a component. Once closed, its graph is released and subsequent components
cannot refer to its IDs. Output remains globally ordered by model ID.
