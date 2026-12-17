# Indexed regional queries

`fetch --region CONTIG:START-END --coordinates bed` uses zero-based,
half-open coordinates. Use `--coordinates hts` for a 1-based, inclusive
region. The existing single-region raw output uses the HTS or UCSC command
line tools by default.

```sh
kira-intervals fetch -i reads.bam --regions windows.bed --coordinates bed
kira-intervals fetch -i reads.cram --reference genome.fa --region chr1:0-1000 \
  --coordinates bed --fetch-backend native
kira-intervals fetch -i variants.bcf --regions windows.bed --coordinates bed \
  --project --variant-overlap affected
```

Batch queries take nonempty BED regions and select the union. For a native
query, a record that overlaps two regions is emitted once; two identical
records in the data remain two records. The BAM and CRAM readers visit
references in header order. The VCF and BCF readers visit references in
lexicographic order for indexed lookup. Within a reference, results follow the file order.
Nearby regions share a read and widely separated batches seek independently.

The `alignment` feature provides native BAI or CSI for BAM, CRAI for CRAM,
TBI or CSI for BGZF VCF, and CSI for BCF. Put the associated index next to
the data, such as `reads.bam.bai` or `variants.bcf.csi`. CRAM with
reference-dependent data needs `--reference` and an indexed FASTA.
Use `--fetch-backend native` to require the native reader or
`--fetch-backend external` to select installed samtools, bcftools, Tabix
or UCSC readers. The default uses native reads for batches of these four
formats and for variant projection when the feature is available. A
failed native read reports an error. Native SAM and VCF output is
serialized from the decoded records, and lexical details can differ from
externally serialized output.

For VCF and BCF, `--project` emits BED3 using the shared POS, record,
or affected geometry policies. Record selection precedes projection, so
the emitted interval may extend beyond the request or describe an
insertion point. For VCF 4.5 and later 4.x files, or older files declaring
INFO/SVLEN, fetch scans the records once in file order. It applies the
shared record-span policy, including the structural variant anchor, the
legacy END fallback and reference blocks. Standard index extents and
regional reader filters can disagree with that policy. The sequential
fallback preserves distinct identical rows and avoids missing the last
base of a deletion or extending the reference footprint of an insertion.
Native mode still opens the input index. A KINT built with the desired
projection supports queries directly against the projected geometry.

For BAM, CRAM, VCF and BCF, apply `--aliases` to both the requested
names and the source dictionary. The query sent to the decoder uses the
original source name. Multiple aliases for the same requested sequence
are merged, and ambiguous source dictionaries or windows outside a known
reference length are rejected. Raw SAM and VCF output retains source names.
BED projection uses canonical names. External BAM and CRAM use a header
probe for the same checks. An external compressed VCF read without the
compression feature requires the installed bgzip command.

With the `alignment` feature, indexed, endpoint, and sorted
`intersect` plans decode BAM and CRAM natively. They read CIGAR geometry
from the binary records and serialize SAM fields only when the result
requires them. Specify `--alignment-backend external` for the samtools
adapter. Builds without the feature also use that adapter. The
`--algorithm external` plan uses the existing disk sort adapters.
