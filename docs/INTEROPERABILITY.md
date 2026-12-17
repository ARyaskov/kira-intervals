# Indexed and binary inputs

The compression feature provides native BGZF output for text commands
using --bgzf. This is mutually exclusive with --gzip. Sort the data in
the required order before creating a Tabix index.

    kira-intervals sort -i a.bed --bgzf > sorted.bed.gz
    tabix -p bed sorted.bed.gz
    kira-intervals fetch -i sorted.bed.gz --coordinates bed --region chr1:0-10
    kira-intervals fetch -i sorted.bed.gz --coordinates hts --region chr1:1-10

Both examples select the first ten bases. The coordinate convention is
mandatory for fetch. BED ranges use zero-based half-open coordinates and
HTS ranges use one-based inclusive coordinates. KINT query retains its
zero-based half-open interface. Fetch requires local files, uses the
source contig spelling and selects records by their indexed extent. Request -header for HTS headers. A Tabix index may miss
variants whose extent was unknown at indexing time. Use a sequential VCF
or BCF scan with --variant-overlap for custom geometry.

## Native and external readers

With the alignment feature, [regional batches](REGIONAL.md) use native
BAM, CRAM, VCF or BCF readers. A single raw fetch still uses the
external reader by default. Use --fetch-backend to choose explicitly.
The alignment feature also selects native BAM and CRAM decoding for
intersect unless using the external sort plan or requesting an external
reader. The bigwig feature enables [direct signal summaries](SIGNAL.md).

The following tools provide external input adapters.

| Local input | Reader on PATH | Output of fetch | Index for fetch |
| --- | --- | --- | --- |
| BGZF text | tabix | original text | TBI or CSI |
| BAM and CRAM | samtools view | SAM | BAI, CSI or CRAI |
| BCF | bcftools view | VCF | CSI |
| bigBed, bb | bigBedToBed | BED | embedded |
| bigWig, bw | bigWigToBedGraph | bedGraph | embedded |

The last four rows also work as sequential inputs to intersect, including
-split and --algorithm external. Input type follows the extension or
--a-format and --b-format. For CRAM specify --reference ref.fa when needed.
These adapters pass arguments without a shell, stream text through the
existing parsers and propagate reader failures. They require only the
named tool for that input. Existing native alignment paths stay available
with the alignment feature. Fetch is a separate indexed operation. It does
not automatically rewrite a many-query join into individual regional seeks.

    kira-intervals intersect -a exons.bed -b reads.bam -split -c
    kira-intervals fetch -i variants.bcf --region chr2:1-200 --coordinates hts

## Paired and hierarchical features

pairtopair -a A.bedpe -b B.bedpe joins whole pairs. The default -type both
requires both ends to match distinct ends of a B pair, allowing a swap.
The either mode accepts any matching end. The neither mode emits A rows
with no endpoint match. Strand filters and -f apply per end. Missing ends
never match. Ordinary hits append the B payload in file order. Use -c, -u
or -v for count or existence predicates.

transcripts -i features.gff3 groups exons by direct Parent identifiers,
including shared exons. It checks declared mRNA or transcript IDs, strand,
contig and bounds where available. Output is BED12 in identifier order
with merged exon geometry, no CDS annotation and escaped IDs retained.
Exons can precede their parents or use implicit transcript IDs. This is
a direct exon-to-transcript projection, without recursive ontology traversal.

Select [hierarchy-aware transcript or gene models](ANNOTATION.md) to
resolve GTF and GFF3 parent links, project CDS bounds and form gene
unions. Use [assignment policies](ASSIGNMENT.md) to control how
multicov treats units matching multiple BED rows. For named coordinate
columns in Python workflows see [interval table exchange](TABLES.md).
