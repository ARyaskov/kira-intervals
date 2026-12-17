# Interval table exchange

Use tab-separated tables with named coordinate columns. For example,

    kira-intervals table -i loci.bed --from bed --to bioframe --coordinates bed
    kira-intervals table -i loci.tsv --from pyranges --to bed --coordinates bed

BED always uses zero-based, half-open offsets. The required coordinates option
describes the table. Use bed for native Bioframe or PyRanges coordinates.
Use hts only for tables explicitly carrying one-based inclusive ranges.
Empty spans cannot be exported as inclusive ranges.

Bioframe columns are chrom, start, end and optional strand. PyRanges
columns are Chromosome, Start, End and optional Strand. Column order is
irrelevant on input. Output is a geometry projection, including strand.
Additional annotations are discarded. A table without strand produces
BED3. A table with strand produces BED6 with a dot name and zero score.
