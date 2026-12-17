# Breakend validation

Run `validate --breakends remote` to check paired VCF breakend ALT coordinates
against the available reference dictionary. An explicit genome dictionary takes
precedence over contig declarations. Position zero and the last position plus
one are valid telomere coordinates. Angle-bracket virtual contigs do not have to
appear in the genomic dictionary. This mode supports regional subsets.

Run `validate --breakends complete` to additionally check explicit MATEID
links. Each link requires an ID, a present reciprocal mate, consistent loci
and orientations, and consistent EVENT when both alleles provide a value.
Single breakends and records without MATEID remain valid. This mode can retain
breakend links up to the shared memory limit.
