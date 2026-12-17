# Sequence identity

Sequence lengths, assembly labels, MD5 values and topology are compared per canonical name. An explicit assembly applies to all sequences. Missing metadata is unknown. Matching declarations do not verify the underlying FASTA sequence. Circular topology is metadata only and does not enable wraparound coordinates.

KINT v4 uses projection revision 2 only for nonempty sequence identities. After the length table comes a little-endian u64 count, followed by sorted rows of four length-prefixed UTF-8 strings (name, assembly, MD5, topology). Lengths are little-endian u64. Empty optional strings encode unknown values. Revision 1 remains readable. Older readers reject revision 2. Compact indexes omit projection metadata.

Use validate -i rows.bed -g genome.sizes to require known contigs and check full spans against a sizes table or FAI. VCF validation always checks the full record against known lengths, including under --variant-overlap pos. Use validate -i rows.vcf --check-ref reference.fa to compare REF against FASTA, ignoring case. N is literal. An adjacent FAI enables random access.

## Verification evidence

`inspect` emits tab-separated `reference_identity` rows for stored declarations.
Fields are name, assembly, MD5, topology and the literal `declared`. Empty fields
are unknown. The separate length and assembly rows retain their original meaning.
A matching name or length alone cannot establish sequence identity.

`validate --check-ref ref.fa --verify-reference manifest --identity-report`
uses the same FASTA, FAI and optional GZI fingerprint checks as getfasta and nuc.
The opt-in report distinguishes file CRC verification from the number of VCF
records whose REF bases matched. REF checks only cover the supplied alleles.
File fingerprints detect accidental changes relative to a trusted manifest.
They do not verify a declared whole-contig MD5.
