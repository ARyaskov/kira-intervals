# VCF overlap policies

Use `--variant-overlap pos|record|affected` on VCF input. All three
policies retain the original VCF row as its payload. Internal coordinates
are zero-based and half-open.

| Policy | Reference coordinates emitted by `convert` |
| --- | --- |
| `pos` | The single reference base at POS. Length and allele geometry are ignored. |
| `record` (default) | The reference span including REF and any extent from structural or reference-block alleles. |
| `affected` | The changed reference span after removing common prefix and suffix bases. The union of nonempty alternate-allele spans must be contiguous. Split a record with disjoint affected spans into separate input records first. |

A VCF 4.5 deletion with POS 100, REF `A`, ALT `<DEL>`, and
`SVLEN=20` projects to `[99,100)`, `[99,120)`, or `[100,120)`
under the respective policies. `DEL`, `DUP`, `INV`, and `CNV`
(including their subtypes) use the per-allele extent after the POS anchor.
The absolute value of SVLEN also accepts the legacy signed representation.
The length of a symbolic insertion does not extend its reference span.
Single and paired breakends use the local site. Their partner coordinate
never extends the local interval.

With `affected`, insertions and breakends with no reference bases
affected are empty intervals at the local junction. Empty intervals do
not overlap. An unchanged REF or a reference block returns an empty
interval at POS. The VCF spanning-deletion placeholder `*` adds no
affected bases, since the originating deletion has its own record.
Unknown symbolic alleles cannot be projected to affected bases.

A `<*>` or `<NON_REF>` reference block covers the POS base and extends
by the largest available sample FORMAT/LEN in VCF 4.5 and headerless
inputs. A legacy INFO/END can supply a missing block extent or structural
allele length. VCF 4.5 checks that an accompanying END agrees with the
derived record span. Older declarations retain the former record-level
interpretation of END. Ambiguous allele-level extents are an error in
affected mode.

This projection does not rewrite sample fields or normalize alleles against
a reference FASTA. It uses nominal event coordinates and excludes
confidence intervals. Telomeric POS 0 has no representable nonnegative
reference base in these policies. With `affected`, projected start
coordinates may move relative to POS. When an operation requires sorted
input, ensure order by the projected coordinates.

See [VCF 4.5](https://samtools.github.io/hts-specs/VCFv4.5.pdf) for SVLEN,
LEN, and END definitions.
