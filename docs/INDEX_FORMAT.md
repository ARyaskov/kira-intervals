# KINT versions 1 through 4

A KINT file stores immutable, exact-contig interval queries over zero-based,
half-open ranges. Coordinates use unsigned 64-bit integers. The writer retains
empty intervals and their payloads for record accounting. Empty intervals are
excluded from mathematical overlap results.

Contig names use UTF-8 and sort lexicographically by bytes. Records sort by start
within each contig and retain input order for equal starts. Each query yields
results in that same order.

## Binary layout

All integers use little-endian encoding. Fixed-width sections start at multiples
of eight bytes. The format serializes fields explicitly and does not depend on
Rust struct layout or native pointer width. The variable-width text section ends
at EOF with no padding.

### Header

The first 96 bytes of the header have the following fields.

| Offset | Width | Field |
| ---: | ---: | --- |
| 0 | 8 | Magic bytes `4b 49 4e 54 0d 0a 1a 0a` |
| 8 | 2 | Version, 1 without schema, 2 with schema, 3 with endpoints, 4 with projection metadata |
| 10 | 1 | Encoding marker, currently 1 for little-endian |
| 11 | 1 | Coordinate width in bytes, currently 8 |
| 12 | 1 | Index layout, currently 1 for the median tree |
| 13 | 1 | Flags. Bit 0 marks a source fingerprint. Bits 1–7 are zero. |
| 14 | 2 | Reserved, zero |
| 16 | 8 | Contig count |
| 24 | 8 | Record count |
| 32 | 8 | Directory offset, 96 in version 1, 104 in versions 2 and 3, variable in version 4 |
| 40 | 8 | Record offset, equal to directory offset plus 32 times contig count |
| 48 | 8 | Text offset, equal to record offset plus 40 times record count (56 times in versions 3 and 4) |
| 56 | 8 | Text length in bytes |
| 64 | 8 | Assembly identity length in bytes |
| 72 | 8 | Source provenance label length in bytes |
| 80 | 8 | Source fingerprint length in bytes, if flagged |
| 88 | 4 | Source fingerprint IEEE CRC-32, if flagged |
| 92 | 4 | File IEEE CRC-32 |

The file checksum covers bytes 0 through 91 followed by bytes 96 through EOF.
Both source fingerprint fields are zero when bit 0 is clear.

Version 2 adds these checksummed fields before the contig directory.

| Offset | Width | Field |
|---:|---:|---|
| 96 | 1 | Source format code. BED is 1, bedGraph is 2, GFF3 is 3, GTF is 4, VCF is 5, SAM is 6, and TSV is 7. |
| 97 | 3 | Reserved, zero |
| 100 | 4 | Shared number of tab-separated fields in source payloads. Zero denotes mixed widths or an index with no records. |

The reader checks the declared field count against the stored payloads.
The library reader supports all four versions. The library builder writes version 1
by default for consumers using older readers, and version 2 when configured
with `with_format`. The CLI writes version 4 by default. Use `index --compact` to
produce version 2 for older readers, omitting projection metadata and endpoint
arrays. To use an indexed
database for `intersect -wao` or `-loj`, build an index with a fixed-width
schema from the original source. All versions support query and count
operations. Older readers reject newer versions.

### Contig directory

Each 32-byte entry consists of four unsigned 64-bit fields.

| Offset within entry | Field |
| ---: | --- |
| 0 | Contig name offset, relative to the text section |
| 8 | Contig name length in bytes |
| 16 | First record index, zero-based within the record section |
| 24 | Number of consecutive records |

Names are unique and nonempty. Each directory entry owns a nonempty range of
records. These ranges form one contiguous partition of the record section in
directory order. An empty index has zero directory entries and zero records.

### Records

| Offset within entry | Width | Field |
| ---: | ---: | --- |
| 0 | 8 | Interval start |
| 8 | 8 | Interval end |
| 16 | 8 | Maximum nonempty interval end in the node's subtree |
| 24 | 8 | Payload offset, relative to the text section |
| 32 | 4 | Payload length in bytes |
| 36 | 1 | Strand code, 0 for unknown, 1 for plus, or 2 for minus |
| 37 | 3 | Reserved, zero |

The start may equal the end. The maximum stored at a leaf containing an empty
interval is zero. At an internal node, the maximum combines its nonempty end,
if any, and the maxima of its child ranges. A subtree over record indices
`[lo, hi)` uses node `lo + (hi - lo) / 2`, a left range up to that node, and
a right range starting at the next record. Each contig's directory interval is
the root range for its tree.

### Text

The text section consists of the assembly identity, the source provenance
label, all contig names in directory order, and all payloads in record order.
Each field is valid UTF-8 and has an explicit length. Strings have no NUL
terminators or separators. Payloads may be empty. Zero-length metadata means
that the writer supplied no label for that field.

## Validation and use

Opening validates lengths and offsets with checked arithmetic before traversing
the sections. It then verifies the checksum, exact section boundaries, UTF-8,
coordinate ordering, directory partitioning, encoding markers and every
subtree maximum. Opening takes linear time in file size and reads the file to
validate it in either mode.

Buffered opening owns a snapshot. Use `PersistentIndex::open_with_limit` to
bound the number of retained index bytes. The mapped API borrows directly from a
file mapping without constructing a heap index. Its caller must ensure that the
underlying file object cannot be modified or truncated by any writer throughout
the mapping's lifetime. The kernel's page cache supplies mapped pages on
demand. File checksum validation can fault in all of those pages during open.

To detect an accidentally stale index, the producer can store a fingerprint of
the same source byte stream used to make the indexed records. A consumer with
the original source can call `PersistentIndex::verify_source` to compare the
byte length and CRC-32. The source label is descriptive and is never opened
automatically. CRC-32 detects accidental corruption and cannot establish
cryptographic authenticity.

Queries binary-search the contig directory and traverse the median tree in
start order. A subtree with maximum end at or below the query start is pruned.
Nodes starting at or after the query end and their right subtrees are skipped.
Query cost is logarithmic in the number of contigs plus the number of tree
nodes examined. Worst-case interval traversal is linear within one contig.
The stack has a fixed bound derived from the address-space width and query
results borrow the index's strings.

Construction keeps the input records, a sort order, directory ranges, and
subtree maxima in memory. The writer streams the serialized index into a
temporary file in a trusted destination directory, flushes and syncs the file,
then publishes it by atomic same-directory replacement. The directory itself
is not synced, so survival of the replacement after abrupt power loss depends
on the filesystem. Existing buffered snapshots remain valid. Existing file
mappings remain valid where the platform permits replacement and the original
file object stays immutable.

The CLI fingerprints the raw input, including gzip headers, compressed data
and any embedded GFF3 FASTA section. Use
`inspect --index FILE --verify-source ORIGINAL` to check a local file.
A matching fingerprint covers the bytes only. Aliases, coordinate policies
and other parser options are separate inputs to reproducibility.

## Version 3 endpoints

The header extends version 2 with version number 3. Zero schema bytes
indicate unavailable schema information for library writers. Enable this
layout through IndexBuilder::with_endpoints. Readers still accept v1 and v2.

Between records and text, each contig of N records has N sorted starts
followed by N sorted ends (little-endian u64). Both arrays exclude empty
intervals and use u64::MAX padding. The arrays cost 16 bytes per record.
Opening verifies these arrays against the actual records. For contigs whose
record ends are out of order, verification sorts the nonempty record ends
using up to eight bytes per record of scratch. An unfiltered count uses two
binary searches. For one-off
or space-sensitive workloads the compact layout avoids this extra work.

## Version 4 projection metadata

The CLI and the library builder with `with_format` and `with_projection`
write version 4. This layout retains both endpoint arrays and adds the
following checksummed fields between the schema and directory.

| Offset | Width | Field |
| ---: | ---: | --- |
| 104 | 2 | Projection policy version, currently 1 |
| 106 | 1 | Coordinate convention, 1 for zero-based half-open u64 |
| 107 | 1 | VCF overlap mode, 1 for pos, 2 for record, 3 for affected, zero for other formats |
| 108 | 4 | IEEE CRC-32 of the alias dictionary |
| 112 | 8 | Alias pair count |
| 120 | 32 | Four one-based u64 TSV columns for contig, start, end and optional strand. Zero denotes an absent strand. All four are zero for other formats. |
| 152 | 8 | Number of known reference lengths |
| 160 | Variable | Reference lengths followed by zero padding to the next eight-byte boundary |

Each length entry contains the byte count of the canonical name and
reference length as two u64 integers followed by the UTF-8 name. Names
are strictly sorted by bytes and include declarations for references
without records. Unknown lengths have no entry. Readers reject unknown
policies, malformed tables and inconsistent format-specific fields.

The alias checksum covers pairs sorted by alias. Each alias and its
target are encoded as an eight-byte little-endian byte count followed by
UTF-8 bytes. An empty dictionary has count and checksum zero. This check
helps detect accidental configuration changes. It does not authenticate
the dictionary or establish biological assembly identity.

Use `inspect --index FILE` to review the stored interpretation without
supplying the original dictionary. For an index built with aliases, pass
the same mapping to query, batch and intersect. Row order is irrelevant.
An index built without aliases still permits unambiguous read-time aliases.
Indexed joins compare known lengths and assembly declarations and inherit
the stored VCF or TSV projection for a matching A format. Explicit
conflicting options fail. Options for a different A format still apply to A.

Versions 1 through 3 report an unknown projection. Their stored intervals
remain queryable. Rebuild from the original source when verification of a
VCF mode or TSV mapping is needed. Byte-level source verification alone
cannot distinguish different projections of the same file.

## Opening cost and sectioned containers

The default reader validates the entire index, including its checksum,
directory, geometry, endpoint arrays, and every payload. If the ends of the
nonempty records are already sorted, it validates the endpoint arrays in one
pass with no endpoint scratch allocation. Otherwise it sorts just the ends of
the nonempty records of each contig. A buffered-open limit includes the
snapshot and this temporary array. It limits these managed allocations and
does not represent process RSS.

Keep a validated `PersistentIndex` in memory for repeated queries. The CLI
`batch` command uses the same checked snapshot for all manifest rows. For a
regional lookup into a multi-contig index, explicitly opt in to a sectioned
container.

```sh
kira-intervals index -i variants.vcf --output variants.ksec --sectioned
kira-intervals query --index variants.ksec --region chr21:0-1000000 --sectioned
kira-intervals inspect --index variants.ksec --sectioned
```

A sectioned query verifies the directory and shared metadata at open, then
validates the entire block for the requested contig before producing hits.
Unrelated blocks are neither loaded nor checked by a query. Sectioned inspect
validates every block sequentially. A reusable library session is available
through `SectionedIndex::open_with_limit` and `load`. The loaded
`PersistentIndex` can serve subsequent queries of that contig. The session
limit includes the directory, shared metadata, and each newly loaded block and
its validation scratch. Callers retaining multiple loaded blocks must account
for them separately.

The block size depends on the number of records on a contig. A regional
query still reads the entire selected contig. Section containers use a
separate magic value, so older readers reject them. Use a regular KINT for indexed joins.

### Section container encoding

All integers are little-endian. The 32-byte header starts with magic
`4b 53 45 43 0d 0a 1a 0a`, followed by a u64 directory offset, u64 directory
entry count, u32 directory CRC-32 and four zero bytes. The directory CRC covers
the first 24 bytes of the header followed by the directory through EOF.

Individual KINT blocks partition the bytes between the header and directory.
The first is an ordinary KINT with zero records containing the shared
provenance and projection metadata. Subsequent blocks contain the records
of one contig each, ordered by contig name. Metadata such as aliases and
reference lengths is stored once in the first block. A record block retains
its source format and field count. The shared schema identifies the format.

Each directory entry consists of a u64 offset, u64 length, u64 record count,
u32 embedded KINT file CRC-32, u32 name byte count and UTF-8 name. Only the
first entry has an empty name. A query checks that the chosen block checksum,
identity and record count agree with the directory and validates all content
using the ordinary KINT reader. CRC-32 detects accidental corruption. Keep the
container immutable during a session.

## Ordered library batches

Use PersistentIndex::batch with an iterator of BatchRequest values.
Resolve aliases to stored contig names before submitting the requests.
The callback receives the ID and a BatchEvent for each count, existence
result or borrowed hit. Complete marks the end of every successful
request, including zero-hit queries. A consumer error stops processing
immediately. Previously delivered events remain visible. The version 1
CLI manifest retains its original tabular format and omits Complete.

Use `batch --index variants.ksec --sectioned --manifest queries.tsv` to
query a sectioned container in manifest order. Visited contigs are validated
and cached within the command's managed budget. The cache evicts the least
recently used sections before loading another contig. Missing contigs
produce zero counts and no hits. Use `inspect --sectioned` to validate
sections that a particular batch does not visit.

### Building large indexes

Use `index -sorted` for inputs sorted lexicographically by canonical contig
and by ascending projected start within each contig. This validates the
declared order, preserves input order for ties and stages payloads and index
tables on disk. Use `index --algorithm external` for unordered input.
External construction snapshots and fingerprints the original byte stream,
then streams the final merge directly into the index writer. Temporary files
are placed under `--tmp-dir` when specified. Both paths accept stdin with an
explicit format.

These modes support KINT, `--sectioned` KSEC, and paged KSC2. They write the same layout,
metadata and payload order as ordinary construction and atomically replace
the result only after successful completion. The budget controls decoder
line limits, metadata and the endpoint sort workspace. Temporary disk
capacity must accommodate the snapshot and sort runs in external mode, plus
staged index tables and payloads in both modes.

## Version 5 optional record projections

A non-compact KINT build can store split blocks, a selected numeric field,
or both. Older index versions remain readable. The version 5 header
has an additional 16 bytes after the ordinary schema or padded
projection header. The first unsigned 64-bit word is 1 for split
blocks and 0 otherwise. The second stores the one-based source field
number, or zero when numeric projection is disabled. Version 5 always
contains endpoint arrays.

After the original text section are 32 bytes for every record in stored
order. The four unsigned 64-bit words are the index of the first block,
the number of blocks, their total length, and the bits of the numeric
value. Finite values are stored as IEEE binary64. The canonical quiet
NaN bit pattern 0x7ff8000000000000 encodes unavailable values. An absent
or nonnumeric field can still exist in the original payload. Interval
blocks follow the record projection table as start and end pairs, each
an unsigned 64-bit coordinate. Blocks are counted from zero and are
ordered, nonoverlapping, and within their parent span. Explicit empty
block lists are valid.

The checksum covers the header extension and all appended bytes.
Readers also check table and block bounds, verify total lengths, and
compare block coordinates and numeric cache entries to the original text. A block
projection preserves stored geometry and length without parsing the
source payload for each indexed hit.

Use `index -split --numeric-column 5` to store blocks and the fifth
field. Either option can be selected independently and works with in-memory
and disk-staged KINT builds. Both `intersect -split --index` and `map --index`
can also read older schema-bearing indexes by decoding the original
payload. Text aggregations preserve the original spelling of numbers.
