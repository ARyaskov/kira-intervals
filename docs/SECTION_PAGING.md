# Paged sectioned indexes

Choose an upper bound on each page's buffered size when building a
sectioned index. The value is an integer byte count with a minimum of 1024.

```sh
kira-intervals index -i features.bed --output features.ksc2 --sectioned --section-page-bytes 65536
kira-intervals query --index features.ksc2 --sectioned --region chr1:73000-74000
kira-intervals batch --index features.ksc2 --sectioned --manifest queries.tsv
kira-intervals inspect --index features.ksc2 --sectioned --verify-source features.bed
```

The ordinary sectioned writer still emits KSEC. The page writer emits KSC2,
which this release reads through the same `--sectioned` interface.
Existing KSEC readers reject the new magic. Page construction uses the
standard in-memory builder. Select the existing bounded index build for
inputs that cannot be collected in memory.

Each data page is independent and contains consecutive records of one
contig in sorted coordinate order, with file order preserved for ties.
The page limit includes the uncompressed KINT snapshot and worst-case
endpoint-validation scratch. The command budget additionally covers the
directory, shared metadata, aliases, and the requested operation's own
state. A record larger than the page budget fails before publication.

The KSC2 header has the KSEC layout with magic `KSC2\r\n\x1a\n`.
Each directory entry extends the 32-byte KSEC directory entry with four
little-endian 64-bit coordinates before the name. They are minimum start,
last start, maximum nonempty end, and the maximum nonempty end across all
pages so far on this contig. The metadata entry has four zeroes. The parent
directory checksum covers these fields. Page checksums and the validated
KINT structure are checked on every page load. The recorded page bounds
are compared with that structure.

A regional lookup bounds its work using the minimum start and prefix of
maximum ends. Long intervals stored in earlier pages remain visible when
they overlap the request. Noncandidate pages remain unloaded. Batch access
keeps verified pages in a least-recently-used cache bounded by the managed
budget and preserves manifest order. Counts are summed across disjoint
record pages. Every completed framed request emits one completion event.
Full inspection reads every page and requires each to pass validation.
