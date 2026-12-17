# Indexed FASTA validation

For local FASTA files with a neighboring .fai, getfasta and nuc use
random access. BGZF FASTA also requires .gzi. On first access to a
contig, the reader checks that the FAI points immediately after the
corresponding FASTA header, including when an alias is used in the
query. It checks the declared length boundary and, for wrapped
sequences, the first line separator. This check seeks to the relevant
locations and reuses the indexed read window. It does not scan the
entire contig. For BGZF, blocks read through the GZI are also checked
against their compressed and uncompressed boundaries.

Use `--verify-reference FILE` to compare all input bytes with the
fingerprints captured when an indexed FASTA was prepared. The
manifest is a UTF-8 text file with these tab-separated lines in order.

| Column 1 | Column 2 | Column 3 |
| --- | --- | --- |
| `kira-fasta-fingerprint` | `1` | |
| `fasta` | FASTA byte count | Eight-digit IEEE CRC-32 |
| `fai` | FAI byte count | Eight-digit IEEE CRC-32 |
| `gzi` | GZI byte count | Eight-digit IEEE CRC-32 |

Include the last line only for BGZF. For BGZF the FASTA fingerprint
covers the compressed bytes. Generate the manifest once from files
whose index pairing has already been checked. Keep those files and
the manifest together, and keep the files unchanged during use.

```sh
python3 - reference.fa > reference.fingerprints <<'PY'
import sys
import zlib
from pathlib import Path

reference = Path(sys.argv[1])
with reference.open("rb") as stream:
    compressed = stream.read(2) == b"\x1f\x8b"

files = [("fasta", reference), ("fai", Path(f"{reference}.fai"))]
if compressed:
    files.append(("gzi", Path(f"{reference}.gzi")))

print("kira-fasta-fingerprint", 1, sep="\t")
for kind, path in files:
    size = 0
    crc = 0
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            size += len(chunk)
            crc = zlib.crc32(chunk, crc)
    print(kind, size, f"{crc:08x}", sep="\t")
PY
kira-intervals getfasta -fi reference.fa -bed queries.bed \
  --verify-reference reference.fingerprints
```

Manifest verification scans the input files in full before any
sequence output. CRC-32 detects accidental changes. Use a trusted
manifest. A layout-preserving substitution can pass first-access
checks when no manifest is supplied. Standard FAI and GZI files
remain usable without a manifest.
