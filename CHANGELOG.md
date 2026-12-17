# Changelog

## Unreleased

- Add checked genomic coordinates, streaming text formats, sparse coverage,
  overlap/endpoint indexes, sorted sweeps and stable external sort.
- Add portable KINT storage, genome interval commands and FASTA operations.
- Use noodles-sam 0.96 for optional alignment conversion and counting.
  Rust callers using noodles-sam 0.93 record types must update their dependency.
- Establish a pinned BEDTools oracle and reproducible performance measurements.
