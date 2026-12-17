# KIRA integration

GitHub default branch heads were identified on 2026-12-10. An upstream head
lookup records the revision. API details below refer to the specific checked
source snapshot or published crate, which can differ from the head.

| Repository | Default branch head |
| --- | --- |
| kira-simd | `abc71ac637f9145eecba001db751d8dd6cf80e05` |
| kira_kv_engine | `0b27a4cbcd716c4805af39e609f0a3f86c10267b` |
| kira-fastq | `4d1ed9b6ea7ff55185b4a81be5a1402227a1373a` |
| kira-bam | `f79077389293390ea979b2c8d85088ad1c005b90` |
| kira-bio-tools | `5726aa313d1027cbb3afa4eac267b69b87a74f49` |
| kira-ls-aligner | `a5d84356231e7f6f04023f562936d6fcf8d7dbdd` |
| kira-pairs | `7d7b1fa3d13a7b049103254c5d12450c3feb6302` |
| kira-scg | `3b7c934590958acc74d05f096b292464267be9c5` |
| kira-scio | `685992afe445a5a659cb4d3bbfaaa40597adfe5e` |
| kira-shared-sc-cache | `e2ad2d043438e695484c3626bd2311f9c7fc5230` |
| kira-biodata-manager | `47c66da226d6c81c33ad04315f6e6ab753b65c9d` |
| kira-vrs | `4a5d0529442a2a37bb481b38f9127626403c4094` |
| kira-spliceqc | `8fc91bcb9cbba8508ab009edb677b1df7aaec9a4` |

## Linked dependencies

- [kira-simd 0.1.0](https://docs.rs/kira-simd/0.1.0/kira_simd/) supplies the AVX2
  byte scanner. Its ARM byte functions and selected ASCII/u32 helpers
  delegate to scalar in that release. KIRA Intervals uses an isolated NEON
  byte scanner until equivalent upstream vector functionality is available.
- The optional `alignment` feature uses noodles directly for streaming
  and indexed I/O. Both paths use the same SAM header, record and reference
  types. SAM and BAM reuse a record buffer. CRAM uses the buffered reader
  with an indexed FASTA repository when a reference is supplied.

## Evaluated boundaries

- A local integration check with kira-bam 0.6.2 passed a decoded record
  to `Alignment::from_record` and wrote a record from
  `AlignmentReader::next_record` through `BamWriter`. Both projects use
  noodles-sam 0.96. The interval crate builds independently of the sibling
  checkout.
- [kira-bam 0.6.1](https://docs.rs/crate/kira-bam/0.6.1/source/Cargo.toml)
  requires noodles-sam 0.93 and noodles-bam 0.98. Its public record types
  are incompatible with noodles-sam 0.96. Exchange SAM or BAM streams with
  this release. Rust callers passing records to `Alignment::from_record`
  should use the noodles-sam version in this project's manifest.
- Cached [kira_kv_engine 0.12.0](https://docs.rs/kira_kv_engine/0.12.0/)
  (`7b9b906b3f3fc62a2c6868385033ceb96ec04375`) provides
  `HybridIndex::lookup_verified` and `IndexBuilder::build_exact_u64`.
  Exact membership matters for unknown queries. Sparse static dictionaries
  are candidates for benchmarking. Interval queries also require ends or
  subtree maxima. Current lookup uses exact sorted names or hash keys.
- The available kira-bio-tools checkout
  (`321fe98508231d976c75e0c7cf72386fc40479e8`) exposes unified VCF/BCF
  readers and BGZF readers/writers. Its `RegionSet` and `GenomicKey` store
  u32 coordinates. A direct optional adapter needs checked width conversion
  and review of BCF APIs that currently materialize a text record.
- Cached kira-fastq 0.4.0
  (`ccdfcec08119866cbce7f29698be12a4c93771a9`) provides FASTQ-facing readers
  and writers. Some generic backend modules are private.
- Cached kira-ls-aligner 0.8.3
  (`a1b968002a5f5dbd7be8c3c9d48e9a9a36cd4631`) uses KIRA BAM 0.6.0 and
  older noodles SAM record types. A shared in-memory adapter requires
  matching dependency versions.
- Local kira-pairs, kira-scg, kira-scio and kira-biodata-manager checkouts
  informed paired-fragment, assay, and dataset interoperability planning.
  The kira-scg CI structure informed the lint gate, broad test matrix and
  reference oracle jobs. Complete source and runtime interoperability review
  remains open, including kira-shared-sc-cache, kira-vrs and kira-spliceqc.

Keep adapters downstream of upstream I/O crates. Upstream dependency on the
interval crate would create a cycle if the interval crate also depended on
that I/O crate. Higher-level consumers should pass borrowed coordinates, an
iterator of records, or a shared immutable index. Assemblies and dictionary
name correspondence need validation at the caller's boundary.
