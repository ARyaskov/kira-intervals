# Running benchmarks

Use Linux with GNU time, Python 3.11 or newer, sufficient scratch space,
and pinned [BEDTools v2.31.1](https://github.com/arq5x/bedtools2/releases/tag/v2.31.1).
The compatibility workflow records the source archive SHA-256.

```sh
cargo build --locked --release
python3 scripts/benchmark/run.py target/release/kira-intervals /path/to/bedtools \
  --count 100000 --queries 100000 --profile uniform --seed 717 --runs 3 \
  --out benchmarks/local.json
python3 scripts/benchmark/render.py benchmarks/local.json
cargo bench --locked --bench queries
```

The CLI benchmark generates synthetic records using the specified seed. Profiles
are uniform, clustered, nested and power-law. Choose `--count` and `--queries`
to scale the input. Large datasets need enough working disk for inputs and
outputs. The current comparison uses in-memory paths for the unsorted workloads.
The generator does not assume that large jobs fit in RAM.

Each reported CLI sample is a separately timed command, including process
startup, parsing, compute and serialization. Inputs are warm from setup and
an excluded warm-up run. The harness alternates execution order, measures wall
time and GNU time CPU/peak RSS, and verifies stdout after each sample. Sorted
count starts from already ordered files. Include separately measured sorting
cost when comparing a workflow that starts from unsorted input. Sort comparison
requires the correct contig/start order and the same multiset of complete records.
This allows documented differences in tie order without ignoring a lost record.

The Rust harness times construction, buffered and mapped reopening, and queries
over the same 100,000 records and queries. It compares every query count across
its four paths. It uses disposable local storage and warm cache. Raw results
are committed in `benchmarks/`.

Public biological benchmarks remain open. Record assembly identity, accessions,
archive URLs, checksums and license before incorporating a public workload.
Dedicated hardware is needed for parallel scaling, cold cache and hardware
counter experiments.
