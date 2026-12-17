# Hardware and execution

The support baseline is x86-64 with AVX2 and OS support for the required
register state, or AArch64 with Advanced SIMD. That includes Apple M1.
The CLI checks availability before executing optimized routines.
`Hardware::detect` exposes the same check through a typed error. Standard
Rust architecture detection handles the x86 extended-state check.
The build keeps target features isolated and does not set a global AVX2
or x86-64-v3 target. The ARM scanner uses a NEON-targeted function and an
ordinary tail loop. SIMD endpoint searches and AVX-512 are unimplemented.

Legacy SSE-specific backends, AVX-only dispatch, scalar compatibility
dispatch, 32-bit x86 and ARMv7 are outside the support matrix. Ordinary
scalar arithmetic and remainder handling still serve supported processors.

The reference workstation is an Intel Core i7-12700, 20 logical processors,
approximately 32 GiB installed memory, and SSD storage. The minimum supported
installation is 4 GiB. Linux uses total and available memory and discoverable
cgroup v2 ancestor limits to choose an initial managed budget. Starting
values are roughly 1 GiB, 3 GiB, 7 GiB and half of installed memory at the
4, 8, 16 and larger GiB tiers. Other platforms currently use a 1 GiB default.
`--memory-limit` overrides the CLI estimate. It is a managed budget, not an
RSS guarantee. The CLI determines it once, subtracts aliases, and passes
the remainder to each command. Simultaneous inputs share the estimate with
their indexes, projected blocks, active sets, event arrays and retained
results. Per-query scratch space is reusable after output. Estimates allow
for typical vector slack. Reader buffers, allocator overhead, page cache,
thread stacks and dependency allocations can raise actual RSS further.

The sort command spills through `--tmp-dir` under pressure. Indexed text
processing that cannot fit its managed allocation returns an error.
`--buffer-size` controls initial I/O buffer sizing. The default is one worker.
Use `--threads` with a positive integer up to 256 to request concurrent
index construction by contig, endpoint and KINT queries, batch queries,
unsorted coverage, genome depth by contig and external sort run generation.
The decoder and final writer stay on the calling thread. The worker count
can be lower under memory pressure or when only a few contigs are present.
Sorted sweeps and commands without independent work stay sequential.

The Linux x86-64 test host exercised AVX2. The minimal configurations
type-checked for ARM64 macOS and Windows x86-64. They still require native
execution and full-feature validation in CI.

```sh
cargo build --release --locked
RUSTFLAGS="-C target-cpu=native" cargo build --release --locked
```

Use the first build for redistribution. The second can use extra instructions
from the local host and must stay on compatible computers.

## Managed memory diagnostics

Use --stats to emit byte counts on stderr. The shared pool releases a
reservation when its owner is dropped, including error paths. Reservations
cover header dictionaries, retained indexes and validation buffers, pair
matches, coverage histograms and events, ordered workers, sort chunks and
group storage. Existing stage-local limits also apply.

| Field | Meaning |
| --- | --- |
| memory_limit_bytes | Configured managed limit |
| memory_peak_reserved_bytes | Maximum simultaneous pool reservations |
| memory_index_bytes | Peak retained index, input and dictionary reservations |
| memory_active_bytes | Peak active records, groups and worker queues |
| memory_scratch_bytes | Peak temporary arrays, match maps, histograms and spill buffers |
| spill_bytes | Bytes written to temporary runs and ordered output spools, including merge passes |

Category peaks can occur at different times. Do not sum them to estimate
the overall peak. The counters measure reservations, not RSS. They exclude
allocations outside the pool, including fixed I/O buffers and legacy
stage-specific estimates. Use process measurements to compare actual RSS.

## Workflow reporting

Pass --stats-json instead of --stats for a version 1 JSON object on stderr.
The object reports the command, package version, success flag, SIMD backend,
requested threads, workers created, elapsed milliseconds, managed memory
counters and spill volume. Batch adds index_open_ms for snapshot loading
and batch_query_ms for manifest processing after its header. The quiet
option suppresses this report. Redirect stderr separately from result data.
Snakemake and Nextflow tasks should check the process exit status before
parsing the report. Early failures can return without a report, and
external decoders can emit their own diagnostics.
