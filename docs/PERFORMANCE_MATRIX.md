# Reproducible performance matrix

Build comparable release executables with identical compiler settings,
features and profile. Run the matrix on Linux or macOS with Python 3.11
or newer. The script generates synthetic fixtures and requires no reference
downloads or external bioinformatics programs.

    python3 scripts/benchmark/matrix.py AFTER --baseline BEFORE \
        --threads 4 --rows 10000 --seed 257 --report matrix.json

Choose one or more workloads with `--cases`. Omit `--baseline` to report
one binary. The row count upper bound is 10,000,000. Increase it as disk and
memory permit, particularly for BED12 and text payloads. Set the same
`--memory-limit` for both revisions if needed. The external sorting case
uses its own `--pressure-limit` of 2 MiB by default. Set `TMPDIR` to use a
scratch volume with enough space for the largest case, captured stdout,
index artifacts and spill runs. Cases are created and removed one at a
time.

| Case | Input shape and operation |
| --- | --- |
| sparse | Half of the windows have no hit. Run coverage counts, index build, fresh process inspect, a single regional query and many queries in one checked session. |
| dense | All features overlap every query. Use coverage counts and cap the query count at 2,048. |
| nested | One long target precedes many short ones in sorted coverage. |
| long-tail | Sparse long spans among short intervals in genome coverage. |
| duplicates | Repeated starts with distinct payloads in stable sort. |
| many-contigs | Spread records across up to 1,024 contigs for coverage counts. |
| single-contig | Use a single contig for coverage counts. |
| bed12-heavy | Eight separated blocks per BED12 feature in split intersect. |
| fragment-heavy | Two SAM mates per template in queryname order, counting each fragment once. |
| large-payload | Retain a 300-byte annotation alongside each numeric map input. |
| empty | Alternate zero-length features and query intervals. |
| memory-pressure | External sort under an explicit low memory limit. |

Each subprocess records wall time, user and system CPU time, peak RSS in
bytes, invocation arguments, throughput and SHA-256 of complete stdout.
A binary or repetition that changes stdout fails the workload. Index
construction records the artifact size and digest separately. It can
legitimately produce a different artifact between releases. When supported
by the binary, the runner records spill bytes, worker launches, peak
managed memory and stage timings. An unavailable metric is omitted.
Throughput uses input records for scans and query count for query phases.

Fresh process inspect includes index validation and report output. The
batch process opens and validates its index once, then evaluates the
manifest in the same process. Its wall time includes open and startup,
with additional query-phase timing when the binary reports it.
`--queries` controls the number of manifest rows. The harness does not
force cold OS disk caches. Building and hashing an index can warm the
file cache ahead of inspect.

The fixture for a case depends only on its name, seed and size settings.
Version execution order within each repetition is seeded and recorded.
The default is one repetition. With `--repetitions`, the report preserves
each observation and displays medians. It adds nearest-rank p95 after
20 observations. Very short runs include process startup and can be
sensitive to scheduling, caching and machine load. The report records
input and executable hashes to make separately collected measurements
comparable.

Run the harness regression tests with

    python3 -m unittest discover -s scripts/benchmark -p test_matrix.py
