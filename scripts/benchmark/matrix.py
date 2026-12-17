#!/usr/bin/env python3
"""Measure deterministic interval workloads and compare complete CLI output."""
import argparse
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile
import threading
import time

import extended_fixtures


CASES = (
    "sparse", "dense", "nested", "long-tail", "duplicates", "many-contigs",
    "single-contig", "bed12-heavy", "fragment-heavy", "large-payload", "empty",
    "memory-pressure",
)


@dataclass(frozen=True)
class Phase:
    name: str
    args: tuple[str, ...]
    work_units: int
    output_file: str = ""

    def argv(self, index):
        return [index if arg == "@index" else arg for arg in self.args]


def write_row(out, *fields):
    print(*fields, sep="\t", file=out)


def fixture(root, case, count, queries, rng, pressure_limit):
    """Write one case at a time and return its ordered execution phases."""
    with (root / "a.bed").open("w") as a, (root / "b.bed").open("w") as b:
        if case == "fragment-heavy":
            with (root / "reads.sam").open("w") as sam:
                write_row(sam, "@SQ", "SN:c", f"LN:{12 * count}")
                for i in range(count):
                    name, pos = f"q{i:08}", 12 * i + 1
                    write_row(sam, name, 65, "c", pos, 60, "4M", "=", pos + 2, 6, "AAAA", "IIII")
                    write_row(sam, name, 129, "c", pos + 2, 60, "4M", "=", pos, -6, "TTTT", "IIII")
                    write_row(a, "c", pos - 1, pos + 5)
            return [Phase("multicov", ("multicov", "-bed", "a.bed", "-bams", "reads.sam",
                                       "--unit", "fragment", "--fragment-order", "queryname"),
                          count * 3)]
        if case == "long-tail":
            for i in range(count):
                start = i * 4
                end = start + (count if i % 997 == 0 else 1)
                write_row(a, "c", start, end)
            (root / "sizes").write_text(f"c\t{5 * count}\n")
            return [Phase("genomecov", ("genomecov", "-i", "a.bed", "-g", "sizes", "-bg"), count)]
        if case in ("duplicates", "memory-pressure"):
            distinct = 32 if case == "duplicates" else count
            for i in range(count):
                start = rng.randrange(distinct)
                write_row(a, "c", start, start + 1, f"row{i}")
            args = ("sort", "-i", "a.bed")
            if case == "memory-pressure":
                args += ("--algorithm", "external", "--memory-limit", pressure_limit,
                         "--tmp-dir", ".")
            return [Phase("sort", args, count)]
        if case == "nested":
            write_row(a, "c", 0, count, "outer")
        if case == "dense":
            for _ in range(count):
                write_row(b, "c", 0, 1000)
            targets = min(2048, count)
            for _ in range(targets):
                write_row(a, "c", 0, 1000)
            return [Phase("counts", ("coverage", "-a", "a.bed", "-b", "b.bed", "-counts"),
                          count + targets)]
        contigs = min(1024, max(2, count // 8)) if case == "many-contigs" else 1
        for i in range(count):
            contig = f"c{i % contigs}" if contigs > 1 else "c"
            if case == "nested":
                write_row(a, contig, i, i + 1, i)
                write_row(b, contig, i, i + 1)
            elif case == "bed12-heavy":
                pos = i * 64
                write_row(a, contig, pos + 2, pos + 30)
                write_row(b, contig, pos, pos + 64, f"tx{i}", 0, "+", pos, pos + 64, 0,
                          8, "4,4,4,4,4,4,4,4", "0,8,16,24,32,40,48,56")
            elif case == "large-payload":
                pos = i * 8
                write_row(a, contig, pos, pos + 4)
                write_row(b, contig, pos + 1, pos + 3, "annotation" * 30, i % 37)
            elif case == "empty":
                pos = i * 8
                write_row(a, contig, pos, pos + i % 2)
                write_row(b, contig, pos, pos + (i + 1) % 2)
            else:
                pos = i // contigs * 16
                offset = 1 if case != "sparse" or i % 2 == 0 else 8
                write_row(a, contig, pos, pos + 4)
                write_row(b, contig, pos + offset, pos + offset + 2)
    targets = ("-a", "a.bed", "-b", "b.bed")
    total = 2 * count
    if case == "nested":
        return [Phase("counts", ("coverage", *targets, "-counts", "-sorted"), total + 1)]
    if case == "bed12-heavy":
        return [Phase("split_count", ("intersect", *targets, "-c", "-split"), total)]
    if case == "large-payload":
        return [Phase("map", ("map", *targets, "-o", "sum"), total)]
    phases = [Phase("counts", ("coverage", *targets, "-counts"), total)]
    if case == "sparse":
        with (root / "queries").open("w") as manifest:
            write_row(manifest, "kira-intervals-batch", 1)
            for i in range(queries):
                start = 16 * rng.randrange(count)
                write_row(manifest, i, "count", f"c:{start}-{start + 4}")
        phases += [
            Phase("index_build", ("index", "-i", "b.bed", "--output", "@index"), count, "@index"),
            Phase("index_open", ("inspect", "--index", "@index"), count),
            Phase("one_query", ("query", "--index", "@index", "--region", "c:0-4"), 1),
            Phase("batch_queries", ("batch", "--index", "@index", "--manifest", "queries"), queries),
        ]
    return phases


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def diagnostics(text):
    fields = {}
    integers = ("workers_created", "spill_bytes", "memory_peak_reserved_bytes")
    stages = ("index_open_ms", "batch_query_ms")
    for token in text.split():
        key, _, value = token.partition("=")
        if key in integers:
            fields[key] = int(value)
        elif key in stages:
            fields[key] = float(value)
    return fields


def peak_process_tree(pid, done, result):
    """Sample process-tree RSS separately from the default timing path."""
    while not done.is_set():
        table = subprocess.check_output(["ps", "-A", "-o", "pid=,ppid=,rss="], text=True)
        children, rss = {}, {}
        for line in table.splitlines():
            process, parent, kilobytes = map(int, line.split())
            children.setdefault(parent, []).append(process)
            rss[process] = kilobytes * 1024
        active, total = [pid], 0
        while active:
            process = active.pop()
            total += rss.get(process, 0)
            active.extend(children.get(process, ()))
        result[0] = max(result[0], total)
        done.wait(0.01)


def measure(binary, phase, index, root, threads, memory_limit, tree_rss=False):
    args = phase.argv(index) + ["--stats", "--threads", str(threads)]
    if memory_limit and "--memory-limit" not in args:
        args += ["--memory-limit", memory_limit]
    with tempfile.TemporaryFile(dir=root) as out, tempfile.TemporaryFile(dir=root) as err:
        started = time.perf_counter_ns()
        with subprocess.Popen([binary, *args], cwd=root, stdout=out, stderr=err) as child:
            if tree_rss:
                done, peak = threading.Event(), [0]
                watcher = threading.Thread(target=peak_process_tree, args=(child.pid, done, peak))
                watcher.start()
            try:
                _, status, usage = os.wait4(child.pid, 0)
                child.returncode = os.waitstatus_to_exitcode(status)
            finally:
                if tree_rss:
                    done.set()
                    watcher.join()
        elapsed = (time.perf_counter_ns() - started) / 1e6
        err.seek(0)
        stderr = err.read().decode("utf-8", errors="replace")
        if child.returncode:
            raise RuntimeError(f"{binary} {args} exited with {child.returncode}\n{stderr}")
        size = os.fstat(out.fileno()).st_size
        if not size and not phase.output_file:
            raise RuntimeError(f"{binary} {args} unexpectedly produced empty stdout")
        out.seek(0)
        result = {
            "command": args, "wall_ms": elapsed,
            "cpu_user_ms": 1000 * usage.ru_utime, "cpu_system_ms": 1000 * usage.ru_stime,
            "peak_rss_bytes": usage.ru_maxrss * (1 if platform.system() == "Darwin" else 1024),
            "work_units_per_second": phase.work_units * 1000 / elapsed,
            "stdout_bytes": size, "stdout_sha256": hashlib.file_digest(out, "sha256").hexdigest(),
            **diagnostics(stderr),
        }
        if tree_rss:
            result["sampled_tree_rss_bytes"] = peak[0]
    if phase.output_file:
        artifact = root / (index if phase.output_file == "@index" else phase.output_file)
        result["artifact_bytes"] = artifact.stat().st_size
        if not result["artifact_bytes"]:
            raise RuntimeError(f"empty build artifact from {binary} {args}")
        result["artifact_sha256"] = digest(artifact)
    return result


def summarize(samples):
    result = {}
    for metric in ("wall_ms", "cpu_user_ms", "cpu_system_ms", "peak_rss_bytes", "sampled_tree_rss_bytes",
                   "work_units_per_second", "spill_bytes", "workers_created",
                   "memory_peak_reserved_bytes", "index_open_ms", "batch_query_ms"):
        values = sorted(sample[metric] for sample in samples if metric in sample)
        if not values:
            continue
        summary = {"count": len(values), "median": statistics.median(values)}
        if len(values) >= 20:
            summary["p95"] = values[math.ceil(0.95 * len(values)) - 1]
        result[metric] = summary
    return result


def check_outputs(case, phase, results):
    fingerprints = {
        (sample["stdout_bytes"], sample["stdout_sha256"])
        for samples in results.values() for sample in samples
    }
    if len(fingerprints) != 1:
        raise RuntimeError(f"{case}/{phase} stdout differs across binaries or repetitions")


def bootstrap_change(samples, rng):
    """Paired bootstrap interval for the change in median process wall time."""
    if len(samples) != 2:
        return None
    before, after = (samples[key] for key in ("baseline", "candidate"))
    if len(before) < 20:
        return None
    draws = []
    for _ in range(1000):
        indices = rng.choices(range(len(before)), k=len(before))
        old = statistics.median(before[i]["wall_ms"] for i in indices)
        new = statistics.median(after[i]["wall_ms"] for i in indices)
        draws.append(100 * (new / old - 1))
    draws.sort()
    return {"samples": len(draws), "lower_pct": draws[24], "upper_pct": draws[974]}


def validate_index(binary, root, phase, index):
    """Check source fingerprint, structural validity and all named query results."""
    flags = ("--sectioned",) if "--sectioned" in phase.args else ()
    source = phase.args[phase.args.index("-i") + 1]
    subprocess.check_output(
        [binary, "inspect", "--verify-source", source, "--index", index, *flags], cwd=root
    )
    # Index fixtures are sorted BED. Generate the expected output per contig
    # from the original nonempty source rows without opening the artifact.
    expected = {}
    with (root / source).open("rb") as bed:
        for line in bed:
            contig, start, end, *_ = line.rstrip(b"\n").split(b"\t")
            if start != end:
                name = contig.decode()
                if name not in expected:
                    expected[name] = hashlib.sha256()
                expected[name].update(line)
    observed = {}
    for contig, wanted in expected.items():
        with tempfile.TemporaryFile(dir=root) as output:
            subprocess.run(
                [binary, "query", "--index", index, "--region", f"{contig}:0-18446744073709551615", *flags],
                cwd=root, stdout=output, check=True,
            )
            output.seek(0)
            actual = hashlib.file_digest(output, "sha256").hexdigest()
        if actual != wanted.hexdigest():
            raise RuntimeError(f"index artifact returned incorrect geometry or payloads for {contig}")
        observed[contig] = actual
    return observed


def run_case(root, case, opts, binaries):
    data_rng = random.Random(f"{opts.seed}:{case}:fixture")
    schedule_rng = random.Random(f"{opts.seed}:{case}:schedule")
    if case in CASES:
        phases = fixture(root, case, opts.rows, opts.queries, data_rng, opts.pressure_limit)
    else:
        phases = extended_fixtures.fixture(root, case, opts.rows, opts.queries, data_rng,
                                           Phase, write_row, opts.annotation, opts.new_paths)
    fixtures = sorted(path for path in root.iterdir() if path.is_file())
    results = {}
    for phase in phases:
        runs = {key: [] for key in binaries}
        execution_order = []
        for _ in range(opts.repetitions):
            order = list(binaries)
            schedule_rng.shuffle(order)
            execution_order.append(order)
            for key in order:
                index = f"{key}.kint"
                # Build repetitions overwrite the same logical index. Remove the
                # previous artifact outside the measured command.
                if phase.output_file:
                    (root / index).unlink(missing_ok=True)
                runs[key].append(measure(binaries[key], phase, index, root,
                                         opts.threads, opts.memory_limit))
        check_outputs(case, phase.name, runs)
        evidence = {}
        if phase.output_file:
            for key, binary in binaries.items():
                index = f"{key}.kint"
                if len({sample["artifact_sha256"] for sample in runs[key]}) != 1:
                    raise RuntimeError(f"{case}/{phase.name} generated nondeterministic index bytes")
                evidence[key] = validate_index(binary, root, phase, index)
        if opts.tree_rss and not phase.output_file:
            # An additional sample keeps overhead from process-tree polling
            # outside all baseline and candidate timings.
            evidence["sampled_tree_rss"] = {
                key: measure(binary, phase, f"{key}.kint", root, opts.threads,
                             opts.memory_limit, tree_rss=True)["sampled_tree_rss_bytes"]
                for key, binary in binaries.items()
            }
        results[phase.name] = {
            "validation": evidence,
            "bootstrap_median_change": bootstrap_change(runs, random.Random(f"{opts.seed}:{case}:{phase.name}")),
            "work_units": phase.work_units, "execution_order": execution_order, "samples": runs,
            "summary": {key: summarize(samples) for key, samples in runs.items()},
        }
        print(case, phase.name,
              " / ".join(f'{key} {summarize(samples)["wall_ms"]["median"]:.2f} ms'
                         for key, samples in runs.items()), flush=True)
    return {
        "inputs": {p.name: {"bytes": p.stat().st_size, "sha256": digest(p)} for p in fixtures},
        "phases": results,
    }


def regressions(report, threshold, floor_ms):
    """Require both a practically important delay and a paired confidence bound."""
    failures = []
    for case, workload in report["cases"].items():
        for name, phase in workload["phases"].items():
            interval = phase["bootstrap_median_change"]
            if not interval:
                raise ValueError("regression checks need at least 20 paired samples")
            before, after = (phase["summary"][key]["wall_ms"]["median"]
                             for key in ("baseline", "candidate"))
            lower = interval["lower_pct"]
            if not all(math.isfinite(x) for x in (before, after, lower)) or before <= 0:
                raise ValueError(f"invalid measurements for {case}/{name}")
            if lower > threshold and after - before >= floor_ms:
                failures.append(f"{case}/{name}: {before:.3f} -> {after:.3f} ms "
                                f"(lower confidence bound {lower:.1f}%)")
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--rows", type=int, default=10_000)
    parser.add_argument("--queries", type=int, default=256)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repetitions", type=int, default=1)
    parser.add_argument("--seed", type=int, default=257)
    parser.add_argument("--memory-limit")
    parser.add_argument("--pressure-limit", default="2M")
    parser.add_argument("--cases", nargs="+", choices=CASES + extended_fixtures.CASES)
    parser.add_argument("--annotation", type=lambda path: Path(path).resolve())
    parser.add_argument("--new-paths", action="store_true",
                        help="include sectioned batch and bounded build when both executables support them")
    parser.add_argument("--tree-rss", action="store_true",
                        help="sample RSS for the process and descendants in an additional execution")
    parser.add_argument("--fail-regression-pct", type=float)
    parser.add_argument("--regression-floor-ms", type=float, default=1.0)
    opts = parser.parse_args()
    if opts.fail_regression_pct is not None and (
        not opts.baseline or opts.repetitions < 20 or
        not all(math.isfinite(v) and v >= 0 for v in
                (opts.fail_regression_pct, opts.regression_floor_ms))
    ):
        parser.error("regression checks require --baseline, 20 pairs and nonnegative finite thresholds")
    if not (1 <= opts.rows <= 10_000_000 and opts.queries > 0 and opts.repetitions > 0
            and 1 <= opts.threads <= 256):
        parser.error("rows must be 1 to 10000000, threads 1 to 256, and queries and repetitions positive")
    if platform.system() not in ("Linux", "Darwin"):
        parser.error("process measurements require Linux or macOS")
    if "annotation" in (opts.cases or ()) and not (opts.annotation and opts.annotation.is_file()):
        parser.error("--cases annotation requires a real GTF/GFF3 via --annotation")
    rng = random.Random(opts.seed)
    binaries = {"candidate": opts.executable.resolve()}
    if opts.baseline:
        binaries["baseline"] = opts.baseline.resolve()
    report = {
        "revision": os.environ.get("GITHUB_SHA"), "baseline_revision": os.environ.get("KIRA_BASELINE_SHA"),
        "platform": platform.platform(), "python": platform.python_version(),
        "cpu_count": os.cpu_count(), "seed": opts.seed, "rows": opts.rows, "threads": opts.threads,
        "queries": opts.queries, "repetitions": opts.repetitions,
        "memory_limit": opts.memory_limit, "pressure_limit": opts.pressure_limit,
        "binaries": {
            k: {
                "path": str(v), "sha256": digest(v),
                "version": subprocess.check_output([v, "--version"], text=True).strip(),
            } for k, v in binaries.items()
        },
        "cases": {},
    }
    cases = list(dict.fromkeys(opts.cases or CASES))
    rng.shuffle(cases)
    for case in cases:
        with tempfile.TemporaryDirectory(prefix="kira-intervals-matrix-") as tmp:
            report["cases"][case] = run_case(Path(tmp), case, opts, binaries)
    failures = []
    if opts.fail_regression_pct is not None:
        failures = regressions(report, opts.fail_regression_pct, opts.regression_floor_ms)
        report["regression_gate"] = {"lower_pct": opts.fail_regression_pct,
                                     "floor_ms": opts.regression_floor_ms, "failures": failures}
    opts.report.write_text(json.dumps(report, indent=2) + "\n")
    if failures:
        raise SystemExit("Performance regression:\n" + "\n".join(failures))


if __name__ == "__main__":
    main()
