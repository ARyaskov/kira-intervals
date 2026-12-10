#!/usr/bin/env python3
"""Measure matched end-to-end CLI workloads against BEDTools on Linux."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile
import time


def dataset(path, count, profile, seed):
    rng = random.Random(seed)
    extent = max(1000, count * 15)
    with path.open("w", encoding="ascii", newline="\n") as output:
        for index in range(count):
            if profile == "nested":
                start, end = index, 2 * count - index + 1
            elif profile == "clustered":
                start = int(rng.randrange(10) * extent / 10) + rng.randrange(4000)
                end = start + rng.randrange(5, 150)
            elif profile == "power":
                start = rng.randrange(extent)
                end = start + int(min(100_000, 5 * rng.paretovariate(1.3)))
            else:
                start = rng.randrange(extent)
                end = start + rng.randrange(5, 90)
            output.write(f"chr{rng.randrange(1, 5)}\t{start}\t{end}\n")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sort_signature(path):
    """Check promised contig/start order, then hash the multiset of complete records."""
    with path.open("rb") as stream:
        rows = stream.readlines()
    previous = (b"", 0)
    for row in rows:
        contig, start, _ = row.split(b"\t", 2)
        key = (contig, int(start))
        if key < previous:
            raise RuntimeError("sort output contains an out-of-order record")
        previous = key
    checksum = hashlib.sha256()
    for row in sorted(rows):
        checksum.update(row)
    return checksum.hexdigest()

def measure(binary, command, directory, output):
    stats = directory / "time.txt"
    with output.open("wb") as stream:
        started = time.perf_counter()
        subprocess.run(
            ["/usr/bin/time", "-f", "%U %S %M", "-o", str(stats), binary, *command],
            stdout=stream, check=True, cwd=directory,
        )
        elapsed = time.perf_counter() - started
    user, system, rss = stats.read_text().split()
    return {"wall_seconds": elapsed, "user_seconds": float(user), "system_seconds": float(system), "peak_rss_kib": int(rss)}


def host():
    cpuinfo = Path("/proc/cpuinfo").read_text()
    key = next((line for line in cpuinfo.splitlines() if line.startswith("model name")), "")
    return {
        "cpu": key.partition(":")[2].strip() or platform.processor(),
        "system": platform.system(),
        "architecture": platform.machine(),
        "available_logical_cpus": len(os.sched_getaffinity(0)),
        "memory_kib": int(Path("/proc/meminfo").read_text().splitlines()[0].split()[1]),
        "simd": "avx2" if platform.machine() == "x86_64" else "neon",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", type=lambda value: str(Path(value).resolve()))
    parser.add_argument("bedtools", type=lambda value: str(Path(value).resolve()))
    parser.add_argument("--count", type=int, default=100_000)
    parser.add_argument("--queries", type=int, default=100_000)
    parser.add_argument("--profile", choices=("uniform", "clustered", "nested", "power"), default="uniform")
    parser.add_argument("--seed", type=int, default=717)
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if min(args.count, args.queries, args.runs) < 1:
        parser.error("count, queries, and runs must be positive")
    binaries = {"kira": args.kira, "bedtools": args.bedtools}
    versions = {name: subprocess.check_output([binary, "--version"], text=True).strip() for name, binary in binaries.items()}
    report = {
        "host": host(),
        "versions": versions,
        "workload": {"database_records": args.count, "query_records": args.queries, "profile": args.profile, "seed": args.seed},
        "threads": 1,
        "cases": {},
    }
    with tempfile.TemporaryDirectory(prefix="kira-benchmark-") as temp:
        directory = Path(temp)
        dataset(directory / "a.bed", args.queries, args.profile, args.seed)
        dataset(directory / "b.bed", args.count, args.profile, args.seed + 1)
        for letter in ("a", "b"):
            source = directory / f"{letter}.bed"
            with (directory / f"{letter}.sorted.bed").open("wb") as output:
                subprocess.run([args.bedtools, "sort", "-i", source], stdout=output, check=True)
        commands = {
            "intersect_count": "intersect -a a.bed -b b.bed -c",
            "intersect_sorted_count": "intersect -a a.sorted.bed -b b.sorted.bed -sorted -c",
            "coverage": "coverage -a a.bed -b b.bed",
            "sort": "sort -i b.bed",
        }
        for case, command in commands.items():
            records = {name: [] for name in binaries}
            command = command.split()
            checksums = {}
            signatures = {}
            for run in range(args.runs + 1):
                order = ("kira", "bedtools") if run % 2 == 0 else ("bedtools", "kira")
                for name in order:
                    output = directory / f"{name}.out"
                    sample = measure(binaries[name], command, directory, output)
                    checksum = digest(output)
                    if name in checksums and checksums[name] != checksum:
                        raise RuntimeError(f"{case}: unstable output from {name}")
                    checksums[name] = checksum
                    if run == 0:
                        signatures[name] = sort_signature(output) if case == "sort" else checksum
                    if run:
                        records[name].append(sample)
                if signatures["kira"] != signatures["bedtools"]:
                    raise RuntimeError(f"{case}: output differs from BEDTools")
            medians = {name: {metric: statistics.median(run[metric] for run in samples)
                              for metric in samples[0]} for name, samples in records.items()}
            report["cases"][case] = {"arguments": command, "stdout_sha256": checksums,
                                     "comparison": "contig/start order plus complete record multiset" if case == "sort" else "byte-for-byte",
                                     "comparison_sha256": signatures["kira"], "samples": records, "medians": medians}
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for case, evidence in report["cases"].items():
        print(case, json.dumps(evidence["medians"]))


if __name__ == "__main__":
    main()
