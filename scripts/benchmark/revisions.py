#!/usr/bin/env python3
"""Compare release executables on identical inputs. Fail on any stdout mismatch."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import time


def fixtures(root):
    for name, offset in [("a", 0), ("b", 3)]:
        with (root / (name + ".bed")).open("w") as out:
            for i in range(8000):
                start = i * 20 + offset
                strand = "+" if i % 2 else "-"
                print("c", start, start + 7, i, 0, strand, sep="\t", file=out)
    with (root / "reads.bed").open("w") as out:
        for i in range(200000):
            print("c", i, i + 25, sep="\t", file=out)
    (root / "sizes").write_text("c\t200100\n")
    (root / "targets.bed").write_text("".join(
        f"c\t{i}\t{i+100}\n" for i in range(0, 200000, 100)))
    (root / "dense.bed").write_text("c\t0\t1000\tt\t0\t+\n" * 5000)
    (root / "query.bed").write_text("c\t0\t1000\n" * 1000)
    (root / "exons.bed").write_text(
        "c\t0\t1000\tt\t0\t+\t0\t1000\t0\t4\t5,6,7,8\t0,11,200,940\n" * 1000)
    (root / "mask.bed").write_text("".join(
        f"c\t{i}\t{i+1}\n" for i in range(0, 160000, 40)))
    (root / "ref.fa").write_bytes(b">c\n" + (b"ACGT" * 20 + b"\n") * 400000)
    (root / "ref.fa.fai").write_text("c\t32000000\t3\t80\t81\n")
    (root / "sparse.bed").write_text("c\t31999930\t32000000\nc\t5\t30\n")


def measure(executable, args, root):
    with tempfile.TemporaryFile() as out:
        start = time.perf_counter_ns()
        with subprocess.Popen([executable, *args], cwd=root, stdout=out) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode:
                raise RuntimeError(f"{args} exited with {child.returncode}")
        elapsed = (time.perf_counter_ns() - start) / 1e6
        if not out.tell():
            raise RuntimeError(f"{args} produced no output")
        out.seek(0)
        digest = hashlib.file_digest(out, "sha256").hexdigest()
    rss = usage.ru_maxrss / (1048576 if platform.system() == "Darwin" else 1024)
    return dict(ms=elapsed, peak_mib=rss, sha256=digest, arguments=args)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()
    cases = {
        "closest": "closest -a a.bed -b b.bed -k 5 -D b -io -s",
        "coverage": "coverage -a targets.bed -b reads.bed",
        "counts": "coverage -a targets.bed -b reads.bed -counts",
        "mean": "coverage -a targets.bed -b reads.bed -mean",
        "genomecov": "genomecov -i reads.bed -g sizes -bg",
        "blocks": "intersect -a query.bed -b exons.bed -c -split",
        "kint": "intersect -a query.bed --index dense.kint -c",
        "shuffle": "shuffle -i a.bed -g sizes -excl mask.bed -seed 17",
        "fasta": "getfasta -fi ref.fa -bed sparse.bed",
        "multiinter": "multiinter -i a.bed b.bed",
        "unionbedg": "unionbedg -i a.bed b.bed",
    }
    results = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        fixtures(root)
        for label, binary in [("before", args.before), ("after", args.after)]:
            exe = binary.resolve()
            subprocess.run([exe, "--version"], cwd=root, check=True, stdout=subprocess.DEVNULL)
            subprocess.run([exe, "index", "-i", "dense.bed", "--output", "dense.kint"],
                           cwd=root, check=True)
            for name, command in cases.items():
                argv = command.split()
                if label == "after" and argv[0] in ("coverage", "genomecov"):
                    argv.append("-sorted")
                row = results.setdefault(name, {})
                row[label] = measure(exe, argv, root)
                if label == "after":
                    old, new = row["before"], row["after"]
                    if old["sha256"] != new["sha256"]:
                        raise RuntimeError(f"stdout differs for {name}")
                    print(name, *(f"{r['ms']:.2f}ms {r['peak_mib']:.2f}MiB"
                                   for r in (old, new)), f"{old['ms']/new['ms']:.2f}x")
    args.report.write_text(json.dumps({"platform": platform.platform(),
                                       "results": results}, indent=2) + "\n")


if __name__ == "__main__":
    main()
