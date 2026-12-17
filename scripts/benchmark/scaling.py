#!/usr/bin/env python3
"""Compare a baseline and five worker counts on identical, deterministic inputs."""
import argparse
import json
from pathlib import Path
import platform
import subprocess
import tempfile

from revisions import measure


def fixtures(root, count):
    with (root / "b.bed").open("w") as b, (root / "a.bed").open("w") as a, \
            (root / "jobs").open("w") as jobs, (root / "groups").open("w") as groups:
        print("kira-intervals-batch\t1", file=jobs)
        for i in range(count):
            c = f"c{i % 16:02}"
            pos = ((i // 16) * 997) % (count // 16) * 8
            print(c, pos, pos + 51, i, i % 23, "+", file=b, sep="\t")
            print(c, pos, pos + 79, sep="\t", file=a)
            print(i, "count", f"{c}:{pos}-{pos+79}", sep="\t", file=jobs)
            print("group", i % 23, sep="\t", file=groups)
    (root / "sizes").write_text("".join(f"c{i:02}\t{count+100}\n" for i in range(16)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--report", required=True, type=Path)
    args = parser.parse_args()
    count = 160000
    results = {}
    cases = {
        "stats": "stats -i b.bed",
        "groupby": "groupby -i groups -g 1 -c 2 -o count,sum,mean,min,max",
        "median": "groupby -i groups -g 1 -c 2 -o median",
        "map": "map -a a.bed -b b.bed -o sum",
        "endpoint": "intersect -a a.bed -b b.bed -c",
        "kint": "intersect -a a.bed --index db -c",
        "batch": "batch --index db --manifest jobs",
        "coverage": "coverage -a a.bed -b b.bed",
        "genomecov": "genomecov -i b.bed -g sizes -bg",
        "sort": "sort -i b.bed --algorithm external --memory-limit 16M",
    }
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        fixtures(root, count)
        for exe in (args.before.resolve(), args.after.resolve()):
            subprocess.run([exe, "--version"], check=True, stdout=subprocess.DEVNULL)
        subprocess.run([args.before.resolve(), "index", "-i", "b.bed", "--output", "db"],
                       check=True, cwd=root)
        for name, command in cases.items():
            baseline = measure(args.before.resolve(), command.split(), root)
            timings = {"baseline": baseline}
            parallel = name not in ("stats", "groupby", "median", "map")
            for n in ([1, 2, 4, 8, 16] if parallel else [1]):
                argv = command.split() + ["--threads", str(n)]
                row = measure(args.after.resolve(), argv, root)
                if row["sha256"] != baseline["sha256"]:
                    raise RuntimeError(f"output changed: {name}, {n} workers")
                timings[str(n)] = row
            results[name] = timings
            print(name, *(round(t["ms"], 1) for t in timings.values()), flush=True)
        if results["endpoint"]["1"]["sha256"] != results["kint"]["1"]["sha256"]:
            raise RuntimeError("endpoint and persistent counts differ")
    args.report.write_text(json.dumps(dict(platform=platform.platform(), rows=count,
                                           runs_per_setting=1, results=results), indent=2)+"\n")


if __name__ == "__main__":
    main()
