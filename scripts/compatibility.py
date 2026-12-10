#!/usr/bin/env python3
"""Run a pinned, byte-for-byte BEDTools compatibility inventory."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile


def run(binary, arguments, directory, data=None):
    return subprocess.run([binary, *arguments], cwd=directory, input=data, capture_output=True, check=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", type=lambda value: str(Path(value).resolve()))
    parser.add_argument("bedtools", type=lambda value: str(Path(value).resolve()))
    parser.add_argument("--report", type=Path)
    parser.add_argument("--alignment", action="store_true", help="exercise the optional BAM adapter")
    args = parser.parse_args()
    version = subprocess.check_output([args.bedtools, "--version"], text=True).strip()
    if version not in ("bedtools v2.31.1", "bedtools v2.31.1-zip-src"):
        parser.error(f"expected BEDTools v2.31.1, got {version!r}")

    a = b"chr1\t4\t12\ta1\t20\t+\nchr1\t18\t22\ta2\t10\t-\nchr2\t4\t8\ta3\t5\t+\n"
    fixtures = {
        "a.bed": a,
        "b.bed": b"chr1\t0\t6\tb1\t4\t+\nchr1\t7\t10\tb2\t6\t-\nchr1\t21\t23\tb3\t7\t-\n",
        "c.bed": b"chr1\t11\t15\tc1\t3\t+\n",
        "merge.bed": b"chr1\t0\t3\nchr1\t2\t4\nchr1\t4\t6\nchr1\t10\t12\n",
        "unsorted.bed": b"chr2\t2\t4\nchr1\t7\t9\nchr1\t1\t2\n",
        "genome": b"chr1\t30\nchr2\t15\n",
        "groups.tsv": b"A\t1\nA\t2\nB\t5\n",
        "expand.tsv": b"a\tx,y\t1,2\nb\tz\t3\n",
        "c.bedgraph": b"chr1\t0\t4\t7\nchr1\t6\t8\t5\n",
        "d.bedgraph": b"chr1\t2\t6\t3\n",
        "ref.fa": b">chr1\nAACCGGTTAACCGGTTAACCGGTTAACCGG\n>chr2\nACGTACGTACGTACG\n",
        "spliced.bed": b"chr1\t2\t12\tx\t0\t+\t2\t12\t0\t2\t2,2\t0,8\n",
        "block_hits.bed": b"chr1\t3\t4\nchr1\t6\t8\nchr1\t11\t12\n",
        "with-header.bed": b"# intervals\n" + a,
        "nearest-a.bed": b"chr1\t10\t12\ta\t0\t-\n",
        "nearest-b.bed": b"chr1\t5\t10\tleft\t0\t+\nchr1\t12\t15\tright\t0\t+\n",
        "nearest-c.bed": b"chr1\t2\t9\tleft2\t0\t-\n",
    }
    pairs = "-a a.bed -b b.bed"
    cases = [
        f"intersect {pairs} {mode}" for mode in (
            "", "-wa", "-wb", "-wa -wb", "-wo", "-wao", "-loj", "-u", "-v", "-c",
            "-C", "-f 0.5", "-F 0.7", "-f 0.2 -r", "-f 0.7 -F 0.5 -e",
            "-s -wa -wb", "-S -wo", "-sorted -wa -wb",
        )
    ]
    cases += [
        "intersect -a a.bed -b b.bed c.bed -wa -wb -names first second",
        "intersect -a a.bed -b b.bed c.bed -wa -wb -filenames",
        "intersect -a a.bed -b b.bed c.bed -C -names first second",
        "intersect -a with-header.bed -b b.bed -header -wa",
        "intersect -a spliced.bed -b block_hits.bed -split -wa -wb",
        "intersect -a stdin -b b.bed -sorted -c",
        "sort -i unsorted.bed",
        "sort -i unsorted.bed -g genome",
        "merge -i merge.bed",
        "merge -i merge.bed -d 4",
        "cluster -i merge.bed",
        "complement -i merge.bed -g genome",
        f"subtract {pairs}",
        f"subtract {pairs} -A",
        f"closest {pairs} -d",
        f"closest {pairs} -io -d",
        "closest -a nearest-a.bed -b nearest-b.bed -D ref",
        "closest -a nearest-a.bed -b nearest-b.bed -D a",
        "closest -a nearest-a.bed -b nearest-b.bed -D b -iu",
        "closest -a nearest-a.bed -b nearest-b.bed -k 2 -d",
        "closest -a nearest-a.bed -b nearest-b.bed nearest-c.bed -mdb all -D ref",
        "intersect -a a.bed -b b.bed -sorted -g genome -c",
        f"window {pairs} -w 1",
        f"window {pairs} -l 2 -r 2 -c",
        f"coverage {pairs}",
        f"coverage {pairs} -counts",
        f"coverage {pairs} -mean",
        f"coverage {pairs} -d",
        f"coverage {pairs} -hist",
        "genomecov -i b.bed -g genome -bg",
        "genomecov -i b.bed -g genome -bga",
        "genomecov -i b.bed -g genome -dz",
        "genomecov -i b.bed -g genome",
        f"map {pairs} -c 5 -o sum",
        f"map {pairs} -c 5 -o median",
        f"jaccard {pairs}",
        "multiinter -i b.bed c.bed -header -names left right",
        "unionbedg -i c.bedgraph d.bedgraph -header -names left right",
        "slop -i a.bed -g genome -b 2",
        "flank -i a.bed -g genome -l 2 -r 1 -s",
        "shift -i a.bed -g genome -s 1",
        "makewindows -g genome -w 10",
        "groupby -i groups.tsv -g 1 -c 2 -o sum",
        "expand -i expand.tsv -c 2,3",
        "getfasta -fi ref.fa -bed a.bed -name -s",
        "getfasta -fi ref.fa -bed spliced.bed -split -tab",
        "nuc -fi ref.fa -bed a.bed",
    ]

    if args.alignment:
        cases += [
            "bamtobed -i reference.bam",
            "bamtobed -i reference.bam -bed12",
            "genomecov -ibam reference.bam -bg -split",
            "coverage -a a.bed -b reference.bam",
        ]

    results = []
    with tempfile.TemporaryDirectory(prefix="kira-compat-") as directory:
        for name, payload in fixtures.items():
            Path(directory, name).write_bytes(payload)
        if args.alignment:
            fixture = run(args.bedtools, "bedtobam -i spliced.bed -g genome -bed12".split(), directory)
            if fixture.returncode:
                raise RuntimeError(f"BEDTools failed to create BAM fixture: {fixture.stderr.decode(errors='replace')}")
            Path(directory, "reference.bam").write_bytes(fixture.stdout)
        for case in cases:
            argv = case.split()
            data = a if "stdin" in argv else None
            reference = run(args.bedtools, argv, directory, data)
            actual = run(args.kira, argv, directory, data)
            passed = reference.returncode == actual.returncode == 0 and reference.stdout == actual.stdout
            result = {"arguments": argv, "result": "pass" if passed else "fail"}
            if not passed:
                for label, process in (("bedtools", reference), ("kira", actual)):
                    result[label] = {
                        "exit": process.returncode,
                        "stdout": process.stdout.decode(errors="replace"),
                        "stderr": process.stderr.decode(errors="replace"),
                    }
                print(json.dumps(result))
            results.append(result)
    passed = sum(case["result"] == "pass" for case in results)
    report = {"bedtools_version": version, "comparisons": len(results), "passed": passed, "cases": results}
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{passed}/{len(results)} byte-for-byte comparisons passed against {version}")
    return int(passed != len(results))


if __name__ == "__main__":
    raise SystemExit(main())
