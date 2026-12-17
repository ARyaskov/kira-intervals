#!/usr/bin/env python3
"""Run independent numerical and interval oracles through the public CLI."""

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import tempfile

from scientific_validation import digest, same


def named_numeric(rows, observed, tolerance=1e-12):
    """Compare complete row keys in order and a single finite numeric value."""
    actual = observed.decode().splitlines()
    if not rows or len(rows) != len(actual):
        raise ValueError(f"numeric row count mismatch: {len(actual)} != {len(rows)}")
    for (key, expected), line in zip(rows, actual, strict=True):
        observed_key, value = line.rsplit("\t", 1)
        if key != observed_key:
            raise ValueError(f"numeric key mismatch: {observed_key!r} != {key!r}")
        if expected is None:
            if value != ".":
                raise ValueError(f"numeric missing value mismatch at {key!r}: {value!r}")
        elif not math.isfinite(float(value)) or not math.isclose(
            float(value), float(expected), rel_tol=tolerance, abs_tol=4 * math.ulp(float(expected))
        ):
            raise ValueError(f"numeric mismatch at {key!r}: {value} != {expected}")


def regression_controls():
    expected = [("chr1\t0\t10", 0.5), ("chr1\t10\t20", 0.25)]
    good = b"chr1\t0\t10\t0.5\nchr1\t10\t20\t0.25\n"
    named_numeric(expected, good)
    for bad in (
        good.replace(b"0\t10", b"1\t10"),
        good.replace(b"0.5", b"NaN"),
        good.replace(b"0.5", b"0.25", 1),
        good.split(b"\n", 1)[0],
        b"",
    ):
        try:
            named_numeric(expected, bad)
        except ValueError:
            continue
        raise RuntimeError(f"numeric comparator accepted altered output: {bad!r}")
    try:
        named_numeric([("tiny", 3e-310)], b"tiny\t0\n")
    except ValueError:
        pass
    else:
        raise RuntimeError("numeric comparator accepted underflow")


class Suite:
    def __init__(self, directory, exe, report):
        self.directory = directory
        self.exe = exe
        self.report = report

    def run(self, *command):
        self.report["commands"].append(list(command))
        return subprocess.check_output(command, cwd=self.directory)

    def kira(self, *command):
        return self.run(str(self.exe), *command)

    def write(self, name, content):
        data = content.encode() if isinstance(content, str) else content
        (self.directory / name).write_bytes(data)
        self.report["sources"][name] = digest(data)

    def record(self, label, actual):
        self.report["passed"].append({
            "name": label, "rows": len(actual.splitlines()), "sha256": digest(actual)
        })

    def check(self, label, actual, expected):
        same(label, actual, expected)
        self.record(label, actual)

    def numeric(self, label, actual, expected):
        named_numeric(expected, actual)
        self.record(label, actual)


def closest_and_index(suite):
    rng = random.Random(778)
    a = [
        ("c", 2, 4, "q0"), ("c", 29, 31, "q1"), ("c", 31, 34, "q2"),
        ("c", 900, 910, "q3"), ("d", 10, 12, "q4"),
    ]
    b = [
        ("c", 1, 2, "left"), ("c", 4, 5, "right"), ("c", 4, 5, "repeat"),
        ("c", 28, 29, "touch"), ("c", 29, 33, "overlap"), ("d", 15, 17, "downstream"),
    ]
    for n in range(250):
        begin = rng.randrange(35, 850)
        b.append(("c", begin, begin + rng.randrange(1, 10), f"b{n}"))
    b.sort(key=lambda x: x[:3])

    def bed(row):
        return "\t".join(map(str, row))

    suite.write("a.bed", "".join(bed(row) + "\n" for row in a))
    suite.write("b.bed", "".join(bed(row) + "\n" for row in b))
    for mode, select in [
        ("all", lambda hits: hits), ("first", lambda hits: hits[:1]), ("last", lambda hits: hits[-1:]),
    ]:
        result = []
        for query in a:
            chrom, start, end, _ = query
            distances = [
                (max(left - end + 1, start - right + 1, 0), row)
                for row in b
                for c, left, right, _ in [row]
                if chrom == c
            ]
            minimum = min(d for d, _ in distances)
            for target in select([r for d, r in distances if d == minimum]):
                result.append(f"{bed(query)}\t{bed(target)}\t{minimum}\n")
        expected = "".join(result).encode()
        command = ("closest", "-a", "a.bed", "-b", "b.bed", "-d", "-t", mode)
        suite.check(f"closest {mode} vs direct distances", suite.kira(*command), expected)
        suite.check(f"BEDTools closest {mode} vs direct distances",
                    suite.run("bedtools", *command), expected)

    for flags, name in [((), "b.kint"), (("--sectioned",), "b.ksec")]:
        suite.kira("index", "-i", "b.bed", "--output", name, *flags)
        for chrom, start, end in [("c", 1, 5), ("c", 42, 99), ("d", 1, 99)]:
            result = suite.kira("query", "--index", name, "--region", f"{chrom}:{start}-{end}", *flags)
            want = "".join(bed(r) + "\n" for r in b if r[0] == chrom and r[1] < end and r[2] > start)
            suite.check(f"{name} {chrom}:{start}-{end} vs source intervals", result, want.encode())


def aggregates(suite):
    b = [(0, 5, 1e16), (0, 6, 1.0), (1, 6, -1e16), (7, 9, 3.5), (8, 9, 2.0)]
    a = [(0, 5), (5, 6), (7, 9), (10, 11)]
    suite.write("map-b.bed", "".join(f"c\t{x}\t{y}\t{v}\n" for x, y, v in b))
    suite.write("map-a.bed", "".join(f"c\t{x}\t{y}\n" for x, y in a))
    for name, calc in [("sum", math.fsum), ("mean", statistics.mean), ("median", statistics.median)]:
        want = []
        for start, end in a:
            hits = [v for x, y, v in b if x < end and y > start]
            want.append((f"c\t{start}\t{end}", calc(hits) if hits else None))
        result = suite.kira("map", "-a", "map-a.bed", "-b", "map-b.bed", "-c", "4", "-o", name)
        suite.numeric(f"map {name} vs Python", result, want)
    groups = {
        "cancellation": ["1e16", "1", "-1e16"],
        "huge": ["1e308", "1e308"],
        "subnormal": ["4e-310", "2e-310"],
        "signed": ["-21", "-16", "1", "4"],
    }
    suite.write("groups.tsv", "".join(f"{k}\t{v}\n" for k, vs in groups.items() for v in vs))
    with localcontext() as context:
        context.prec = 400
        results = [
            (k, sum((Decimal(v) for v in vs), Decimal(0)) / len(vs))
            for k, vs in groups.items()
        ]
    result = suite.kira("groupby", "-i", "groups.tsv", "-g", "1", "-c", "2", "-o", "mean")
    suite.numeric("groupby mean vs 400-digit Decimal", result, results)


def fragmented_alignments(suite):
    rows = [
        ("template1", 65, "c", 1), ("template1", 129, "c", 5),
        ("template2", 65, "c", 11), ("template2", 129, "c", 15),
        ("template3", 65, "c", 27), ("template4", 0, "c", 38),
        ("template5", 65, "d", 1), ("template5", 129, "d", 5),
    ]
    sam = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:50\n@SQ\tSN:d\tLN:50\n"
    sam += "".join(f"{q}\t{flag}\t{c}\t{p}\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n"
                   for q, flag, c, p in rows)
    suite.write("reads.sam", sam)
    suite.run("samtools", "view", "-o", "reads.bam", "reads.sam")
    suite.run("samtools", "index", "reads.bam")
    decoded = suite.run("samtools", "view", "reads.bam").decode().splitlines()
    templates = defaultdict(set)
    for row in decoded:
        name, flag, contig, position, _, cigar, *_ = row.split("\t")
        start = int(position) - 1
        if not cigar.endswith("M") or int(flag) & (256 | 2048):
            raise ValueError("invalid fragment fixture")
        templates[(contig, name)].update(range(start, start + int(cigar[:-1])))
    targets = [("c", 0, 20), ("c", 4, 5), ("c", 21, 24), ("c", 24, 34), ("d", 0, 20)]
    suite.write("targets.bed", "".join(f"{c}\t{a}\t{b}\n" for c, a, b in targets))
    want = "".join(
        f"{contig}\t{a}\t{b}\t{sum(bool(set(range(a, b)) & bases) for (c, _), bases in templates.items() if c == contig)}\n"
        for contig, a, b in targets
    ).encode()
    for order in ["arbitrary", "queryname", "external", "coordinate"]:
        result = suite.kira("multicov", "-bed", "targets.bed", "-bams", "reads.bam",
                            "--unit", "fragment", "--fragment-order", order)
        suite.check(f"{order} fragment counting vs Python template unions", result, want)

    # The first alignment covers the entire five-base target. The second
    # alignment shares one base. Native includes equality at the threshold.
    suite.write("boundary.bed", "c\t0\t5\n")
    command = ("multicov", "-bed", "boundary.bed", "-bams", "reads.bam", "-split", "-f", "1")
    compatibility = suite.run("bedtools", *command)
    suite.check("BEDTools split threshold fixture", compatibility, b"c\t0\t5\t0\n")
    suite.check("native split multicov inclusive threshold", suite.kira(*command), b"c\t0\t5\t1\n")
    suite.check("split multicov strict threshold on same input",
                suite.kira(*command, "--bedtools"), compatibility)

    positions = defaultdict(int)
    for row in decoded:
        _, _, contig, position, _, cigar, *_ = row.split("\t")
        begin = int(position) - 1
        for base in range(begin, begin + int(cigar[:-1])):
            positions[contig, base] += 1
    expected = "".join(f"{c}\t{pos}\t{positions[c, pos]}\n" for c, pos in sorted(positions)).encode()
    command = ("genomecov", "-ibam", "reads.bam", "-dz")
    suite.check("genomecov depth vs Python per base", suite.kira(*command), expected)
    suite.check("BEDTools genomecov depth vs Python per base", suite.run("bedtools", *command), expected)
    samtools = suite.run("samtools", "depth", "-g", "0x704", "reads.bam")
    zero_based = "".join(f"{c}\t{int(pos) - 1}\t{depth}\n"
                         for c, pos, depth in (row.split() for row in samtools.decode().splitlines()))
    suite.check("SAMtools depth vs Python per base", zero_based.encode(), expected)


def indexed_sequence(suite):
    sequence = "TAAGCAGTTTTACGCATAACACGTTCTACGAGTTAG"
    suite.write("sequence.fa", ">c\n" + "".join(sequence[i:i + 7] + "\n" for i in range(0, len(sequence), 7)))
    suite.run("samtools", "faidx", "sequence.fa")
    suite.write("slice.bed", "c\t6\t26\tq\t0\t-\n")
    expected = (sequence[6:26].translate(str.maketrans("ACGT", "TGCA"))[::-1] + "\n").encode()
    result = suite.kira("getfasta", "-fi", "sequence.fa", "-bed", "slice.bed", "-s")
    suite.check("FAI-backed reverse complement vs Python", result.split(b"\n", 1)[1], expected)
    ref = suite.run("samtools", "faidx", "-i", "-n", "0", "sequence.fa", "c:7-26")
    suite.check("SAMtools FAI reverse complement vs Python", ref.split(b"\n", 1)[1], expected)


def bigwig_signal(suite):
    for tool in ("bedGraphToBigWig", "bigWigToBedGraph"):
        suite.report["versions"][tool] = "sha256:" + digest(Path(shutil.which(tool)).read_bytes())
    graph = b"c\t0\t4\t2\nc\t5\t7\t-1\nc\t8\t10\t0\nc\t15\t20\t3.5\n"
    suite.write("signal.sizes", "c\t25\n")
    suite.write("signal.bg", graph)
    suite.run("bedGraphToBigWig", "signal.bg", "signal.sizes", "signal.bw")
    decoded = suite.run("bigWigToBedGraph", "signal.bw", "stdout")
    suite.check("UCSC full resolution signal values", decoded, graph)
    values = {}
    for line in decoded.decode().splitlines():
        chrom, start, end, value = line.split()
        for pos in range(int(start), int(end)):
            values[pos] = float(value)
    targets, expected = [], []
    for start in range(25):
        for end in range(start, 26):
            target = f"c\t{start}\t{end}"
            targets.append(target + "\n")
            seen = [values[i] for i in range(start, end) if i in values]
            integral = math.fsum(seen)
            expected.append((target, len(seen), integral, integral / len(seen) if seen else None,
                             integral / (end - start) if start < end else None))
    suite.write("targets.bed", "".join(targets))
    result = suite.kira("signal", "-a", "targets.bed", "-b", "signal.bw")
    for line, (target, covered, *summaries) in zip(result.decode().splitlines(), expected, strict=True):
        prefix, count, *actual = line.rsplit("\t", 4)
        if prefix != target or int(count) != covered:
            raise ValueError(f"BigWig target or breadth mismatch at {target}")
        for text, number in zip(actual, summaries, strict=True):
            if (text == ".") != (number is None) or (number is not None and float(text) != number):
                raise ValueError(f"BigWig signal mismatch at {target}: {text} != {number}")
    suite.record("native BigWig vs per-base integration of UCSC values", result)


def bin_order(suite):
    suite.write("bins-a.bed", "c\t0\t100000\nc\t100001\t100002\n")
    suite.write("bins-b.bed", "c\t0\t70000\tlong\nc\t16400\t16500\tother\n"
                "c\t41\t78\tlate\nc\t1\t34\tearly\n")
    suite.write("bins-c.bed", "c\t8\t18\textra\n")
    for mode in ("-wao", "-loj", "-wo"):
        command = ["intersect", "-a", "bins-a.bed", "-b", "bins-b.bed", "bins-c.bed", mode]
        suite.check(f"BEDTools schema and bin order {mode}", suite.kira(*command, "--bedtools-order"),
                    suite.run("bedtools", *command))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", nargs="?", type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--ucsc", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    regression_controls()
    if args.self_test:
        print("numeric comparator positive and negative controls passed")
        return
    if args.kira is None or args.report is None:
        parser.error("kira and --report are required")
    executable = args.kira.resolve()
    with executable.open("rb") as binary:
        sha256 = hashlib.file_digest(binary, "sha256").hexdigest()
    report = {"binary_sha256": sha256, "commands": [], "versions": {}, "sources": {}, "passed": []}
    try:
        with tempfile.TemporaryDirectory() as directory:
            suite = Suite(Path(directory), executable, report)
            for program in ["bedtools", "samtools"]:
                report["versions"][program] = suite.run(program, "--version").decode().splitlines()[0]
            closest_and_index(suite)
            aggregates(suite)
            fragmented_alignments(suite)
            indexed_sequence(suite)
            bin_order(suite)
            if args.ucsc:
                bigwig_signal(suite)
    except Exception as exc:
        report["failure"] = str(exc)
        raise
    finally:
        args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(len(report["passed"]), "extended independent checks passed")


if __name__ == "__main__":
    main()
