#!/usr/bin/env python3
"""Exercise the public CLI against independently computed reference observations."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import tempfile


def same(label, actual, expected):
    if not expected or actual != expected:
        diff = next((i for i, pair in enumerate(zip(actual, expected))
                     if pair[0] != pair[1]), min(len(actual), len(expected)))
        raise ValueError(f"{label}: mismatch at byte {diff}, observed "
                         f"{actual[diff:diff+80]!r}, expected {expected[diff:diff+80]!r}")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def suite(args, root):
    report = {"commands": [], "versions": {}, "passed": [], "sources": {}}

    def run(*cmd):
        report["commands"].append(list(cmd))
        return subprocess.check_output(cmd, cwd=root)

    def kira(*cmd):
        return run(str(args.kira), *cmd)

    def check(label, actual, expected):
        same(label, actual, expected)
        report["passed"].append({"name": label, "bytes": len(actual),
                                 "sha256": digest(actual)})

    def write(name, text):
        data = text.encode() if isinstance(text, str) else text
        (root / name).write_bytes(data)
        report["sources"][name] = {"sha256": digest(data)}

    for name in ["samtools", "bcftools", "tabix", "bedtools", "bgzip", "mosdepth"]:
        version = run(name, "--version").decode().splitlines()[0]
        report["versions"][name] = version
    rng = random.Random(4917)
    sets = []
    for name in ["a", "b"]:
        rows = []
        for i in range(250):
            start = rng.randrange(1000)
            rows.append((start, start + rng.randrange(1, 150)))
        rows.extend(rows[10:20])
        rows.sort()
        sets.append(rows)
        write(name + ".bed", "".join(f"c\t{x}\t{y}\n" for x, y in rows))
    counts = "".join(f"c\t{x}\t{y}\t{sum(l < y and r > x for l, r in sets[1])}\n"
                     for x, y in sets[0]).encode()
    pair = ["intersect", "-a", "a.bed", "-b", "b.bed"]
    for cmd in [pair + ["-c"], pair + ["-c", "-sorted"]]:
        check("brute-force " + " ".join(cmd), kira(*cmd), counts)
    pairs = [*pair, "-wo"]
    # Sort full rows, preserving multiplicities across equal starts.
    def ordered(data):
        return b"".join(sorted(data.splitlines(keepends=True)))

    check("BEDTools pairs and lengths", ordered(kira(*pairs)), ordered(run("bedtools", *pairs)))
    for name in ["a", "b"]:
        write(f"{name}.bed.gz", kira("convert", "-i", "a.bed", "--bgzf"))
        run("bgzip", "-t", f"{name}.bed.gz")
        run("tabix", *(["-C"] if name == "b" else []), "-p", "bed", f"{name}.bed.gz")
        expected = "".join(f"c\t{x}\t{y}\n" for x, y in sets[0] if x < 200 and y > 100).encode()
        for system, region in [("bed", "c:100-200"), ("hts", "c:101-200")]:
            check("Tabix " + name + system, kira("fetch", "-i", f"{name}.bed.gz",
                  "--coordinates", system, "--region", region), expected)
    write("large.bed", "c\t600000000\t600000001\n")
    write("large.bed.gz", kira("convert", "-i", "large.bed", "--bgzf"))
    run("tabix", "-C", "-p", "bed", "large.bed.gz")
    check("CSI beyond 512 MiB", kira("fetch", "-i", "large.bed.gz", "--coordinates",
          "bed", "--region", "c:600000000-600000001"), (root / "large.bed").read_bytes())
    vcf = ('##fileformat=VCFv4.5\n##contig=<ID=c,length=1000>\n'
           '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">\n'
           '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
           '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
           'c\t1\t.\tA\tG\t.\tPASS\t.\nc\t9\t.\tGAA\tG\t.\tPASS\t.\n'
           'c\t30\t.\tA\t<NON_REF>\t.\tPASS\tEND=49\n'
           'c\t100\t.\tA\t<DEL>\t.\tPASS\tSVLEN=20\n')
    write("v.vcf", vcf)
    run("bcftools", "view", "-Ob", "-o", "v.bcf", "v.vcf")
    run("bcftools", "index", "v.bcf")
    reference = run("bcftools", "query", "-f", r"%CHROM\t%POS0\t%END\n", "v.vcf")
    for path in ["v.vcf", "v.bcf"]:
        check("variant extents " + path, kira("convert", "-i", path), reference)
    check("BCF indexed", kira("fetch", "-i", "v.bcf", "--region", "c:100-100",
          "--coordinates", "hts"), (vcf.splitlines()[-1] + "\n").encode())

    write("ref.fa", ">c\n" + "".join("".join(rng.choices("ACGT", k=80)) + "\n"
                                    for _ in range(1200)))
    write("ref.fa.gz", run("bgzip", "-c", "ref.fa"))
    write("pos.bed", "c\t65400\t65680\tq\t0\t-\n")
    for path in ["ref.fa", "ref.fa.gz"]:
        run("samtools", "faidx", path)
        sequence = run("samtools", "faidx", "-i", "-n", "0", path, "c:65401-65680")
        check("FAI reverse " + path, kira("getfasta", "-fi", path, "-bed", "pos.bed",
              "-s").split(b"\n", 1)[1], sequence.split(b"\n", 1)[1])
    write("r.sam", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:96000\n"
          "r\t0\tc\t1\t60\t2M4N2M\t*\t0\t0\tACGT\tIIII\n"
          "s\t16\tc\t2\t40\t2M2D2M\t*\t0\t0\tACGT\tIIII\n"
          "d\t1024\tc\t3\t40\t1M\t*\t0\t0\tA\tI\n")
    write("regions.bed", "c\t0\t2\nc\t2\t4\nc\t5\t8\n")
    for ext in ["bam", "cram"]:
        path = "r." + ext
        run("samtools", "view", "-T", "ref.fa", "-o", path, "r.sam")
        run("samtools", "index", path)
        check("fetch " + ext, kira("fetch", "-i", path, "--reference", "ref.fa",
              "--coordinates", "bed", "--region", "c:0-1"),
              run("samtools", "view", "-T", "ref.fa", path, "c:1-1"))
        check("intersection " + ext, kira("intersect", "-a", "regions.bed", "-b", path,
              "--reference", "ref.fa", "-split", "-c"), b"c\t0\t2\t2\nc\t2\t4\t2\nc\t5\t8\t2\n")
        # SAMtools depth excludes deletions by default. Clear all default
        # flag exclusions to match genomecov, including the duplicate.
        depth = run("samtools", "depth", "-g", "0x704", "--reference", "ref.fa", path)
        nonzero = b"".join(f"{c}\t{int(pos)-1}\t{n}\n".encode()
                           for c, pos, n in (r.split() for r in depth.decode().splitlines()) if int(n))
        check("depth " + ext, kira("genomecov", "-sorted", "-ibam", path, "--reference",
              "ref.fa", "-dz", "-split"), nonzero)
        check("coverage " + ext, kira("coverage", "-sorted", "-a", "regions.bed", "-b", path,
              "--reference", "ref.fa", "-counts", "--exclude-duplicates", "-split"),
              b"c\t0\t2\t2\nc\t2\t4\t1\nc\t5\t8\t2\n")
    run("mosdepth", "-F", "0", "-t", "1", "depth", "r.bam")
    check("mosdepth", kira("genomecov", "-sorted", "-ibam", "r.bam", "-split", "-bga"),
          gzip.decompress((root / "depth.per-base.bed.gz").read_bytes()))
    write("sizes", "a\t10\nb\t4\n")
    write("exclude.bed", "b\t0\t1\n")
    write("draw.bed", "a\t0\t2\n" * 22000)
    for flags in [[], ["-chromFirst"]]:
        draws = kira("shuffle", "-i", "draw.bed", "-g", "sizes", "-excl", "exclude.bed",
                     "--seed", "12345", *flags)
        frequencies = {("a", i): 0 for i in range(9)} | {("b", i): 0 for i in range(1, 3)}
        for r in draws.decode().splitlines():
            c, x, y = r.split()
            if int(y) != int(x) + 2:
                raise ValueError("shuffle changed interval length")
            frequencies[c, int(x)] += 1
        if sum(frequencies.values()) != 22000:
            raise ValueError("shuffle lost rows")
        expected = {"a": 11000 / 9, "b": 5500} if flags else {"a": 2000, "b": 2000}
        chi = sum((n-expected[c])**2/expected[c] for (c, _), n in frequencies.items())
        if chi > 40:
            raise ValueError(f"shuffle distribution {flags}, chi-square {chi}")
        report["passed"].append({"name": "shuffle " + str(flags), "chi2_df10": chi})
    if args.ucsc:
        for name in ["bedToBigBed", "bedGraphToBigWig", "bigBedToBed", "bigWigToBedGraph"]:
            report["versions"][name] = "sha256:" + digest(Path(shutil.which(name)).read_bytes())
        write("tracks.sizes", "c\t96000\n")
        write("track.bedgraph", "c\t0\t2\t3\nc\t2\t7\t5\n")
        run("bedToBigBed", "-type=bed3", "regions.bed", "tracks.sizes", "t.bb")
        run("bedGraphToBigWig", "track.bedgraph", "tracks.sizes", "t.bw")
        for name, expected in [("t.bb", b"c\t0\t2\n"), ("t.bw", b"c\t0\t2\t3\n")]:
            check("UCSC " + name, kira("fetch", "-i", name, "--region", "c:0-2",
                  "--coordinates", "bed"), expected)
    if args.gencode:
        annotation = args.gencode.read_bytes()
        report["sources"]["annotation"] = dict(assembly="GRCh38", source=args.source,
                                                sha256=digest(annotation))
        exons = []
        transcripts = []
        for line in gzip.decompress(annotation).decode().splitlines():
            f = line.split("\t")
            if f[2] != "chr21":
                continue
            starts = f[9].rstrip(",").split(",")
            ends = f[10].rstrip(",").split(",")
            if len(starts) != len(ends) or len(starts) != int(f[8]):
                raise ValueError("invalid genePred exon lists")
            transcripts.append("\t".join([f[2], f[4], f[5], f[1], "0", f[3]]) + "\n")
            exons.extend("\t".join([f[2], x, y, f[1], "0", f[3]]) + "\n"
                         for x, y in zip(starts, ends))
        write("tx.bed", "".join(transcripts))
        write("ex.bed", "".join(exons))
        report["annotation_rows"] = [len(transcripts), len(exons)]
        code = """
suppressPackageStartupMessages(library(GenomicRanges))
read <- function(f) {
    d <- read.delim(f, header=FALSE)
    GRanges(d$V1, IRanges(d$V2 + 1, d$V3), strand=d$V6)
}
cat(as.character(packageVersion("GenomicRanges")), "\\n")
cat(countOverlaps(read("tx.bed"), read("ex.bed"), ignore.strand=FALSE), sep="\\n")
"""
        write("compare.R", code)
        reference = run("Rscript", "--vanilla", "compare.R").splitlines()
        report["versions"]["GenomicRanges"] = reference[0].decode().strip()
        expected = b"".join(row.encode().rstrip() + b"\t" + n + b"\n"
                            for row, n in zip(transcripts, reference[1:], strict=True))
        check("GRanges stranded transcript versus exon counts",
              kira("intersect", "-a", "tx.bed", "-b", "ex.bed", "-s", "-c"), expected)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", type=Path)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--ucsc", action="store_true")
    parser.add_argument("--gencode", type=Path)
    parser.add_argument("--source")
    args = parser.parse_args()
    args.kira = args.kira.resolve()
    if args.gencode and not args.source:
        parser.error("--gencode requires --source")
    # Negative controls guard the runner against empty or partial comparisons.
    same("control", b"c 1 2", b"c 1 2")
    for observed, expected in [(b"c 0 2", b"c 1 2"), (b"", b"")]:
        try:
            same("control", observed, expected)
        except ValueError:
            continue
        raise RuntimeError("comparison accepted a bad control")
    with tempfile.TemporaryDirectory() as directory:
        report = suite(args, Path(directory))
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(len(report["passed"]), "independent checks passed")


if __name__ == "__main__":
    main()
