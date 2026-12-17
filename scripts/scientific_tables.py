#!/usr/bin/env python3
"""Check interval geometry and BED metadata in independent table consumers."""

import argparse
import importlib.metadata
import io
import json
from pathlib import Path
import subprocess
import tempfile

import bioframe
import pandas as pd
import pyranges


def check(binary, directory, genomicranges=False):
    expected = "c\t0\t3\t.\t0\t+\nc\t9\t15\t.\t0\t-\nd\t2\t5\t.\t0\t+\n"

    def convert(path, source, target):
        return subprocess.check_output([
            binary, "table", "-i", path, "--from", source, "--to", target,
            "--coordinates", "bed",
        ], cwd=directory)

    (directory / "source.bed").write_text(expected)
    report = {"versions": {package: importlib.metadata.version(package)
                           for package in ("bioframe", "pandas", "pyranges")}, "passed": []}
    for engine in ("bioframe", "pyranges"):
        data = pd.read_csv(io.BytesIO(convert("source.bed", "bed", engine)), sep="\t")
        if engine == "bioframe":
            if not bioframe.is_bedframe(data):
                raise RuntimeError("Bioframe rejected the projected interval table")
            native = data.loc[data["strand"] == "+"]
        else:
            ranges = pyranges.PyRanges(data)
            if not ranges.stranded:
                raise RuntimeError("PyRanges dropped stranded interval geometry")
            native = ranges["+"].df
        native[native.columns[::-1]].to_csv(directory / "selected.tsv", index=False, sep="\t")
        filtered = convert("selected.tsv", engine, "bed").decode().splitlines()
        if sorted(filtered) != [expected.splitlines()[i] for i in (0, 2)]:
            raise RuntimeError(f"{engine} did not preserve the selected interval geometry")
        report["passed"].append({"engine": engine, "rows": len(filtered)})
    report["passed"].extend(check_metadata(binary, directory, genomicranges))
    report["skipped"] = 0
    return report


def check_metadata(binary, directory, genomicranges):
    expected = [
        "c\t0\t12\talpha\t002\t+\t1\t10\t0\t2\t3,4,\t0,8,\t\tcase:comma,yes\t0007",
        "c\t14\t18\tbeta\t7\t-",
        "d\t2\t5\tgamma\t12\t+",
    ]
    (directory / "metadata.bed").write_text("\n".join(expected) + "\n")

    def convert(path, source, target, coords):
        return subprocess.check_output([
            binary, "table", "-i", path, "--from", source, "--to", target,
            "--coordinates", coords, "--schema", "bed-v1",
        ], cwd=directory)

    checks = []
    engines = ["bioframe", "pyranges"]
    if genomicranges:
        engines.append("genomicranges")
    for engine in engines:
        coords = "hts" if engine == "genomicranges" else "bed"
        exported = convert("metadata.bed", "bed", engine, coords)
        if engine == "genomicranges":
            (directory / "metadata.tsv").write_bytes(exported)
            version = subprocess.check_output(["Rscript", "-e", """
                suppressPackageStartupMessages(library(GenomicRanges))
                data <- read.delim("metadata.tsv", colClasses="character",
                                   na.strings=NULL, check.names=FALSE)
                gr <- makeGRangesFromDataFrame(data, keep.extra.columns=TRUE)
                selected <- as.data.frame(gr[strand(gr) == "+"])
                write.table(selected[, rev(seq_along(selected))], "metadata-selected.tsv",
                            sep="\t", quote=FALSE, row.names=FALSE)
                cat(as.character(packageVersion("GenomicRanges")))
            """], cwd=directory).decode()
        else:
            labels = ["start", "end"] if engine == "bioframe" else ["Start", "End"]
            # Ignore metadata strings when inferring column types.
            data = pd.read_csv(
                io.BytesIO(exported), sep="\t", keep_default_na=False, dtype=str,
            )
            data[labels] = data[labels].astype("int64")
            if engine == "bioframe":
                if not bioframe.is_bedframe(data):
                    raise RuntimeError("Bioframe rejected bed-v1 coordinates")
                native = data.loc[data["strand"] == "+"]
            else:
                ranges = pyranges.PyRanges(data)
                if not ranges.stranded:
                    raise RuntimeError("PyRanges dropped bed-v1 strand")
                native = ranges["+"].df
            native[native.columns[::-1]].to_csv(
                directory / "metadata-selected.tsv", index=False, sep="\t",
            )
            version = importlib.metadata.version(engine)
        restored = convert("metadata-selected.tsv", engine, "bed", coords).decode().splitlines()
        if restored != [expected[0], expected[2]]:
            raise RuntimeError(f"{engine} did not preserve selected bed-v1 geometry and metadata")
        checks.append({"engine": engine, "version": version, "schema": "bed-v1", "rows": len(restored)})
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", type=Path)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--genomicranges", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        report = check(args.kira.resolve(), Path(directory), args.genomicranges)
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"{len(report['passed'])} table interop checks passed")


if __name__ == "__main__":
    main()
