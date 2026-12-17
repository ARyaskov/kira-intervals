#!/usr/bin/env python3
"""Round-trip interval geometry and stranded selections through Bioframe and PyRanges."""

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


def check(binary, directory):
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
    report["skipped"] = 0
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira", type=Path)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        report = check(args.kira.resolve(), Path(directory))
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"{len(report['passed'])} table interop checks passed")


if __name__ == "__main__":
    main()
