#!/usr/bin/env python3
"""Render comparative benchmark evidence as a Markdown table."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    evidence = json.loads(args.result.read_text(encoding="utf-8"))
    workload = evidence["workload"]
    version = evidence["versions"]["bedtools"].removeprefix("bedtools ")
    host = evidence["host"]
    print("| Operation | Dataset | Competitor | Version | Competitor s | KIRA s | Speedup | Competitor KiB | KIRA KiB | RSS ratio | Threads | CPU | SIMD | Verification |")
    print("|" + " --- |" * 14)
    for name, case in evidence["cases"].items():
        dataset = f"{workload['profile']}, {workload['database_records']:,} B"
        if name != "sort":
            dataset += f", {workload['query_records']:,} A"
        competitor = case["medians"]["bedtools"]
        kira = case["medians"]["kira"]
        print(
            f"| {name.replace('_', ' ')} | {dataset} | BEDTools | {version} | "
            f"{competitor['wall_seconds']:.4f} | {kira['wall_seconds']:.4f} | "
            f"{competitor['wall_seconds'] / kira['wall_seconds']:.2f}x | "
            f"{competitor['peak_rss_kib']:,} | {kira['peak_rss_kib']:,} | "
            f"{competitor['peak_rss_kib'] / kira['peak_rss_kib']:.2f}x | "
            f"{evidence['threads']} | {host['cpu']} | {host['simd'].upper()} | {case['comparison']} |"
        )


if __name__ == "__main__":
    main()
