#!/usr/bin/env python3
"""Build a GFF3 benchmark fixture from a UCSC genePredExt table with the bin column."""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path
from urllib.parse import quote


def convert(source, output, contig, closed_components):
    groups = defaultdict(list)
    with gzip.open(source, "rt", encoding="utf-8") as rows:
        for line in rows:
            fields = line.rstrip("\n").split("\t")
            if fields[2] != contig:
                continue
            transcript, strand = fields[1], fields[3]
            start, end = map(int, fields[4:6])
            count = int(fields[8])
            starts = map(int, fields[9].rstrip(",").split(","))
            ends = map(int, fields[10].rstrip(",").split(","))
            exons = list(zip(starts, ends, strict=True))
            if count != len(exons) or any(not start <= a < b <= end for a, b in exons):
                raise ValueError(f"Invalid genePred exons for {transcript}")
            groups[(fields[12], strand)].append((start, end, transcript, exons))
    if not groups:
        raise ValueError(f"No transcript rows in {contig}")

    def write_feature(out, kind, start, end, strand, attributes):
        out.write(f"{contig}\tGENCODE\t{kind}\t{start + 1}\t{end}\t.\t{strand}\t.\t{attributes}\n")

    with open(output, "w", encoding="utf-8", newline="\n") as out:
        out.write("##gff-version 3\n")
        for (symbol, strand), transcripts in sorted(groups.items()):
            # UCSC's name2 is a label, so this benchmark groups by label and strand.
            gene = quote(f"{symbol}:{strand}", safe=":")
            start = min(t[0] for t in transcripts)
            end = max(t[1] for t in transcripts)
            write_feature(out, "gene", start, end, strand, f"ID=gene:{gene}")
            for start, end, transcript, exons in sorted(transcripts):
                transcript = quote(transcript, safe=":")
                write_feature(out, "mRNA", start, end, strand,
                              f"ID=transcript:{transcript};Parent=gene:{gene}")
                for a, b in exons:
                    write_feature(out, "exon", a, b, strand, f"Parent=transcript:{transcript}")
            if closed_components:
                out.write("###\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene_pred", type=Path)
    parser.add_argument("gff3", type=Path)
    parser.add_argument("--contig", default="chr22")
    parser.add_argument("--closed-components", action="store_true")
    args = parser.parse_args()
    convert(args.gene_pred, args.gff3, args.contig, args.closed_components)
