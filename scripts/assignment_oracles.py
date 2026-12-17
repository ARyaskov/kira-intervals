"""Compare matched, unstranded feature assignments on independently named targets."""
import argparse
import subprocess
import tempfile
from pathlib import Path


def check(observed, expected, tool):
    if observed != expected:
        raise ValueError(f"{tool}: {observed!r} differs from {expected!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(*args):
            return subprocess.check_output(args, cwd=root, text=True)

        (root / "targets.bed").write_text("c\t0\t6\ta\nc\t10\t16\tb\n")
        (root / "genes.gtf").write_text(
            'c\tref\texon\t1\t6\t.\t+\t.\tgene_id "a"; transcript_id "ta";\n'
            'c\tref\texon\t11\t16\t.\t+\t.\tgene_id "b"; transcript_id "tb";\n'
        )
        header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:30\n"
        for multiple in (False, True):
            reads = [("p", 0, 1, 1, 1), ("q", 0, 4, 1, 1), ("r", 0, 12, 1, 1),
                     ("s", 0, 20, 1, 1)]
            if multiple:
                reads.extend([("t", 0, 2, 2, 1), ("t", 256, 11, 2, 2)])
            (root / "reads.sam").write_text(header + "".join(
                f"{name}\t{flag}\tc\t{start}\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:{nh}\tHI:i:{hi}\n"
                for name, flag, start, nh, hi in reads))
            expected = {"a": 2.5, "b": 1.5} if multiple else {"a": 2, "b": 1}
            kt = run(opts.executable.resolve(), "multicov", "-bed", "targets.bed",
                     "-bams", "reads.sam", "--unit", "fragment", "--fragment-scope",
                     "template", "--multimapping", "loci")
            check({line.split("\t")[3]: float(line.split("\t")[-1])
                   for line in kt.splitlines()}, expected, "multicov")
            run("featureCounts", "-s", "0", "-a", "genes.gtf", "-o", "fc.tsv",
                *(["-M", "--fraction"] if multiple else []), "reads.sam")
            rows = (root / "fc.tsv").read_text().splitlines()[2:]
            check({line.split("\t")[0]: float(line.split("\t")[-1])
                   for line in rows}, expected, "featureCounts")
            # HTSeq divides over overlapping features at each reported locus.
            # It does not divide by NH in this mode. Use alignment-level weights.
            per_alignment = {"a": 3, "b": 2} if multiple else expected
            ka = run(opts.executable.resolve(), "multicov", "-bed", "targets.bed",
                     "-bams", "reads.sam", "--assignment", "fractional")
            check({line.split("\t")[3]: float(line.split("\t")[-1])
                   for line in ka.splitlines()}, per_alignment, "alignment-level multicov")
            ht = run("htseq-count", "-f", "sam", "-s", "no", "-a", "0",
                     "--nonunique", "fraction" if multiple else "none",
                     "--secondary-alignments", "score", "reads.sam", "genes.gtf")
            check({name: float(value) for name, value in
                   (line.split("\t") for line in ht.splitlines()) if not name.startswith("__")},
                  per_alignment, "htseq-count")
            print("featureCounts / loci", expected, "HTSeq / alignments", per_alignment)


if __name__ == "__main__":
    main()
