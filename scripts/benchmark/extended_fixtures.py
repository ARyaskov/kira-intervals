"""Additional workloads with explicit input or external fixture requirements."""

import shutil
import subprocess


CASES = (
    "dense-sorted", "annotation", "hts-alignment", "hts-variants",
    "bigwig", "sectioned-index", "many-inputs", "parallel-skew",
)


def fixture(root, case, count, queries, rng, phase, row, annotation=None, new_paths=False):
    def build(*cmd):
        subprocess.run(cmd, cwd=root, check=True, capture_output=True)

    def phase_counts(name, *args, units=None):
        return phase(name, args, count if units is None else units)

    flags = ("-a", "a.bed", "-b", "b.bed")
    if case == "annotation":
        if annotation is None:
            raise ValueError("--annotation is required for the annotation workload")
        shutil.copyfile(annotation, root / annotation.name)
        return [phase_counts("gene_union", "transcripts", "-i", annotation.name, "--model", "gene",
                             units=annotation.stat().st_size)]

    if case == "sectioned-index":
        with (root / "b.bed").open("w") as b:
            for chrom, rows in (("a", count), ("b", 32), ("c", 32)):
                for i in range(rows):
                    row(b, chrom, i * 16, i * 16 + (1000 if i % 17 == 0 else 4), i)
        with (root / "queries").open("w") as manifest:
            row(manifest, "kira-intervals-batch", 1)
            for i in range(queries):
                chrom = rng.choice(("a", "a", "b", "c"))
                pos = 16 * rng.randrange(count if chrom == "a" else 32)
                row(manifest, i, "query", f"{chrom}:{pos}-{pos + 4}")
        phases = [
            phase("build", ("index", "-i", "b.bed", "--output", "@index", "--sectioned"),
                  count + 64, "@index"),
            phase_counts("open_and_validate", "inspect", "--index", "@index", "--sectioned"),
            phase_counts("one_section_query", "query", "--index", "@index", "--sectioned",
                         "--region", "b:0-4", units=1),
        ]
        if new_paths:
            phases += [
                phase_counts("batch_queries", "batch", "--index", "@index", "--sectioned",
                             "--manifest", "queries", units=queries),
                phase("bounded_build", ("index", "-i", "b.bed", "--output", "@index", "--sectioned",
                                        "-sorted"), count + 64, "@index"),
            ]
        return phases

    with (root / "a.bed").open("w") as a, (root / "b.bed").open("w") as b:
        if case == "dense-sorted":
            # Cap queries so the baseline remains usable at large input sizes.
            targets = min(count, 1024)
            for _ in range(count):
                row(b, "c", 0, 1000)
            for i in range(targets):
                row(a, "c", 1, 1000 - i % 3)
            return [
                phase_counts("intersect_count", "intersect", *flags, "-sorted", "-c", units=count + targets),
                phase_counts("coverage_count", "coverage", *flags, "-sorted", "-counts", units=count + targets),
                phase_counts("intersect_exists", "intersect", *flags, "-sorted", "-u", units=count + targets),
            ]
        if case == "many-inputs":
            tracks = []
            width = min(count, 64)
            for i in range(min(count, 1024)):
                row(a, "c", i * 8, i * 8 + 5)
            for track in range(width):
                name = f"track-{track:03}.bed"
                tracks.append(name)
                with (root / name).open("w") as out:
                    for j in range(max(1, count // width)):
                        row(out, "c", j * 8, j * 8 + 2)
            return [phase_counts("multi_count", "intersect", "-a", "a.bed", "-b", *tracks,
                                 "-sorted", "-C")]
        if case == "parallel-skew":
            for t in range(min(count, 64)):
                row(b, f"a{t:02}", 0, 500)
                row(a, f"a{t:02}", 0, 500)
            for _ in range(count):
                row(b, "z", 0, 500)
            for i in range(min(count, 4096)):
                row(a, "z", 0, 500, i)
            (root / "sizes").write_text("".join(f"a{t:02}\t500\n" for t in range(min(count, 64))) + "z\t500\n")
            return [phase_counts("counts", "coverage", *flags, "-counts"),
                    phase_counts("skewed_genomecov", "genomecov", "-i", "b.bed", "-g", "sizes", "-bg")]
        for i in range(count):
            row(a, "c", i * 16, i * 16 + 8)

    if case == "bigwig":
        (root / "sizes").write_text(f"c\t{16 * count + 128}\n")
        with (root / "signal.bedgraph").open("w") as values:
            for i in range(count):
                row(values, "c", i * 16 + 1, i * 16 + 15, i % 31)
        build("bedGraphToBigWig", "signal.bedgraph", "sizes", "signal.bw")
        return [phase_counts("window_signal", "signal", "-a", "a.bed", "-b", "signal.bw")]
    if case == "hts-alignment":
        with (root / "reads.sam").open("w") as sam:
            row(sam, "@HD", "VN:1.6", "SO:coordinate")
            row(sam, "@SQ", "SN:c", f"LN:{16 * count + 128}")
            for i in range(count):
                row(sam, f"r{i}", 0, "c", i * 16 + 1, 60, "2M2N2M", "*", 0, 0, "AAAA", "IIII")
        with (root / "ref.fa").open("w") as ref:
            ref.write(">c\n")
            remaining = 16 * count + 128
            while remaining:
                n = min(remaining, 80)
                ref.write("A" * n + "\n")
                remaining -= n
        build("samtools", "faidx", "ref.fa")
        build("samtools", "view", "--no-PG", "-b", "-o", "reads.bam", "reads.sam")
        build("samtools", "view", "--no-PG", "-C", "-T", "ref.fa", "-o", "reads.cram", "reads.sam")
        return [phase_counts(suffix, "intersect", "-a", "a.bed", "-b", f"reads.{suffix}",
                             "--reference", "ref.fa", "-c", "-split")
                for suffix in ("bam", "cram")]
    if case == "hts-variants":
        with (root / "variants.vcf").open("w") as vcf:
            vcf.write("##fileformat=VCFv4.5\n"
                      f"##contig=<ID=c,length={16 * count + 128}>\n"
                      '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length">\n'
                      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for i in range(count):
                row(vcf, "c", 16 * i + 1, f"v{i}", "A", "<DEL>", ".", "PASS", "SVLEN=7")
        for args, filename in [(("-Oz",), "variants.vcf.gz"), (("-Ob",), "variants.bcf")]:
            build("bcftools", "view", "--no-version", *args, "-o", filename, "variants.vcf")
            build("bcftools", "index", filename)
        # These windows include the POS anchor, permitting comparisons with
        # previous implementations while the boundary cases use the oracle suite.
        with (root / "windows.bed").open("w") as out:
            for i in range(min(count, queries)):
                start = 16 * ((i * count) // min(count, queries))
                row(out, "c", start, start + 1)
        return [phase_counts(suffix, "fetch", "-i", f"variants.{suffix}", "--regions", "windows.bed",
                             "--coordinates", "bed", "--project", "--variant-overlap", "record",
                             units=min(count, queries)) for suffix in ("vcf.gz", "bcf")]
    raise ValueError(f"unknown workload {case}")
