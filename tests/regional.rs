#![cfg(feature = "alignment")]

use std::{
    fs, io,
    path::Path,
    process::{Command, Output},
};

use kira_bam::{BamReader, BamWriter, types::OutputFormat};
use noodles_sam::alignment::RecordBuf;

const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:40000\nspliced\t0\tc\t1\t60\t2M20000N2M\t*\t0\t0\tAAAA\tIIII\ninside_gap\t0\tc\t501\t60\t2M\t*\t0\t0\tAA\tII\n";

fn cli(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn success(output: Output) -> Vec<u8> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

fn write_alignment(dir: &Path, file: &str, format: OutputFormat, sam: &str) {
    let reference = dir.join("ref.fa");
    let mut reader =
        BamReader::from_reader(io::Cursor::new(sam.as_bytes().to_vec()), None).unwrap();
    let mut writer = BamWriter::create_with_reference(
        Some(&dir.join(file)),
        reader.header().clone(),
        format,
        file.ends_with(".cram").then_some(&reference),
    )
    .unwrap();
    writer.write_header().unwrap();
    let mut record = RecordBuf::default();
    while reader.read_record_buf(&mut record).unwrap() {
        writer.write_record_buf(&record).unwrap();
    }
    writer.finish().unwrap();
}

fn input(dir: &Path) {
    fs::write(dir.join("ref.fa"), format!(">c\n{}\n", "A".repeat(40_000))).unwrap();
    fs::write(dir.join("ref.fa.fai"), "c\t40000\t3\t40000\t40001\n").unwrap();
    fs::write(dir.join("a.bed"), "c\t0\t2\nc\t60\t70\nc\t20002\t20004\n").unwrap();
    fs::write(
        dir.join("regions.bed"),
        "c\t20002\t20004\nc\t0\t1\nc\t0\t2\n",
    )
    .unwrap();
    fs::write(dir.join("data.sam"), SAM).unwrap();
    write_alignment(dir, "data.bam", OutputFormat::Bam, SAM);
    write_alignment(dir, "data.cram", OutputFormat::Cram, SAM);
}

#[test]
fn native_intersect_on_both_sides_reuses_sam_geometry() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    input(dir);
    for file in ["data.sam", "data.bam", "data.cram"] {
        let a = [
            "intersect",
            "-a",
            file,
            "-b",
            "a.bed",
            "-split",
            "--reference",
            "ref.fa",
        ];
        assert_eq!(success(cli(dir, &a)), b"c\t0\t2\nc\t20002\t20004\n");
        for plan in [&[][..], &["-sorted"][..]] {
            let b = [
                "intersect",
                "-a",
                "a.bed",
                "-b",
                file,
                "-split",
                "-c",
                "--reference",
                "ref.fa",
            ];
            assert_eq!(
                success(cli(dir, &[&b[..], plan].concat())),
                b"c\t0\t2\t1\nc\t60\t70\t0\nc\t20002\t20004\t1\n"
            );
        }
    }
    let b = [
        "intersect",
        "-a",
        "a.bed",
        "-b",
        "data.bam",
        "-c",
        "--alignment-backend",
        "native",
    ];
    assert_eq!(
        success(cli(dir, &b)),
        b"c\t0\t2\t1\nc\t60\t70\t1\nc\t20002\t20004\t1\n"
    );
}

#[test]
fn native_intersect_checks_alignment_headers_and_bounds_and_resolves_aliases() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    fs::write(dir.join("alias.bed"), "alias\t0\t3\n").unwrap();
    fs::write(dir.join("aliases.tsv"), "c\talias\n").unwrap();
    let args = [
        "intersect",
        "-a",
        "alias.bed",
        "-b",
        "data.bam",
        "-c",
        "--aliases",
        "aliases.tsv",
    ];
    for (header, row, expected) in [
        (
            "@SQ\tSN:c\tLN:10\n",
            "ok\t0\tc\t1\t60\t2M\t*\t0\t0\tAA\tII\n",
            None,
        ),
        (
            "@SQ\tSN:c\tLN:10\n",
            "bad\t0\tc\t10\t60\t2M\t*\t0\t0\tAA\tII\n",
            Some("reference length"),
        ),
        ("@SQ\tSN:c\tLN:10\tTP:unknown\n", "", Some("topology")),
    ] {
        write_alignment(
            dir,
            "data.bam",
            OutputFormat::Bam,
            &format!("{header}{row}"),
        );
        let out = cli(dir, &args);
        if let Some(expected) = expected {
            assert!(!out.status.success());
            assert!(String::from_utf8_lossy(&out.stderr).contains(expected));
        } else {
            assert_eq!(success(out), b"alias\t0\t3\t1\n");
        }
    }
}

#[test]
fn native_bai_and_crai_fetch_emit_each_alignment_once_across_disjoint_regions() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    input(dir);
    let noodles_bam::Index::Bai(bai) = noodles_bam::fs::index(dir.join("data.bam")).unwrap() else {
        panic!("expected BAI for a short reference");
    };
    noodles_bam::bai::fs::write(dir.join("data.bam.bai"), &bai).unwrap();
    let crai = noodles_cram::fs::index(dir.join("data.cram")).unwrap();
    noodles_cram::crai::fs::write(dir.join("data.cram.crai"), &crai).unwrap();

    for file in ["data.bam", "data.cram"] {
        let args = [
            "fetch",
            "-i",
            file,
            "--regions",
            "regions.bed",
            "--coordinates",
            "bed",
            "--fetch-backend",
            "native",
            "--reference",
            "ref.fa",
        ];
        let output = success(cli(dir, &args));
        let output = std::str::from_utf8(&output).unwrap();
        assert_eq!(output.lines().count(), 1, "{output}");
        assert_eq!(output.split('\t').next(), Some("spliced"));

        for (coordinate, region) in [("bed", "c:0-2"), ("hts", "c:1-2")] {
            let single = [
                "fetch",
                "-i",
                file,
                "--region",
                region,
                "--coordinates",
                coordinate,
                "--fetch-backend",
                "native",
                "--reference",
                "ref.fa",
            ];
            assert_eq!(success(cli(dir, &single)), output.as_bytes());
        }
    }

    fs::write(dir.join("data.bam.bai"), b"bad index").unwrap();
    let status = cli(
        dir,
        &[
            "fetch",
            "-i",
            "data.bam",
            "--regions",
            "regions.bed",
            "--coordinates",
            "bed",
        ],
    );
    assert!(!status.status.success());
    assert!(status.stdout.is_empty());
    assert!(String::from_utf8_lossy(&status.stderr).contains("indexed BAM"));
}

fn command_available(name: &str) -> bool {
    Command::new(name)
        .arg("--version")
        .output()
        .is_ok_and(|out| out.status.success())
}

fn external(dir: &Path, tool: &str, args: &[&str]) {
    success(
        Command::new(tool)
            .current_dir(dir)
            .args(args)
            .output()
            .unwrap(),
    );
}

#[test]
fn native_tbi_bcf_csi_and_external_variant_projection_agree() {
    let tools = ["bcftools", "bgzip", "tabix"];
    if tools.iter().any(|tool| !command_available(tool)) {
        assert!(
            std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none(),
            "required HTS runtime tools: {tools:?}"
        );
        return;
    }
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    fs::write(dir.join("variants.vcf"),
        "##fileformat=VCFv4.3\n##contig=<ID=c,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nc\t10\tdel\tATG\tA\t.\tPASS\t.\nc\t50\tsnv\tA\tC\t.\tPASS\t.\n",
    ).unwrap();
    fs::write(dir.join("regions.bed"), "c\t9\t10\nc\t11\t12\n").unwrap();
    external(dir, "bgzip", &["-k", "variants.vcf"]);
    external(dir, "tabix", &["-p", "vcf", "variants.vcf.gz"]);
    external(
        dir,
        "bcftools",
        &["view", "-Ob", "-o", "variants.bcf", "variants.vcf"],
    );
    external(dir, "bcftools", &["index", "variants.bcf"]);
    for file in ["variants.vcf.gz", "variants.bcf"] {
        for backend in ["native", "external"] {
            for (mode, expected) in [
                ("pos", &b"c\t9\t10\n"[..]),
                ("record", &b"c\t9\t12\n"[..]),
                ("affected", &b"c\t10\t12\n"[..]),
            ] {
                let args = [
                    "fetch",
                    "-i",
                    file,
                    "--regions",
                    "regions.bed",
                    "--coordinates",
                    "bed",
                    "--fetch-backend",
                    backend,
                    "--project",
                    "--variant-overlap",
                    mode,
                ];
                assert_eq!(
                    success(cli(dir, &args)),
                    expected,
                    "{file} {backend} {mode}"
                );
            }
        }
    }
}

#[test]
fn native_bam_csi_agrees_with_samtools_multi_region() {
    if !command_available("samtools") {
        assert!(std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none());
        return;
    }
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    input(dir);
    external(dir, "samtools", &["index", "-c", "data.bam"]);
    let native = success(cli(
        dir,
        &[
            "fetch",
            "-i",
            "data.bam",
            "--regions",
            "regions.bed",
            "--coordinates",
            "bed",
            "--fetch-backend",
            "native",
        ],
    ));
    let oracle = success(
        Command::new("samtools")
            .current_dir(dir)
            .args(["view", "-M", "-L", "regions.bed", "data.bam"])
            .output()
            .unwrap(),
    );
    assert_eq!(native, oracle);
}

#[test]
fn native_and_external_variant_batches_retain_distinct_identical_rows() {
    let tools = ["bcftools", "bgzip", "tabix"];
    if tools.iter().any(|tool| !command_available(tool)) {
        assert!(
            std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none(),
            "required HTS runtime tools: {tools:?}"
        );
        return;
    }
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    let repeated = "c\t10\tdup\tA\t<DEL>\t.\tPASS\tEND=70000\n".repeat(2);
    let vcf = format!(
        "##fileformat=VCFv4.3\n\
        ##contig=<ID=c,length=100000>\n\
        ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End coordinate\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        {repeated}c\t500\tgap\tA\tC\t.\tPASS\t.\n"
    );
    fs::write(dir.join("variants.vcf"), vcf).unwrap();
    fs::write(dir.join("regions.bed"), "c\t0\t15\nc\t40000\t43000\n").unwrap();
    external(dir, "bgzip", &["-k", "variants.vcf"]);
    external(dir, "tabix", &["-p", "vcf", "variants.vcf.gz"]);
    external(
        dir,
        "bcftools",
        &["view", "-Ob", "-o", "variants.bcf", "variants.vcf"],
    );
    external(dir, "bcftools", &["index", "variants.bcf"]);

    for file in ["variants.vcf.gz", "variants.bcf"] {
        for backend in ["native", "external"] {
            let args = [
                "fetch",
                "-i",
                file,
                "--regions",
                "regions.bed",
                "--coordinates",
                "bed",
                "--fetch-backend",
                backend,
            ];
            assert_eq!(
                success(cli(dir, &args)),
                repeated.as_bytes(),
                "{file} {backend}"
            );
        }
    }
}

#[test]
fn modern_variant_queries_use_shared_record_geometry() {
    let tools = ["bcftools", "bgzip", "tabix"];
    if tools.iter().any(|tool| !command_available(tool)) {
        assert!(std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none());
        return;
    }
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let header = "##fileformat=VCFv4.5\n##contig=<ID=c,length=100000>\n";
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let rows = concat!(
        "c\t100\tdel\tA\t<DEL>\t.\tPASS\tSVLEN=20\n",
        "c\t130\tins\tA\t<INS>\t.\tPASS\tSVLEN=100\n",
        "c\t300\tdup\tA\t<DUP>\t.\tPASS\tSVLEN=-20\n",
        "c\t400\tinv\tA\t<INV>\t.\tPASS\tEND=420\n",
        "c\t500\tcnv\tA\t<CNV>\t.\tPASS\tSVLEN=20\n",
        "c\t600\tmulti\tA\t<DEL>,<DUP>\t.\tPASS\tSVLEN=10,20\n",
    );
    let info = concat!(
        "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length\">\n",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
    );
    fs::write(
        dir.join("variants.vcf"),
        format!("{header}{info}{columns}{rows}"),
    )
    .unwrap();
    fs::write(dir.join("implicit.vcf"), format!("{header}{columns}{rows}")).unwrap();
    fs::write(
        dir.join("regions.bed"),
        "c\t119\t120\nc\t149\t150\nc\t319\t320\nc\t419\t420\nc\t519\t520\nc\t619\t620\n",
    )
    .unwrap();
    external(dir, "bgzip", &["-k", "variants.vcf"]);
    external(dir, "bgzip", &["-k", "implicit.vcf"]);
    external(dir, "tabix", &["-p", "vcf", "implicit.vcf.gz"]);
    external(dir, "tabix", &["-p", "vcf", "variants.vcf.gz"]);
    fs::copy(dir.join("variants.vcf.gz"), dir.join("csi.vcf.gz")).unwrap();
    external(dir, "tabix", &["-C", "-p", "vcf", "csi.vcf.gz"]);
    external(
        dir,
        "bcftools",
        &["view", "-Ob", "-o", "variants.bcf", "variants.vcf"],
    );
    external(dir, "bcftools", &["index", "variants.bcf"]);
    let expected = b"c\t100\t120\nc\t300\t320\nc\t400\t420\nc\t500\t520\nc\t600\t620\n";
    for path in [
        "variants.vcf.gz",
        "implicit.vcf.gz",
        "csi.vcf.gz",
        "variants.bcf",
    ] {
        for backend in ["native", "external"] {
            assert_eq!(
                success(cli(
                    dir,
                    &[
                        "fetch",
                        "-i",
                        path,
                        "--regions",
                        "regions.bed",
                        "--coordinates",
                        "bed",
                        "--project",
                        "--variant-overlap",
                        "affected",
                        "--fetch-backend",
                        backend,
                    ],
                )),
                expected,
                "{path} {backend}"
            );
        }
    }
}

#[test]
fn regional_aliases_resolve_to_source_names_before_querying() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    input(dir);
    let native_index = noodles_bam::fs::index(dir.join("data.bam")).unwrap();
    let noodles_bam::Index::Bai(index) = native_index else {
        panic!("expected BAI for a short reference");
    };
    noodles_bam::bai::fs::write(dir.join("data.bam.bai"), &index).unwrap();
    let crai = noodles_cram::fs::index(dir.join("data.cram")).unwrap();
    noodles_cram::crai::fs::write(dir.join("data.cram.crai"), &crai).unwrap();
    fs::write(dir.join("aliases"), "c\tchr1\none\tchr1\n").unwrap();
    fs::write(dir.join("alias.bed"), "chr1\t0\t1\none\t0\t2\n").unwrap();
    for path in ["data.bam", "data.cram"] {
        for backend in ["native", "external"] {
            if backend == "external" && !command_available("samtools") {
                assert!(std::env::var_os("KIRA_REQUIRE_HTS_TEST_TOOLS").is_none());
                continue;
            }
            let args = [
                "fetch",
                "-i",
                path,
                "--coordinates",
                "bed",
                "--reference",
                "ref.fa",
                "--aliases",
                "aliases",
                "--fetch-backend",
                backend,
            ];
            let batch = success(cli(dir, &[&args[..], &["--regions", "alias.bed"]].concat()));
            assert!(batch.starts_with(b"spliced\t0\tc\t"));
            assert_eq!(batch.split(|&byte| byte == b'\n').count(), 2);
            assert_eq!(
                success(cli(dir, &[&args[..], &["--region", "chr1:0-2"]].concat())),
                batch
            );
            for (query, error) in [
                ("chr1:39999-40001", "reference length"),
                ("chr2:0-2", "unknown indexed reference"),
            ] {
                let out = cli(dir, &[&args[..], &["--region", query, "-header"]].concat());
                assert!(!out.status.success());
                assert!(out.stdout.is_empty());
                assert!(String::from_utf8_lossy(&out.stderr).contains(error));
            }
        }
    }
}
