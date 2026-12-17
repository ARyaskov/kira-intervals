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
