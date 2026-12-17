#![cfg(feature = "alignment")]

use std::{fs, path::Path, process::Command};

use kira_bam::{BamReader, BamWriter, types::OutputFormat};
use noodles_sam::alignment::RecordBuf;

fn transcode(sam: &Path, target: &Path, reference: &Path) {
    let mut reader = BamReader::open(sam).unwrap();
    let cram = target.extension().unwrap() == "cram";
    let mut writer = BamWriter::create_with_reference(
        Some(target),
        reader.header().clone(),
        if cram {
            OutputFormat::Cram
        } else {
            OutputFormat::Bam
        },
        cram.then_some(reference),
    )
    .unwrap();
    writer.write_header().unwrap();
    let mut record = RecordBuf::default();
    while reader.read_record_buf(&mut record).unwrap() {
        writer.write_record_buf(&record).unwrap();
    }
    writer.finish().unwrap();
}

#[test]
fn coverage_validates_read_groups_across_alignment_formats() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path();
    let reference = root.join("ref.fa");
    fs::write(&reference, format!(">c\n{}\n", "A".repeat(20))).unwrap();
    fs::write(root.join("ref.fa.fai"), "c\t20\t3\t20\t21\n").unwrap();
    fs::write(root.join("a.bed"), "c\t0\t4\n").unwrap();
    let sam = root.join("b.sam");
    for (tags, expected, formats) in [
        ("RG:Z:g1", None, &["sam", "bam", "cram"][..]),
        ("RG:Z:g2", Some("read group"), &["sam", "bam"][..]),
        ("RG:i:7", Some("read group"), &["sam", "bam"][..]),
        ("RG:Z:g1\tRG:Z:g1", Some("duplicate"), &["sam"][..]),
        ("NH:i:1", None, &["sam", "bam", "cram"][..]),
    ] {
        fs::write(
            &sam,
            format!("@SQ\tSN:c\tLN:20\n@RG\tID:g1\nr\t0\tc\t1\t60\t1M\t*\t0\t0\tA\tI\t{tags}\n"),
        )
        .unwrap();
        for format in formats {
            let name = format!("b.{format}");
            if *format != "sam" {
                transcode(&sam, &root.join(&name), &reference);
            }
            let mut command = Command::new(env!("CARGO_BIN_EXE_kira-intervals"));
            command.current_dir(root).args([
                "coverage", "-a", "a.bed", "-b", &name, "-counts", "--unit", "fragment",
            ]);
            if *format == "cram" {
                command.args(["--reference", "ref.fa"]);
            }
            let output = command.output().unwrap();
            let stderr = String::from_utf8(output.stderr).unwrap();
            if let Some(error) = expected {
                assert!(!output.status.success(), "{format} {tags}");
                assert!(stderr.contains(error), "{format} {tags} {stderr}");
            } else {
                assert!(output.status.success(), "{format} {tags} {stderr}");
                assert_eq!(output.stdout, b"c\t0\t4\t1\n");
            }
        }
    }
}
