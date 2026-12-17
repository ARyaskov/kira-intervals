#![cfg(feature = "alignment")]

use std::{fs, process::Command};

#[path = "support/alignment.rs"]
mod fixture;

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
                fixture::transcode(
                    &fs::read(&sam).unwrap(),
                    &root.join(&name),
                    name.ends_with(".cram").then_some(&reference),
                );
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
