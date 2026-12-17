use std::{fs, process::Command};

#[test]
fn skipped_annotation_rows_do_not_accumulate_a_memory_charge() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("orphaned.gff3");
    fs::write(
        &path,
        "c\tExample\texon\t1\t2\t.\t+\t.\tID=orphan\n".repeat(10_000),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args([
            "transcripts",
            "--model",
            "gene",
            "--missing-parent",
            "skip",
            "--memory-limit",
            "1M",
            "--stats-json",
            "-i",
        ])
        .arg(&path)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(result.stdout.is_empty());
}
