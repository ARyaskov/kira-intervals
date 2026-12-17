#![cfg(feature = "alignment")]

use std::{fs, process::Command};

#[test]
fn fractional_split_count_preserves_all_rows_past_small_recipient_buffer() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let row = "a\t0\t10\ttx\t0\t+\t0\t10\t0\t2\t2,2\t0,8";
    fs::write(
        dir.join("genes.bed"),
        format!("{}a\t2\t8\tintron\t0\t+\n", format!("{row}\n").repeat(20)),
    )
    .unwrap();
    fs::write(
        dir.join("reads.sam"),
        "@SQ\tSN:a\tLN:20\nr\t0\ta\t1\t60\t2M6N2M\t*\t0\t0\tAAAA\tIIII\n",
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args([
            "multicov",
            "-bed",
            "genes.bed",
            "-bams",
            "reads.sam",
            "-split",
            "-r",
            "-f",
            "1",
            "--assignment",
            "fractional",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(
        String::from_utf8(output.stdout).unwrap(),
        format!(
            "{}a\t2\t8\tintron\t0\t+\t0\n",
            format!("{row}\t0.05\n").repeat(20)
        ),
    );
}
