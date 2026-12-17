use std::{fs, path::Path, process::Command};

fn run(path: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(args)
        .current_dir(path)
        .output()
        .unwrap()
}

fn output(path: &Path, args: &[&str]) -> String {
    let result = run(path, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn hash_prefixed_sam_names_survive_text_iteration() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.sam"), "@SQ\tSN:chr1\tLN:10\nr\t0\tchr1\t1\t20\t1M\t*\t0\t0\tA\t*\n#r\t0\tchr1\t1\t20\t1M\t*\t0\t0\tA\t*\n").unwrap();
    assert_eq!(
        output(path, &["convert", "-i", "reads.sam"]),
        "chr1\t0\t1\nchr1\t0\t1\n"
    );
    fs::write(path.join("queries.bed"), "# comment\nchr1\t0\t1\n").unwrap();
    assert_eq!(
        output(
            path,
            &[
                "coverage",
                "-a",
                "queries.bed",
                "-b",
                "reads.sam",
                "-counts"
            ]
        ),
        "chr1\t0\t1\t2\n"
    );
}
