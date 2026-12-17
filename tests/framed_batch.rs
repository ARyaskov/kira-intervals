use std::{fs, process::Command};

#[test]
fn framed_mode_marks_empty_queries_and_preserves_completed_rows_on_failure() {
    let directory = tempfile::tempdir().unwrap();
    let dir = directory.path();
    fs::write(dir.join("a.bed"), "c\t1\t3\n").unwrap();
    fs::write(dir.join("jobs"), "kira-intervals-batch\t1\nx\tquery\tc:1-2\ny\tquery\tc:5-8\nz\tcount\td:1-2\nw\texists\td:1-2\nbad\tbogus\tc:1-2\n").unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(dir)
            .args(args)
            .output()
            .unwrap()
    };
    for flag in [None, Some("--sectioned")] {
        let mut options = vec!["index", "-i", "a.bed", "--output", "index"];
        options.extend(flag);
        let built = run(&options);
        assert!(
            built.status.success(),
            "{}",
            String::from_utf8_lossy(&built.stderr)
        );
        let mut options = vec![
            "batch",
            "--index",
            "index",
            "--manifest",
            "jobs",
            "--framed",
        ];
        options.extend(flag);
        let output = run(&options);
        assert!(!output.status.success());
        assert_eq!(output.stdout, b"x\thit\tc\t1\t3\nx\tcomplete\ny\tcomplete\nz\tcount\t0\nz\tcomplete\nw\texists\t0\nw\tcomplete\n");
    }
}
