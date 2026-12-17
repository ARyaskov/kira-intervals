use std::{fmt::Write, fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn success(result: std::process::Output) -> std::process::Output {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

#[test]
fn borrowed_batches_preserve_multi_database_counts_and_source_order() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("b.bed"), "c\t0\t2\nc\t8\t12\n").unwrap();
    fs::write(dir.join("d.bed"), "c\t0\t16\nc\t1\t3\n").unwrap();
    let mut text = String::from("# query header\n");
    let mut count = String::from("# query header\n");
    let mut coverage = String::new();
    let mut persistent = String::from("# query header\n");
    let large = "x".repeat(100_000);
    for i in 0..10_000 {
        let span = if i % 2 == 0 { "c\t0\t1" } else { "c\t2\t3" };
        let payload = if i == 3_000 {
            format!("{span}\t{large}")
        } else {
            format!("{span}\tquery{i}")
        };
        let b = usize::from(i % 2 == 0);
        let d = 2 - b;
        writeln!(text, "{payload}").unwrap();
        writeln!(count, "{payload}\t1\t{b}\n{payload}\t2\t{d}").unwrap();
        writeln!(coverage, "{payload}\t{b}").unwrap();
        writeln!(persistent, "{payload}\t{b}").unwrap();
    }
    fs::write(dir.join("a.bed"), &text).unwrap();
    success(run(dir, &["index", "-i", "b.bed", "--output", "b.kint"]));

    for (args, expected) in [
        (
            &[
                "intersect",
                "-a",
                "a.bed",
                "-b",
                "b.bed",
                "d.bed",
                "-C",
                "-header",
            ][..],
            &count,
        ),
        (
            &["coverage", "-a", "a.bed", "-b", "b.bed", "-counts"][..],
            &coverage,
        ),
        (
            &[
                "intersect",
                "-a",
                "a.bed",
                "--index",
                "b.kint",
                "-c",
                "-header",
            ][..],
            &persistent,
        ),
    ] {
        let result = success(run(
            dir,
            &[args, &["--threads", "4", "--memory-limit", "1M", "--stats"]].concat(),
        ));
        assert_eq!(result.stdout, expected.as_bytes());
        assert!(String::from_utf8_lossy(&result.stderr).contains("workers_created=4"));
        let serial = success(run(dir, args));
        assert_eq!(result.stdout, serial.stdout);
    }
}
