use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn ok(dir: &Path, args: &[&str]) -> String {
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn shrinking_ends_duplicates_empty_and_trailing_bad_order() {
    let temp = tempfile::tempdir().unwrap();
    let d = temp.path();
    fs::write(
        d.join("a.bed"),
        "a\t0\t200\na\t0\t1\na\t0\t0\na\t1\t4\nb\t0\t1\n",
    )
    .unwrap();
    fs::write(
        d.join("b.bed"),
        "a\t0\t1\na\t0\t1\na\t1\t1\na\t2\t9\na\t4\t8\nb\t0\t3\n",
    )
    .unwrap();
    for (cmd, flag) in [
        ("intersect", "-c"),
        ("intersect", "-u"),
        ("intersect", "-v"),
        ("coverage", "-counts"),
    ] {
        let args = [cmd, "-a", "a.bed", "-b", "b.bed", flag];
        assert_eq!(ok(d, &args), ok(d, &[&args[..], &["-sorted"]].concat()));
    }
    assert_eq!(
        ok(
            d,
            &["window", "-a", "a.bed", "-b", "b.bed", "-w", "0", "-c"]
        ),
        ok(d, &["intersect", "-a", "a.bed", "-b", "b.bed", "-c"])
    );
    fs::write(d.join("b.bed"), "z\t1\t2\nz\t0\t1\n").unwrap();
    assert!(
        !run(
            d,
            &["intersect", "-a", "a.bed", "-b", "b.bed", "-sorted", "-c"]
        )
        .status
        .success()
    );
}

#[test]
fn sorted_counter_supports_repeated_and_distinct_dense_edges_with_low_memory() {
    let temp = tempfile::tempdir().unwrap();
    let d = temp.path();
    fs::write(
        d.join("a.bed"),
        "c\t0\t10000\nc\t0\t3\nc\t4000\t4001\nd\t0\t2\n",
    )
    .unwrap();
    let args = [
        "intersect",
        "-a",
        "a.bed",
        "-b",
        "b.bed",
        "-sorted",
        "-c",
        "--memory-limit",
        "64K",
    ];
    fs::write(d.join("b.bed"), "c\t1\t9000\n".repeat(10_000) + "d\t0\t1\n").unwrap();
    assert_eq!(
        ok(d, &args),
        "c\t0\t10000\t10000\nc\t0\t3\t10000\nc\t4000\t4001\t10000\nd\t0\t2\t1\n"
    );
    let rows = (1..5001)
        .map(|start| format!("c\t{start}\t{}\n", start + 1))
        .collect::<String>();
    fs::write(d.join("b.bed"), rows + "d\t0\t1\n").unwrap();
    assert_eq!(
        ok(d, &args),
        "c\t0\t10000\t5000\nc\t0\t3\t2\nc\t4000\t4001\t1\nd\t0\t2\t1\n"
    );
}
