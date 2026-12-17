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
