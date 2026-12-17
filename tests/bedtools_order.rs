use std::{fs, path::Path, process::Command};
fn output(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap()
}
fn run(dir: &Path, args: &[&str]) -> String {
    let r = output(dir, args);
    assert!(
        r.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&r.stderr)
    );
    String::from_utf8(r.stdout).unwrap()
}

#[test]
fn bin_order_spans_databases_and_preserves_input_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("a"), "c\t0\t100000\nc\t100001\t100002\n").unwrap();
    fs::write(
        d.join("b"),
        "c\t0\t70000\tlong\nc\t16400\t16500\tother\nc\t41\t78\tlate\nc\t1\t34\tearly\n",
    )
    .unwrap();
    fs::write(d.join("c"), "c\t8\t18\textra\n").unwrap();
    let args = [
        "intersect",
        "-a",
        "a",
        "-b",
        "b",
        "c",
        "-wao",
        "--bedtools-order",
    ];
    assert_eq!(
        run(d, &args),
        "c\t0\t100000\t1\tc\t41\t78\tlate\t37\nc\t0\t100000\t1\tc\t1\t34\tearly\t33\nc\t0\t100000\t2\tc\t8\t18\textra\t10\nc\t0\t100000\t1\tc\t16400\t16500\tother\t100\nc\t0\t100000\t1\tc\t0\t70000\tlong\t70000\nc\t100001\t100002\t.\t.\t-1\t-1\t.\t0\n"
    );
    assert!(run(d, &args[..7]).starts_with("c\t0\t100000\t1\tc\t0\t70000"));
    fs::write(d.join("c"), "c\t8\t18\n").unwrap();
    assert!(!output(d, &args).status.success());
}
