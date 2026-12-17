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
fn late_overlap_uses_block_length_and_counts_each_record_once() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let starts = (0..100)
        .map(|i| (i * 3).to_string())
        .collect::<Vec<_>>()
        .join(",");
    fs::write(
        d.join("b.bed"),
        format!(
            "x\t0\t299\tb\t0\t+\t0\t299\t0\t100\t{}\t{starts}\n",
            "2,".repeat(100)
        ),
    )
    .unwrap();
    fs::write(d.join("a.bed"), "x\t294\t299\n").unwrap();
    let args = ["coverage", "-split", "-a", "a.bed", "-b", "b.bed"];
    let expected = ok(d, &args);
    assert!(expected.starts_with("x\t294\t299\t1\t4\t5\t"));
    let subtract = |min| {
        ok(
            d,
            &[
                "subtract", "-split", "-a", "a.bed", "-b", "b.bed", "-F", min,
            ],
        )
    };
    assert_eq!(subtract("0.02"), "x\t296\t297\n");
    assert_eq!(subtract("0.021"), "x\t294\t299\n");
}
