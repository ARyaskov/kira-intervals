use kira_intervals::{Interval, algorithms::merge};
use std::{fs, process::Command};

fn run(input: &str, ext: &str, args: &[&str]) -> String {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(format!("input.{ext}"));
    fs::write(&path, input).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(args)
        .arg("-i")
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn empty_spans_never_extend_or_bridge_runs() {
    let input = "c\t0\t1\ta\t0\t+\nc\t3\t3\tb\t0\t+\nc\t5\t6\tc\t0\t+\nc\t8\t8\td\t0\t+\n";
    let rows = [(0, 1), (3, 3), (5, 6), (8, 8)].map(|(s, e)| Interval::new(s, e).unwrap());
    assert!(!rows[1].can_merge(rows[2], u64::MAX));
    assert!(rows[2].can_merge(rows[0], 4));
    assert_eq!(merge(rows, 2), [rows[0], rows[2]]);
    for args in [
        &["merge"][..],
        &["merge", "-d", "2"],
        &["merge", "-d", "2", "-s"],
    ] {
        assert_eq!(run(input, "bed", args), "c\t0\t1\nc\t5\t6\n");
    }
    assert_eq!(run("c\t0\t0\nc\t1\t1\n", "bed", &["merge", "-d", "3"]), "");
    assert_eq!(run(input, "bed", &["merge", "-d", "4"]), "c\t0\t6\n");
}

#[test]
fn cluster_preserves_empty_rows_as_singletons_without_changing_the_active_id() {
    let input = "c\t0\t10\nc\t2\t2\nc\t4\t6\nc\t12\t12\nc\t14\t15\n";
    assert_eq!(
        run(input, "bed", &["cluster", "-d", "2"]),
        "c\t0\t10\t1\nc\t2\t2\t2\nc\t4\t6\t1\nc\t12\t12\t3\nc\t14\t15\t4\n"
    );
}

#[test]
fn affected_insertion_does_not_bridge_two_substitutions() {
    let input = "c\t1\t.\tA\tC\t.\t.\t.\nc\t3\t.\tA\tAC\t.\t.\t.\nc\t6\t.\tA\tC\t.\t.\t.\n";
    assert_eq!(
        run(
            input,
            "vcf",
            &["merge", "--variant-overlap", "affected", "-d", "2"]
        ),
        "c\t0\t1\nc\t5\t6\n"
    );
}
