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
    let output = run(dir, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn fraction_thresholds_keep_the_last_base_at_u64_scale() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    let a = "c\t0\t18446744073709551615";
    fs::write(dir.join("a.bed"), format!("{a}\n")).unwrap();
    fs::write(dir.join("b.bed"), "c\t0\t18446744073709551614\n").unwrap();
    ok(dir, &["index", "-i", "b.bed", "--output", "b.kint"]);
    for (threshold, count) in [
        ("1", 0),
        ("1.00e+0", 0),
        ("0.99999999999999999995", 0),
        ("0.99999999999999999994", 1),
        ("99999999999999999994e-20", 1),
    ] {
        for plan in [
            &["-b", "b.bed"][..],
            &["-b", "b.bed", "-sorted"],
            &["--index", "b.kint"],
        ] {
            assert_eq!(
                ok(
                    dir,
                    &[&["intersect", "-a", "a.bed", "-c", "-f", threshold], plan].concat()
                ),
                format!("{a}\t{count}\n")
            );
        }
    }
    assert_eq!(
        ok(
            dir,
            &["intersect", "-a", "b.bed", "-b", "a.bed", "-c", "-F", "1"]
        ),
        "c\t0\t18446744073709551614\t0\n"
    );
    assert_eq!(
        ok(
            dir,
            &["subtract", "-a", "a.bed", "-b", "b.bed", "-A", "-f", "1"]
        ),
        format!("{a}\n")
    );
    let invalid = run(
        dir,
        &[
            "intersect",
            "-a",
            "a.bed",
            "-b",
            "b.bed",
            "-c",
            "-f",
            "1.00000000000000000001",
        ],
    );
    assert!(
        !invalid.status.success(),
        "exact threshold above one was accepted"
    );
}

#[test]
fn aggregation_rescales_intermediate_overflow_and_preserves_cancellation() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    let file = dir.join("input.tsv");
    let args = ["groupby", "-i", "input.tsv", "-g", "1", "-c", "2", "-o"];
    fs::write(&file, "a\t1e308\na\t1e308\nb\t-1e308\nb\t-1e308\n").unwrap();
    let observed = ok(dir, &[&args[..], &["mean"]].concat());
    let tuples: Vec<_> = observed
        .lines()
        .map(|line| line.split_once('\t').unwrap())
        .map(|(key, value)| (key, value.parse::<f64>().unwrap()))
        .collect();
    assert_eq!(tuples, [("a", 1e308), ("b", -1e308)]);
    let sum = run(dir, &[&args[..], &["sum"]].concat());
    assert!(!sum.status.success());
    assert!(String::from_utf8_lossy(&sum.stderr).contains("numeric aggregation overflow"));

    fs::write(&file, "a\t1e308\na\t1e308\na\t1\na\t-1e308\na\t-1e308\n").unwrap();
    assert_eq!(ok(dir, &[&args[..], &["sum,mean"]].concat()), "a\t1\t0.2\n");
    fs::write(dir.join("a.bed"), "c\t0\t6\n").unwrap();
    fs::write(dir.join("b.bed"), "c\t0\t1\t1e308\nc\t1\t2\t1e308\n").unwrap();
    let mapped = ok(
        dir,
        &["map", "-a", "a.bed", "-b", "b.bed", "-c", "4", "-o", "mean"],
    );
    assert_eq!(
        mapped
            .trim_end()
            .split('\t')
            .next_back()
            .unwrap()
            .parse::<f64>()
            .unwrap(),
        1e308
    );
}

#[test]
fn high_precision_ratios_agree_across_reporters_and_execution_paths() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    let length = "18446744073709551615";
    let covered = "18446744073709551614";
    let ratio = "0.99999999999999999994";
    fs::write(dir.join("a.bed"), format!("c\t0\t{length}\n")).unwrap();
    fs::write(dir.join("b.bed"), format!("c\t0\t{covered}\n")).unwrap();
    fs::write(dir.join("sizes"), format!("c\t{length}\n")).unwrap();

    let coverage = ["coverage", "-a", "a.bed", "-b", "b.bed"];
    assert_eq!(
        ok(dir, &coverage),
        format!("c\t0\t{length}\t1\t{covered}\t{length}\t1.0000000\n")
    );
    for order in [&[][..], &["-sorted"]] {
        let flags = [&coverage[..], order, &["--high-precision"]].concat();
        assert_eq!(
            ok(dir, &flags),
            format!("c\t0\t{length}\t1\t{covered}\t{length}\t{ratio}\n")
        );
        assert_eq!(
            ok(dir, &[&flags[..], &["-mean"]].concat()),
            format!("c\t0\t{length}\t{ratio}\n")
        );
        assert!(
            ok(dir, &[&flags[..], &["-hist"]].concat())
                .contains(&format!("all\t1\t{covered}\t{length}\t{ratio}\n"))
        );
        let genome = [
            "genomecov",
            "-i",
            "b.bed",
            "-g",
            "sizes",
            "--high-precision",
        ];
        let result = ok(dir, &[&genome[..], order].concat());
        assert!(result.contains(&format!("c\t1\t{covered}\t{length}\t{ratio}\n")));
        assert!(result.contains(&format!("genome\t1\t{covered}\t{length}\t{ratio}\n")));
    }
    let jaccard = ["jaccard", "-a", "a.bed", "-b", "b.bed", "--high-precision"];
    assert_eq!(
        ok(dir, &jaccard),
        format!("intersection\tunion\tjaccard\tn_intersections\n{covered}\t{length}\t{ratio}\t1\n")
    );
}
