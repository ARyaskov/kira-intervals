#![cfg(feature = "alignment")]

use std::process::{Command, Output};

const REGIONS: &str = "a\t0\t8\tfirst\t0\t+\na\t4\t10\tsecond\t0\t+\nb\t0\t8\tother\t0\t+\na\t4\t10\topposite\t0\t-\n";
const READS: &str = "ambiguous\t0\ta\t5\t60\t4M\t*\t0\t0\tAAAA\tIIII\tNH:i:1\n\
within\t0\ta\t1\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:1\n\
missing\t0\tc\t1\t60\t2M\t*\t0\t0\tAA\tII\n\
secondary\t256\tb\t1\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:2\n";
const PAIR: &str = "pair\t65\ta\t1\t60\t2M\t=\t9\t10\tAA\tII\n\
pair\t129\ta\t9\t60\t2M\t=\t1\t-10\tAA\tII\n";

fn run(reads: &str, reversed: bool, flags: &[&str]) -> Output {
    let temp = tempfile::tempdir().unwrap();
    let regions = temp.path().join("regions.bed");
    let sam = temp.path().join("sample.sam");
    let dictionary = if reversed {
        "@SQ\tSN:b\tLN:20\n@SQ\tSN:a\tLN:20\n@SQ\tSN:c\tLN:20\n"
    } else {
        "@SQ\tSN:a\tLN:20\n@SQ\tSN:b\tLN:20\n@SQ\tSN:c\tLN:20\n"
    };
    std::fs::write(&regions, REGIONS).unwrap();
    std::fs::write(&sam, format!("{dictionary}{reads}")).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .arg("multicov")
        .arg("-bed")
        .arg(regions)
        .arg("-bams")
        .arg(sam)
        .args(flags)
        .output()
        .unwrap()
}

fn counts(result: Output) -> Vec<f64> {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout)
        .unwrap()
        .lines()
        .map(|line| line.rsplit('\t').next().unwrap().parse().unwrap())
        .collect()
}

#[test]
fn ambiguous_assignments_run_after_filters_and_match_by_reference_name() {
    for reversed in [false, true] {
        for (mode, expected) in [
            ("all", vec![2.0, 1.0, 0.0, 0.0]),
            ("none", vec![1.0, 0.0, 0.0, 0.0]),
            ("fractional", vec![1.5, 0.5, 0.0, 0.0]),
        ] {
            assert_eq!(
                counts(run(
                    READS,
                    reversed,
                    &["--unit", "read", "-s", "--assignment", mode]
                )),
                expected
            );
        }
    }
    assert_eq!(counts(run(READS, false, &["-s"])), [2.0, 1.0, 1.0, 0.0]);
}

#[test]
fn fragment_assignment_uses_union_of_mates_as_one_unit() {
    assert_eq!(
        counts(run(
            PAIR,
            false,
            &["-s", "--unit", "read", "--assignment", "none"]
        )),
        [1.0, 1.0, 0.0, 0.0]
    );
    assert_eq!(
        counts(run(
            PAIR,
            false,
            &["-s", "--unit", "fragment", "--assignment", "none"]
        )),
        [0.0, 0.0, 0.0, 0.0]
    );
    assert_eq!(
        counts(run(
            PAIR,
            false,
            &["-s", "--unit", "fragment", "--assignment", "fractional"]
        )),
        [0.5, 0.5, 0.0, 0.0]
    );
    let result = run(PAIR, false, &["--bedtools", "--assignment", "fractional"]);
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("--bedtools requires --assignment all")
    );
}
