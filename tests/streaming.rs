use std::{
    fs,
    path::Path,
    process::{Command, Output},
};
fn run(dir: &Path, cmd: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(cmd)
        .output()
        .unwrap()
}
fn compare(dir: &Path, base: &[&str], options: &[&str]) {
    let expected = run(dir, &[base, options].concat());
    let actual = run(dir, &[base, options, &["-sorted"]].concat());
    assert!(
        expected.status.success() && actual.status.success(),
        "{base:?} {options:?} {}",
        String::from_utf8_lossy(&actual.stderr)
    );
    assert_eq!(actual.stdout, expected.stdout, "{base:?} {options:?}");
}
#[test]
fn sorted_depth_matches_indexed_for_nested_regions_and_late_splice_blocks() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"),"a\t0\t2\nc\t0\t20\tt\t1\t+\t0\t20\t0\t2\t5,6\t0,14\nc\t1\t3\nc\t4\t7\nc\t12\t14\nc\t14\t18\nd\t1\t2\n").unwrap();
    fs::write(d.join("b.sam"),"@SQ\tSN:c\tLN:20\nr\t0\tc\t1\t60\t2M12N1M1D2M\t*\t0\t0\tAAAAA\t*\ns\t16\tc\t3\t60\t4M\t*\t0\t0\tAAAA\t*\nt\t0\tc\t3\t5\t2M\t*\t0\t0\tAA\t*\nu\t0\tc\t16\t30\t3M\t*\t0\t0\tAAA\t*\n").unwrap();
    fs::write(d.join("sizes"), "a\t3\nc\t20\nd\t2\n").unwrap();
    for flags in [
        &[][..],
        &["-split"],
        &["-split", "--denominator", "blocks", "-q", "10"],
        &["-s"],
    ] {
        for mode in [&[][..], &["-counts"], &["-mean"], &["-hist"], &["-d"]] {
            compare(
                d,
                &["coverage", "-a", "a.bed", "-b", "b.sam"],
                &[flags, mode].concat(),
            );
        }
    }
    for flags in [&[][..], &["-split"], &["-ignoreD"], &["-split", "-ignoreD"]] {
        for mode in [&[][..], &["-bg"], &["-bga"], &["-d"], &["-dz"]] {
            compare(
                d,
                &["genomecov", "-i", "b.sam", "-g", "sizes"],
                &[flags, mode].concat(),
            );
        }
    }
}
#[test]
fn sorted_depth_retains_only_live_data_and_checks_tail_order() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"), "c\t0\t10000\n").unwrap();
    fs::write(d.join("sizes"), "c\t10000\n").unwrap();
    let mut b = (0..10000)
        .map(|n| format!("c\t{n}\t{}\n", n + 1))
        .collect::<String>();
    fs::write(d.join("b.bed"), &b).unwrap();
    let a = [
        "coverage",
        "-a",
        "a.bed",
        "-b",
        "b.bed",
        "--memory-limit",
        "2048",
        "-sorted",
    ];
    let g = [
        "genomecov",
        "-g",
        "sizes",
        "-i",
        "b.bed",
        "--memory-limit",
        "2048",
        "-sorted",
        "-bg",
    ];
    assert_eq!(
        run(d, &a).stdout,
        b"c\t0\t10000\t10000\t10000\t10000\t1.0000000\n"
    );
    assert_eq!(run(d, &g).stdout, b"c\t0\t10000\t1\n");
    let positions = run(d, &[&a[..], &["-d"]].concat());
    assert!(positions.status.success());
    assert_eq!(
        positions.stdout.iter().filter(|&&b| b == b'\n').count(),
        10000
    );
    b.push_str("c\t0\t1\n");
    fs::write(d.join("b.bed"), b).unwrap();
    assert!(!run(d, &a).status.success());
    assert!(!run(d, &g).status.success());
}

#[test]
fn sorted_union_ignores_nested_ends_and_retains_gaps() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("a.bed"), "c\t0\t10000\n").unwrap();
    let mut rows = String::from("c\t0\t5000\n");
    for i in 0..5000 {
        rows.push_str(&format!("c\t{i}\t5000\n"));
    }
    rows.push_str("c\t6000\t7000\nc\t7000\t9000\n");
    fs::write(d.join("b.bed"), rows).unwrap();
    let r = run(
        d,
        &[
            "coverage",
            "-sorted",
            "-a",
            "a.bed",
            "-b",
            "b.bed",
            "--memory-limit",
            "1024",
        ],
    );
    assert!(r.status.success());
    assert_eq!(r.stdout, b"c\t0\t10000\t5003\t8000\t10000\t0.8000000\n");
}
