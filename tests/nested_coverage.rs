use std::{
    fs,
    io::Write,
    path::Path,
    process::{Command, Output},
};

fn coverage(dir: &Path, args: &[&str]) -> Output {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(["coverage", "-a", "targets.bed", "-b", "reads.bed"])
        .args(args)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

#[test]
fn nested_targets_reuse_active_memory_and_keep_input_order() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut reads = fs::File::create(dir.join("reads.bed")).unwrap();
    let mut targets = fs::File::create(dir.join("targets.bed")).unwrap();
    writeln!(targets, "c\t0\t1000\touter").unwrap();
    let mut expected = b"c\t0\t1000\touter\t1000\n".to_vec();
    for start in 0..1000 {
        writeln!(reads, "c\t{start}\t{}", start + 1).unwrap();
        writeln!(targets, "c\t{start}\t{}\tinner", start + 1).unwrap();
        writeln!(expected, "c\t{start}\t{}\tinner\t1", start + 1).unwrap();
    }
    assert_eq!(
        coverage(dir, &["-sorted", "-counts", "--memory-limit", "64K"]).stdout,
        expected
    );
}

#[test]
fn releases_ready_depth_in_input_order_across_expirations_and_contigs() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("targets.bed"),
        concat!(
            "a\t0\t20\touter\n",
            "a\t0\t10\tlate\n",
            "a\t1\t2\tearly\n",
            "a\t2\t4\tmiddle\n",
            "a\t3\t3\tempty\n",
            "a\t12\t30\tcorunner\n",
            "a\t15\t16\tembedded\n",
            "b\t0\t2\tother\n",
            "c\t0\t6\ttrailing\n"
        ),
    )
    .unwrap();
    fs::write(
        dir.join("reads.bed"),
        concat!(
            "a\t0\t30\n",
            "a\t1\t2\n",
            "a\t2\t3\n",
            "a\t4\t6\n",
            "a\t10\t12\n",
            "a\t20\t25\n",
            "b\t0\t1\n"
        ),
    )
    .unwrap();

    for mode in [&[][..], &["-counts"], &["-mean"], &["-hist"], &["-d"]] {
        let sorted = coverage(dir, &[&["-sorted"], mode].concat()).stdout;
        assert_eq!(sorted, coverage(dir, mode).stdout, "mode {mode:?}");
    }
}

#[test]
fn split_depth_spills_large_completed_results() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("targets.bed"),
        concat!(
            "c\t0\t20000\touter\t0\t+\t0\t20000\t0\t2\t3,2\t0,19998\n",
            "c\t1\t10001\tinner\t0\t+\t1\t10001\t0\t2\t4000,5000\t0,5000\n",
            "c\t10002\t10004\tlater\t0\t+\t10002\t10004\t0\t1\t2\t0\n"
        ),
    )
    .unwrap();
    fs::write(dir.join("reads.bed"), "c\t0\t10000\nc\t10002\t10003\n").unwrap();

    let output = coverage(
        dir,
        &[
            "-sorted",
            "-split",
            "--denominator",
            "blocks",
            "-d",
            "--memory-limit",
            "64K",
        ],
    );
    assert_eq!(
        output.stdout,
        coverage(dir, &["-split", "--denominator", "blocks", "-d"]).stdout
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 9007);
    assert!(
        stdout
            .lines()
            .take(5)
            .all(|line| line.contains("\touter\t"))
    );
    assert!(stdout.lines().last().unwrap().ends_with("\t2\t0"));
}
