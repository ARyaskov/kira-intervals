use std::{fmt::Write, fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str]) -> (String, usize) {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .args(["--threads", "4", "--stats"])
        .output()
        .unwrap();
    let stats = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{args:?}\n{stats}");
    let workers = stats
        .split_ascii_whitespace()
        .find_map(|field| field.strip_prefix("workers_created="))
        .expect("worker count in --stats")
        .parse()
        .unwrap();
    (String::from_utf8(result.stdout).unwrap(), workers)
}

#[test]
fn many_histogram_chunks_reuse_workers_and_merge_bins() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("b.bed"), "a\t0\t3\na\t1\t2\n").unwrap();
    let mut a = String::new();
    let mut expected = String::new();
    let rows = 20_000;
    for i in 0..rows {
        writeln!(a, "a\t0\t4\trow{i}").unwrap();
        writeln!(expected, "a\t0\t4\trow{i}\t0\t1\t4\t0.2500000").unwrap();
        writeln!(expected, "a\t0\t4\trow{i}\t1\t2\t4\t0.5000000").unwrap();
        writeln!(expected, "a\t0\t4\trow{i}\t2\t1\t4\t0.2500000").unwrap();
    }
    for (depth, total, fraction) in [
        (0, rows, "0.2500000"),
        (1, 2 * rows, "0.5000000"),
        (2, rows, "0.2500000"),
    ] {
        writeln!(expected, "all\t{depth}\t{total}\t{}\t{fraction}", 4 * rows).unwrap();
    }
    fs::write(dir.join("a.bed"), a).unwrap();
    let (actual, workers) = run(dir, &["coverage", "-a", "a.bed", "-b", "b.bed", "-hist"]);
    assert_eq!(actual, expected);
    assert_eq!(workers, 4);

    // A small input with the same settings needs no worker.
    let (actual, workers) = run(dir, &["coverage", "-a", "b.bed", "-b", "b.bed", "-counts"]);
    assert_eq!(actual, "a\t0\t3\t2\na\t1\t2\t2\n");
    assert_eq!(workers, 0);
}

#[test]
fn external_sort_reuses_workers_across_spills_and_preserves_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("scratch")).unwrap();
    let rows = 38_000;
    let mut a = String::new();
    let mut expected = String::new();
    let bins = 39;
    for i in 0..rows {
        let start = bins - 1 - i % bins;
        writeln!(a, "a\t{start}\t{}\trow{i}", start + 1).unwrap();
    }
    for start in 0..bins {
        for i in ((bins - 1 - start)..rows).step_by(bins) {
            writeln!(expected, "a\t{start}\t{}\trow{i}", start + 1).unwrap();
        }
    }
    fs::write(dir.join("a.bed"), a).unwrap();
    let (actual, workers) = run(
        dir,
        &[
            "sort",
            "-i",
            "a.bed",
            "--algorithm",
            "external",
            "--memory-limit",
            "1M",
            "--tmp-dir",
            "scratch",
        ],
    );
    assert_eq!(actual, expected);
    assert!((2..=4).contains(&workers), "{workers}");
    assert!(fs::read_dir(dir.join("scratch")).unwrap().next().is_none());
}

#[test]
fn worker_partitions_do_not_multiply_disk_merge_passes() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut rows = String::new();
    for i in (0..100_000).rev() {
        writeln!(rows, "c\t{i}\t{}\tx", i + 1).unwrap();
    }
    let expected = rows.len() + 24 * 100_000;
    fs::write(d.join("a"), rows).unwrap();
    let r = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(d)
        .args([
            "sort",
            "-i",
            "a",
            "--threads",
            "4",
            "--algorithm",
            "external",
            "--memory-limit",
            "2M",
            "--stats",
        ])
        .output()
        .unwrap();
    let stats = String::from_utf8(r.stderr).unwrap();
    assert!(r.status.success(), "{stats}");
    assert!(
        stats
            .split_whitespace()
            .any(|token| token == format!("spill_bytes={expected}")),
        "{stats}"
    );
    assert_eq!(
        String::from_utf8(r.stdout).unwrap().lines().count(),
        100_000
    );
}
