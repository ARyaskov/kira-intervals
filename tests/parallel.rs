use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(dir: &Path, args: &[&str], threads: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .args(["--threads", threads])
        .output()
        .unwrap()
}

fn success(dir: &Path, args: &[&str], threads: &str) -> Vec<u8> {
    let result = run(dir, args, threads);
    assert!(
        result.status.success(),
        "{args:?} {threads}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result.stdout
}

#[test]
fn schedules_preserve_source_order_histograms_and_sort_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut a = String::from("#first\n");
    let mut db = String::new();
    let mut manifest = String::from("kira-intervals-batch\t1\n");
    let mut sizes = String::new();
    for c in (0..17).rev() {
        sizes.push_str(&format!("c{c}\t1024\n"));
        db.push_str(&format!(
            "c{c}\t0\t200\tfirst\t0\t+\nc{c}\t70\t201\tsecond\t0\t-\n"
        ));
    }
    for i in 0..9600 {
        let c = i % 17;
        let x = i * 13 % 251;
        if i == 4100 {
            a.push_str("#middle\n");
        }
        a.push_str(&format!("c{c}\t{x}\t{}\trow{i}\t0\t+\n", x + 4));
        let op = ["query", "count", "exists"][i % 3];
        manifest.push_str(&format!("{i}\t{op}\tc{c}:0-100\n"));
    }
    fs::write(dir.join("a.bed"), a).unwrap();
    fs::write(dir.join("db.bed"), db).unwrap();
    fs::write(dir.join("jobs"), manifest).unwrap();
    fs::write(dir.join("g"), sizes).unwrap();
    fs::create_dir(dir.join("scratch")).unwrap();
    success(dir, &["index", "-i", "db.bed", "--output", "db"], "1");
    for args in [
        &[
            "intersect",
            "-a",
            "a.bed",
            "-b",
            "db.bed",
            "db.bed",
            "-C",
            "-header",
        ][..],
        &["intersect", "-a", "a.bed", "--index", "db", "-u", "-header"],
        &[
            "intersect",
            "-a",
            "a.bed",
            "--index",
            "db",
            "-s",
            "-wao",
            "-header",
        ],
        &[
            "batch",
            "--index",
            "db",
            "--manifest",
            "jobs",
            "--memory-limit",
            "1M",
        ],
        &["coverage", "-a", "a.bed", "-b", "db.bed", "-hist"],
        &[
            "coverage",
            "-a",
            "a.bed",
            "-b",
            "db.bed",
            "-d",
            "--memory-limit",
            "1M",
        ],
        &[
            "coverage",
            "-a",
            "a.bed",
            "-b",
            "db.bed",
            "-counts",
            "--memory-limit",
            "16K",
        ],
        &["genomecov", "-i", "a.bed", "-g", "g"],
        &["genomecov", "-i", "a.bed", "-g", "g", "-bga"],
        &[
            "sort",
            "-i",
            "a.bed",
            "--algorithm",
            "external",
            "--memory-limit",
            "2M",
            "--tmp-dir",
            "scratch",
            "-header",
        ],
    ] {
        let expected = success(dir, args, "1");
        assert!(!expected.is_empty());
        for n in ["2", "4", "8", "16"] {
            let actual = success(dir, args, n);
            assert!(
                expected == actual,
                "different output for {args:?} on {n} workers"
            );
        }
    }
    assert!(fs::read_dir(dir.join("scratch")).unwrap().next().is_none());
}

#[test]
fn parallel_errors_are_reported_and_limits_are_checked() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(
        dir.join("q.bed"),
        "a\t0\t1\n".repeat(5000).to_owned() + "bad\n",
    )
    .unwrap();
    fs::write(dir.join("b.bed"), "a\t0\t1\n").unwrap();
    let args = ["intersect", "-a", "q.bed", "-b", "b.bed", "-c"];
    let result = run(dir, &args, "4");
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("5001"));
    for n in ["0", "-1", "257", "invalid"] {
        assert!(!run(dir, &["stats", "-i", "b.bed"], n).status.success());
    }
    assert!(
        String::from_utf8(success(
            dir,
            &["explain", "-a", "q.bed", "-b", "b.bed", "-c"],
            "4"
        ))
        .unwrap()
        .contains("threads\t4\n")
    );
}
