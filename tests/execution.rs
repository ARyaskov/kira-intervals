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
fn plan_rejects_ambiguous_requests_before_opening_inputs() {
    use kira_intervals::execution::{CoverageRequest, JoinRequest, Metric, Plan};
    let mut q = CoverageRequest {
        metric: Metric::Count,
        split: false,
        block_denominator: false,
        fragment: false,
        stranded: false,
        sorted: false,
    };
    assert_eq!(q.plan().unwrap(), Plan::Endpoint);
    q.stranded = true;
    assert_eq!(q.plan().unwrap(), Plan::Indexed);
    q.sorted = true;
    assert_eq!(q.plan().unwrap(), Plan::Sweep);
    q.fragment = true;
    assert!(q.plan().is_err());
    let j = JoinRequest {
        persistent: true,
        sorted: false,
        summary_only: true,
        filtered: false,
    };
    assert_eq!(j.plan("auto").unwrap(), Plan::Persistent);
    assert!(j.plan("external").is_err());
    let tmp = tempfile::tempdir().unwrap();
    let r = output(
        tmp.path(),
        &[
            "coverage",
            "-a",
            "missing",
            "-b",
            "missing.sam",
            "-sorted",
            "--unit",
            "fragment",
        ],
    );
    assert!(String::from_utf8_lossy(&r.stderr).contains("fragment grouping"));
}

#[test]
fn both_engines_serialize_the_same_split_domain() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let a = "c\t0\t10\tx\t0\t+\t0\t10\t0\t2\t2,2\t0,8";
    fs::write(d.join("a"), format!("{a}\n")).unwrap();
    fs::write(d.join("b"), "c\t1\t9\n").unwrap();
    for (flag, want) in [
        ("-mean", format!("{a}\t0.5000000\n")),
        ("-counts", format!("{a}\t1\n")),
        (
            "-hist",
            format!(
                "{a}\t0\t2\t4\t0.5000000\n{a}\t1\t2\t4\t0.5000000\nall\t0\t2\t4\t0.5000000\nall\t1\t2\t4\t0.5000000\n"
            ),
        ),
        (
            "-d",
            format!("{a}\t1\t0\n{a}\t2\t1\n{a}\t9\t1\n{a}\t10\t0\n"),
        ),
        ("", format!("{a}\t1\t2\t4\t0.5000000\n")),
    ] {
        let mut args = vec![
            "coverage",
            "-a",
            "a",
            "-b",
            "b",
            "-split",
            "--denominator",
            "blocks",
        ];
        if !flag.is_empty() {
            args.push(flag);
        }
        assert_eq!(run(d, &args), want);
        args.push("-sorted");
        assert_eq!(run(d, &args), want);
    }
}
