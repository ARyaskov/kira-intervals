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

use kira_intervals::{
    Interval,
    algorithms::IntervalIndex,
    formats::{Format, parse_record},
};
use std::ops::ControlFlow;
#[test]
fn stops_at_the_first_accepted_record() {
    let rows = vec![parse_record("c\t0\t8", Format::Bed).unwrap().unwrap(); 1000];
    let db = IntervalIndex::new(&rows);
    let query = Interval::new(2, 4).unwrap();
    let mut seen = 0;
    assert!(db.any("c", query, |_, _| {
        seen += 1;
        seen == 2
    }));
    assert_eq!(seen, 2);
    assert_eq!(
        db.try_visit("c", query, |n, _| ControlFlow::Break(n)),
        ControlFlow::Break(0)
    );
    assert!(db.exists("c", query));
    assert!(!db.exists("c", Interval::new(3, 3).unwrap()));
    assert!(!db.exists("z", query));
}
#[test]
fn predicates_apply_filters_before_stopping() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let a = "c\t1\t3\tA\t0\t+\nc\t5\t7\tZ\t0\t+\n";
    fs::write(d.join("a"), a).unwrap();
    fs::write(d.join("b"), "c\t0\t7\tX\t0\t-\nc\t1\t3\tB\t0\t+\n").unwrap();
    for args in [
        &["intersect", "--algorithm", "indexed", "-s"][..],
        &["window", "-w", "0", "-sm"],
    ] {
        for (opt, i) in [("-u", 0), ("-v", 1)] {
            assert_eq!(
                run(d, &[args, &["-a", "a", "-b", "b", opt]].concat()),
                format!("{}\n", a.lines().nth(i).unwrap())
            );
        }
    }
    assert_eq!(
        run(d, &["subtract", "-A", "-s", "-a", "a", "-b", "b"]),
        "c\t5\t7\tZ\t0\t+\n"
    );
    let pair = "x\t0\t1\ty\t0\t1\n";
    fs::write(d.join("a"), pair).unwrap();
    for (b, result) in [
        ("x\t0\t1\tz\t0\t1\nz\t0\t1\ty\t0\t1\n", ""),
        ("y\t0\t1\tx\t0\t1\n", pair),
    ] {
        fs::write(d.join("b"), b).unwrap();
        assert_eq!(run(d, &["pairtopair", "-u", "-a", "a", "-b", "b"]), result);
        assert_eq!(
            run(
                d,
                &["pairtopair", "-u", "-type", "either", "-a", "a", "-b", "b"]
            ),
            pair
        );
        assert_eq!(
            run(
                d,
                &["pairtopair", "-c", "-type", "neither", "-a", "a", "-b", "b"]
            ),
            "x\t0\t1\ty\t0\t1\t0\n"
        );
    }
}
