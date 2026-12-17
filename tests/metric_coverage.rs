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
fn dense_counts_and_means_fit_without_payloads_or_depth_events() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a"), "c\t0\t10\n").unwrap();
    fs::write(d.join("b"), "c\t1\t6\n".repeat(1000)).unwrap();
    for (option, budget, answer) in [
        ("-counts", "64K", "1000"),
        ("-mean", "300K", "500.0000000"),
        ("", "300K", "1000\t5\t10\t0.5000000"),
    ] {
        let mut args = vec!["coverage", "-a", "a", "-b", "b", "--memory-limit", budget];
        if !option.is_empty() {
            args.push(option);
        }
        assert_eq!(run(d, &args), format!("c\t0\t10\t{answer}\n"));
    }
}
#[test]
fn repeated_split_features_contribute_once_but_depth_includes_duplicates() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let row = "c\t0\t10\tx\t0\t+\t0\t10\t0\t2\t2,3\t0,7";
    fs::write(d.join("a"), format!("{row}\n")).unwrap();
    fs::write(d.join("b"), format!("{row}\n{row}\n")).unwrap();
    for (flag, value) in [
        ("-counts", "2"),
        ("-mean", "2.0000000"),
        ("", "2\t5\t5\t1.0000000"),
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
        assert_eq!(run(d, &args), format!("{row}\t{value}\n"));
        args.push("-sorted");
        assert_eq!(run(d, &args), format!("{row}\t{value}\n"));
    }
}
