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
fn workflow_stats_do_not_change_stdout_and_include_session_timings() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a"), "c\t0\t5\n").unwrap();
    fs::write(d.join("jobs"), "kira-intervals-batch\t1\nx\tcount\tc:0-1\n").unwrap();
    run(d, &["index", "-i", "a", "--output", "i"]);
    let args = [
        "batch",
        "--index",
        "i",
        "--manifest",
        "jobs",
        "--stats-json",
    ];
    let result = output(d, &args);
    assert!(result.status.success());
    assert_eq!(result.stdout, b"x\t1\n");
    let text = String::from_utf8(result.stderr).unwrap();
    assert_eq!(text.lines().count(), 1);
    assert!(text.starts_with("{\"schema_version\":1,") && text.ends_with("}\n"));
    for field in [
        "\"success\":true",
        "\"command\":\"batch\"",
        "\"workers_created\":0",
        "\"index_open_ms\":",
        "\"batch_query_ms\":",
    ] {
        assert!(text.contains(field), "{text}");
    }
}
