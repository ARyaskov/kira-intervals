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
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn sidecar_records_failure_and_replay_seed_without_overwrite() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("sizes"), "x\t1000\n").unwrap();
    let data = ok(
        d,
        &[
            "random",
            "-g",
            "sizes",
            "-l",
            "8",
            "-n",
            "10",
            "--seed",
            "auto",
            "--quiet",
            "--stats-file",
            "result",
        ],
    );
    let json = fs::read_to_string(d.join("result")).unwrap();
    let seed = json
        .split("\"seed\":")
        .nth(1)
        .unwrap()
        .split(',')
        .next()
        .unwrap();
    assert_eq!(
        data,
        ok(
            d,
            &[
                "random", "-g", "sizes", "-l", "8", "-n", "10", "--seed", seed
            ]
        )
    );
    fs::write(d.join("bad.bed"), "x\t4\t1\n").unwrap();
    for name in ["result", "failure"] {
        assert!(
            !run(
                d,
                &["validate", "-i", "bad.bed", "--stats-file", name, "--gzip"]
            )
            .status
            .success()
        );
    }
    assert_eq!(fs::read_to_string(d.join("result")).unwrap(), json);
    let failure = fs::read_to_string(d.join("failure")).unwrap();
    assert!(failure.contains("\"success\":false") && failure.contains("\"error\":\""));
}
