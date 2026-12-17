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
fn shared_blocks_round_trip_across_plans() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(
        d.join("a.bed"),
        "c\t0\t100\ta\t5\t-\t0\t100\t0\t2\t10,10\t0,90\n",
    )
    .unwrap();
    fs::write(
        d.join("b.bed"),
        "c\t5\t95\tb\t0\t+\t5\t95\t0\t2\t20,20\t0,70\n",
    )
    .unwrap();
    ok(d, &["index", "-i", "b.bed", "--output", "i", "-split"]);
    for plan in [
        &["-b", "b.bed"][..],
        &["-b", "b.bed", "-sorted"],
        &["--index", "i"],
        &["-b", "b.bed", "--algorithm", "external"],
    ] {
        let run_mode = |mode| {
            ok(
                d,
                &[
                    &[
                        "intersect",
                        "-a",
                        "a.bed",
                        "-split",
                        "--intersection-output",
                        mode,
                    ][..],
                    plan,
                ]
                .concat(),
            )
        };
        let blocks = run_mode("blocks");
        assert_eq!(blocks, "c\t5\t10\nc\t90\t95\n");
        let bed12 = run_mode("bed12");
        assert_eq!(bed12, "c\t5\t95\ta\t0\t-\t5\t5\t0\t2\t5,5\t0,85\n");
        fs::write(d.join("out.bed"), bed12).unwrap();
        assert_eq!(ok(d, &["convert", "-i", "out.bed", "-split"]), blocks);
        assert_eq!(run_mode("envelope"), "c\t5\t95\ta\t5\t-\n");
    }
    assert!(
        !run(
            d,
            &[
                "intersect",
                "-a",
                "a.bed",
                "-b",
                "b.bed",
                "-split",
                "-wo",
                "--intersection-output",
                "blocks"
            ]
        )
        .status
        .success()
    );
}
