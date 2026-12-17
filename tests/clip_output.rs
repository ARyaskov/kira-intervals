use std::{fs, process::Command};

#[test]
fn explicit_clip_schemas_preserve_width_and_recompute_bed_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let a = dir.path().join("a.bed");
    let b = dir.path().join("b.bed");
    let row = "c\t0\t20\tx\t10\t-\t1\t16\t0\t2\t4,5,\t0,15,";
    fs::write(&a, format!("{row}\n")).unwrap();
    fs::write(&b, "c\t0\t20\nc\t2\t18\nc\t5\t10\n").unwrap();
    let run = |cmd, schema| {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .args([cmd, "-a"])
            .arg(&a)
            .arg("-b")
            .arg(&b)
            .args(["--clip-output", schema])
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        String::from_utf8(result.stdout).unwrap()
    };
    assert_eq!(
        run("intersect", "bed6"),
        "c\t0\t20\tx\t10\t-\nc\t2\t18\tx\t10\t-\nc\t5\t10\tx\t10\t-\n"
    );
    assert_eq!(
        run("intersect", "bed12"),
        format!("{row}\nc\t2\t18\tx\t10\t-\t2\t16\t0\t2\t2,3,\t0,13,\n")
    );
    assert_eq!(
        run("intersect", "original").lines().last().unwrap(),
        format!("{row}\t5\t10")
    );
    fs::write(&b, "c\t2\t18\n").unwrap();
    assert_eq!(
        run("subtract", "bed12"),
        "c\t0\t2\tx\t10\t-\t1\t2\t0\t1\t2,\t0,\nc\t18\t20\tx\t10\t-\t18\t18\t0\t1\t2,\t0,\n"
    );
}
