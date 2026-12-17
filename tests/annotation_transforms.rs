use std::{fs, process::Command};

#[test]
fn annotation_transforms_default_to_geometry_and_keep_models_rigid() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("model.gff3");
    let sizes = dir.path().join("genome.sizes");
    let source = "c\ttest\tCDS\t6\t9\t.\t+\t0\tID=coding;Parent=t\n\
c\ttest\tmRNA\t5\t12\t.\t+\t.\tID=t;Parent=g\n\
c\ttest\tgene\t4\t15\t.\t+\t.\tID=g\n";
    fs::write(&path, source).unwrap();
    fs::write(&sizes, "c\t50\n").unwrap();
    let run = |command, flags: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .args([command, "-i"])
            .arg(&path)
            .arg("-g")
            .arg(&sizes)
            .args(flags)
            .output()
            .unwrap()
    };
    let flank = run("flank", &["-b", "1"]);
    assert!(flank.status.success());
    let flanks = String::from_utf8(flank.stdout).unwrap();
    assert!(flanks.starts_with("c\t4\t5\t.\t0\t+\nc\t9\t10\t.\t0\t+\n"));
    let raw = run("flank", &["-b", "1", "--annotation-output", "raw"]);
    assert!(raw.status.success());
    assert!(
        String::from_utf8_lossy(&raw.stdout).contains("\tCDS\t5\t5\t.\t+\t0\tID=coding;Parent=t")
    );
    let shift = run("shift", &["-s", "3", "--annotation-output", "model"]);
    assert!(
        shift.status.success(),
        "{}",
        String::from_utf8_lossy(&shift.stderr)
    );
    let moved = String::from_utf8(shift.stdout).unwrap();
    assert_eq!(
        moved,
        source
            .replace("\t6\t9\t", "\t9\t12\t")
            .replace("\t5\t12\t", "\t8\t15\t")
            .replace("\t4\t15\t", "\t7\t18\t")
    );
    fs::write(&path, moved).unwrap();
    let verify = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(["transcripts", "-i"])
        .arg(&path)
        .output()
        .unwrap();
    assert!(verify.status.success());
    let clipped = run("shift", &["-s", "-20", "--annotation-output", "model"]);
    assert!(!clipped.status.success());
    assert!(clipped.stdout.is_empty());
    let shuffled = run("shuffle", &["-seed", "12", "--annotation-output", "model"]);
    assert!(shuffled.status.success());
    let shuffled = String::from_utf8(shuffled.stdout).unwrap();
    let starts = shuffled
        .lines()
        .map(|row| row.split('\t').nth(3).unwrap().parse::<u64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!((starts[0] - starts[2], starts[1] - starts[2]), (2, 1));
}
