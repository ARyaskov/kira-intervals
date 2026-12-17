use std::{fs, process::Command};
#[test]
fn tracks_merge_self_overlaps_and_reject_ambiguous_signal() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let run = |cmd: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d)
            .args([cmd, "-i", "a.bed", "b.bed", "--memory-limit", "2048"])
            .output()
            .unwrap()
    };
    fs::write(d.join("a.bed"), "c\t1\t5\t1\nc\t2\t3\t2\nc\t5\t7\t3\n").unwrap();
    fs::write(d.join("b.bed"), "c\t3\t4\t4\nc\t4\t5\t5\n").unwrap();
    let r = run("multiinter");
    assert!(r.status.success());
    assert_eq!(
        r.stdout,
        b"c\t1\t3\t1\t1\t1\t0\nc\t3\t5\t2\t1,2\t1\t1\nc\t5\t7\t1\t1\t1\t0\n"
    );
    assert!(!run("unionbedg").status.success());
    fs::write(d.join("a.bed"), "c\t0\t4\t1\nc\t4\t5\t2\n").unwrap();
    assert_eq!(
        run("unionbedg").stdout,
        b"c\t0\t3\t1\t0\nc\t3\t4\t1\t4\nc\t4\t5\t2\t5\n"
    );
    fs::write(d.join("a.bed"), "c\t0\t4\t1\n".repeat(5000)).unwrap();
    assert!(run("multiinter").status.success());
    fs::write(d.join("a.bed"), "c\t5\t8\t1\nc\t3\t4\t1\n").unwrap();
    assert!(!run("multiinter").status.success());
}
