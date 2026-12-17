#![cfg(feature = "bigwig")]
use std::{fs, process::Command};
#[test]
fn native_integral_clips_edges_and_distinguishes_uncovered_from_zero() {
    if Command::new("bedGraphToBigWig").output().is_err() {
        eprintln!("skipping BigWig fixture creation: bedGraphToBigWig unavailable");
        return;
    }
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("sizes"), "c\t100\n").unwrap();
    let graph = "c\t0\t4\t2\nc\t5\t7\t-1\nc\t8\t10\t0\n";
    fs::write(d.join("track.bg"), graph).unwrap();
    assert!(
        Command::new("bedGraphToBigWig")
            .current_dir(d)
            .args(["track.bg", "sizes", "track.bw"])
            .status()
            .unwrap()
            .success()
    );
    fs::write(d.join("a.bed"), "c\t1\t9\nc\t4\t5\nc\t8\t10\nc\t6\t6\n").unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d)
            .env("PATH", "")
            .args(["signal", "-a", "a.bed", "-b", "track.bw"])
            .output()
            .unwrap()
    };
    let r = run();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(r.stdout,b"c\t1\t9\t6\t4\t0.6666666666666666\t0.5\nc\t4\t5\t0\t0\t.\t0\nc\t8\t10\t2\t0\t0\t0\nc\t6\t6\t0\t0\t.\t.\n");
    fs::write(d.join("a.bed"), "c\t90\t101\n").unwrap();
    assert!(!run().status.success());
}
