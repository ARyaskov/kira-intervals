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

#[test]
fn sorted_signal_tiles_reuse_runs_and_project_bed12_moments() {
    if Command::new("bedGraphToBigWig").output().is_err() {
        assert!(std::env::var_os("KIRA_REQUIRE_BIGWIG_TEST_TOOLS").is_none());
        return;
    }
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("sizes"), "c\t30000\n").unwrap();
    fs::write(
        dir.join("track.bg"),
        "c\t0\t16384\t2\nc\t16385\t16392\t0\nc\t16396\t16404\t4\n",
    )
    .unwrap();
    assert!(
        Command::new("bedGraphToBigWig")
            .current_dir(dir)
            .args(["track.bg", "sizes", "track.bw"])
            .status()
            .unwrap()
            .success()
    );
    let a = "c\t16380\t16404\tfeature\t0\t+\t16380\t16404\t0\t2\t6,6\t0,18";
    let b = "c\t16385\t16386\tzero\t0\t+\t16385\t16386\t0\t1\t1\t0";
    let missing = "c\t16392\t16396\tmissing\t0\t+\t16392\t16396\t0\t1\t4\t0";
    fs::write(dir.join("a.bed"), format!("{a}\n{b}\n{missing}\n")).unwrap();
    let run = |sorted| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-intervals"));
        command.current_dir(dir).args([
            "signal",
            "-a",
            "a.bed",
            "-b",
            "track.bw",
            "-split",
            "--moments",
        ]);
        if sorted {
            command.arg("--sorted");
        }
        command.output().unwrap()
    };
    let reference = run(false);
    let cached = run(true);
    for result in [&reference, &cached] {
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    assert_eq!(reference.stdout, cached.stdout);
    let stdout = String::from_utf8(cached.stdout).unwrap();
    let rows = stdout.lines().collect::<Vec<_>>();
    assert_eq!(rows.len(), 3);
    let fields = rows[0].split('\t').skip(12).collect::<Vec<_>>();
    assert_eq!(&fields[..2], ["11", "32"]);
    for (i, expected) in [
        32.0 / 11.0,
        32.0 / 12.0,
        0.0,
        4.0,
        112.0 / 11.0 - (32.0_f64 / 11.0).powi(2),
    ]
    .into_iter()
    .enumerate()
    {
        assert!((fields[i + 2].parse::<f64>().unwrap() - expected).abs() < 1e-12);
    }
    assert_eq!(rows[1], format!("{b}\t1\t0\t0\t0\t0\t0\t0"));
    assert_eq!(rows[2], format!("{missing}\t0\t0\t.\t0\t.\t.\t."));
    fs::write(dir.join("a.bed"), format!("{b}\n{a}\n")).unwrap();
    assert!(!run(true).status.success());
    assert!(run(false).status.success());
}
