use std::{fs, process::Command};
#[test]
fn blocked_hits_reuse_geometry_and_keep_fraction_filters() {
    let d = tempfile::tempdir().unwrap();
    fs::write(
        d.path().join("a.bed"),
        "c\t0\t10\nc\t1\t4\nc\t4\t8\nc\t8\t9\n",
    )
    .unwrap();
    fs::write(
        d.path().join("b.bed"),
        "c\t0\t10\tt\t1\t+\t0\t10\t0\t2\t2,2\t0,8\n",
    )
    .unwrap();
    fs::write(
        d.path().join("b.sam"),
        "@SQ\tSN:c\tLN:20\nr\t0\tc\t1\t60\t2M6N2M\t*\t0\t0\tAAAA\t*\n",
    )
    .unwrap();
    for b in ["b.bed", "b.sam"] {
        for flags in [&[][..], &["-sorted"], &["--algorithm", "external"]] {
            let r = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                .current_dir(d.path())
                .args([
                    "intersect",
                    "-a",
                    "a.bed",
                    "-b",
                    b,
                    "-split",
                    "-c",
                    "-F",
                    "0.25",
                ])
                .args(flags)
                .output()
                .unwrap();
            assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
            assert_eq!(
                r.stdout,
                b"c\t0\t10\t1\nc\t1\t4\t1\nc\t4\t8\t0\nc\t8\t9\t1\n"
            );
        }
        let r = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d.path())
            .args([
                "subtract", "-a", "a.bed", "-b", b, "-split", "-A", "-F", "0.5",
            ])
            .output()
            .unwrap();
        assert!(r.status.success());
        assert_eq!(r.stdout, b"c\t1\t4\nc\t4\t8\nc\t8\t9\n");
    }
}
