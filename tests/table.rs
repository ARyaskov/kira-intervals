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
fn table_geometry_round_trips_with_explicit_coordinates() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let bed = "chr7\t0\t3\t.\t0\t-\n";
    fs::write(d.join("a"), bed).unwrap();
    for (flavor, header) in [
        ("bioframe", "chrom\tstart\tend\tstrand"),
        ("pyranges", "Chromosome\tStart\tEnd\tStrand"),
    ] {
        for (coordinates, start) in [("bed", 0), ("hts", 1)] {
            let text = run(
                d,
                &[
                    "table",
                    "-i",
                    "a",
                    "--from",
                    "bed",
                    "--to",
                    flavor,
                    "--coordinates",
                    coordinates,
                ],
            );
            assert_eq!(text, format!("{header}\nchr7\t{start}\t3\t-\n"));
            fs::write(d.join("t"), text).unwrap();
            assert_eq!(
                run(
                    d,
                    &[
                        "table",
                        "-i",
                        "t",
                        "--to",
                        "bed",
                        "--from",
                        flavor,
                        "--coordinates",
                        coordinates
                    ]
                ),
                bed
            );
        }
    }
}
#[test]
fn table_checks_schema_and_uses_named_columns() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let args = [
        "table",
        "-i",
        "t",
        "--from",
        "bioframe",
        "--to",
        "bed",
        "--coordinates",
        "hts",
    ];
    fs::write(d.join("t"), "end\textra\tchrom\tstart\n7\tx\tz\t7\n").unwrap();
    assert_eq!(run(d, &args), "z\t6\t7\n");
    for bad in [
        "chrom\tstart\tstart\n",
        "chrom\tstart\tend\nx\t0\t10\n",
        "chrom\tstart\tend\nx\t1\n",
    ] {
        fs::write(d.join("t"), bad).unwrap();
        assert!(!output(d, &args).status.success());
    }
}
