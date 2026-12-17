use std::{fs, path::Path, process::Command};

fn run(path: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(args)
        .current_dir(path)
        .output()
        .unwrap()
}

fn output(path: &Path, args: &[&str]) -> String {
    let result = run(path, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn hash_prefixed_sam_names_survive_text_iteration() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("reads.sam"), "@SQ\tSN:chr1\tLN:10\nr\t0\tchr1\t1\t20\t1M\t*\t0\t0\tA\t*\n#r\t0\tchr1\t1\t20\t1M\t*\t0\t0\tA\t*\n").unwrap();
    assert_eq!(
        output(path, &["convert", "-i", "reads.sam"]),
        "chr1\t0\t1\nchr1\t0\t1\n"
    );
    fs::write(path.join("queries.bed"), "# comment\nchr1\t0\t1\n").unwrap();
    assert_eq!(
        output(
            path,
            &[
                "coverage",
                "-a",
                "queries.bed",
                "-b",
                "reads.sam",
                "-counts"
            ]
        ),
        "chr1\t0\t1\t2\n"
    );
}

#[test]
fn genome_depth_excludes_deletions_and_optionally_skips() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("sizes"), "c\t14\n").unwrap();
    fs::write(
        path.join("a.sam"),
        "@SQ\tSN:c\tLN:14\nr\t0\tc\t1\t60\t1H1S2M1I1=3D2X3N3M1H\t*\t0\t0\tAAAAAAAAAA\t*\n",
    )
    .unwrap();
    for (flags, expected) in [
        (vec![], "c\t0\t3\t1\nc\t3\t6\t0\nc\t6\t14\t1\n"),
        (
            vec!["-split"],
            "c\t0\t3\t1\nc\t3\t6\t0\nc\t6\t8\t1\nc\t8\t11\t0\nc\t11\t14\t1\n",
        ),
        (vec!["-ignoreD"], "c\t0\t14\t1\n"),
        (
            vec!["-split", "-ignoreD"],
            "c\t0\t8\t1\nc\t8\t11\t0\nc\t11\t14\t1\n",
        ),
    ] {
        let mut args = vec!["genomecov", "-i", "a.sam", "-g", "sizes", "-bga"];
        args.extend_from_slice(&flags);
        assert_eq!(output(path, &args), expected);
        #[cfg(feature = "alignment")]
        {
            let mut args = vec!["genomecov", "-ibam", "a.sam", "-bga"];
            args.extend_from_slice(&flags);
            assert_eq!(output(path, &args), expected);
        }
    }
}
