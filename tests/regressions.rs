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

#[test]
fn vcf_overlap_is_preserved_across_execution_plans() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("a.bed"), "c\t99\t100\nc\t105\t106\n").unwrap();
    fs::write(
        dir.join("b.vcf"),
        "##fileformat=VCFv4.5\nc\t100\t.\tA\t<DEL>\t.\tPASS\tSVLEN=10\n",
    )
    .unwrap();
    for (policy, first, last) in [("pos", 1, 0), ("record", 1, 1), ("affected", 0, 1)] {
        let expected = format!("c\t99\t100\t{first}\nc\t105\t106\t{last}\n");
        for plan in ["endpoint", "indexed", "external"] {
            assert_eq!(
                output(
                    dir,
                    &[
                        "intersect",
                        "-a",
                        "a.bed",
                        "-b",
                        "b.vcf",
                        "-c",
                        "--algorithm",
                        plan,
                        "--variant-overlap",
                        policy
                    ]
                ),
                expected
            );
        }
        output(
            dir,
            &[
                "index",
                "-i",
                "b.vcf",
                "--variant-overlap",
                policy,
                "--output",
                "b.kint",
            ],
        );
        assert_eq!(
            output(
                dir,
                &["intersect", "-a", "a.bed", "--index", "b.kint", "-c"]
            ),
            expected
        );
    }
}

#[test]
fn aliases_survive_spilling_index_queries_and_reference_lookup() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("aliases"), "1\tNC_000001.11\n").unwrap();
    fs::write(dir.join("short.bed"), "1\t0\t1\n").unwrap();
    fs::write(dir.join("long.bed"), "NC_000001.11\t0\t1\n").unwrap();
    fs::write(dir.join("sizes"), "1\t8\n").unwrap();
    fs::write(dir.join("seq.fa"), ">1\nACTGACTG\n").unwrap();
    let check = |args: &[&str], expected: &str| {
        let mut args = args.to_vec();
        args.extend(["--aliases", "aliases"]);
        assert_eq!(output(dir, &args), expected);
    };
    check(
        &["sort", "-i", "short.bed", "--algorithm", "external"],
        "1\t0\t1\n",
    );
    check(
        &[
            "intersect",
            "-a",
            "short.bed",
            "-b",
            "long.bed",
            "-g",
            "sizes",
            "--algorithm",
            "external",
            "-c",
        ],
        "1\t0\t1\t1\n",
    );
    check(
        &["getfasta", "-fi", "seq.fa", "-bed", "long.bed", "-tab"],
        "NC_000001.11:0-1\tA\n",
    );
    output(
        dir,
        &[
            "index",
            "-i",
            "short.bed",
            "--output",
            "db",
            "--assembly",
            "build1",
        ],
    );
    check(
        &["query", "--index", "db", "--region", "NC_000001.11:0-1"],
        "1\t0\t1\n",
    );
    check(
        &["intersect", "-a", "long.bed", "--index", "db", "-c"],
        "NC_000001.11\t0\t1\t1\n",
    );
    assert!(
        !run(
            dir,
            &[
                "query",
                "--index",
                "db",
                "--region",
                "1:0-1",
                "--assembly",
                "build2"
            ]
        )
        .status
        .success()
    );
}

#[test]
fn refuses_conflicting_reference_metadata() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("aliases"), "1\tchr1\n").unwrap();
    fs::write(
        dir.join("a.sam"),
        "@SQ\tSN:1\tLN:100\tAS:ref1\nr\t0\t1\t1\t30\t1M\t*\t0\t0\tA\t*\n",
    )
    .unwrap();
    for header in [
        "@SQ\tSN:chr1\tLN:99\tAS:ref1",
        "@SQ\tSN:chr1\tLN:100\tAS:ref2",
    ] {
        fs::write(dir.join("b.sam"), format!("{header}\n")).unwrap();
        let out = run(
            dir,
            &[
                "intersect",
                "-a",
                "a.sam",
                "-b",
                "b.sam",
                "-c",
                "--aliases",
                "aliases",
            ],
        );
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("conflicting"));
    }
}

#[cfg(feature = "alignment")]
#[test]
fn canonical_names_match_across_reordered_binary_dictionaries() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("aliases"), "1\tchr1\n2\tchr2\n").unwrap();
    fs::write(dir.join("regions.bed"), "chr1\t0\t3\nchr2\t0\t3\n").unwrap();
    fs::write(dir.join("read.bed"), "1\t0\t3\n").unwrap();
    for sizes in ["1\t5\n2\t5\n", "2\t5\n1\t5\n"] {
        fs::write(dir.join("sizes"), sizes).unwrap();
        let bam = run(dir, &["bedtobam", "-i", "read.bed", "-g", "sizes"]);
        assert!(bam.status.success());
        fs::write(dir.join("read.bam"), bam.stdout).unwrap();
        for mut args in [
            vec!["multicov", "-bed", "regions.bed", "-bams", "read.bam"],
            vec!["coverage", "-counts", "-a", "regions.bed", "-b", "read.bam"],
        ] {
            args.extend(["--aliases", "aliases"]);
            assert_eq!(output(dir, &args), "chr1\t0\t3\t1\nchr2\t0\t3\t0\n");
        }
    }
}

#[test]
fn dictionary_order_controls_merge_and_multitrack_inputs() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("sizes"), "chr2\t2\nchr10\t2\n").unwrap();
    let ranges = "chr2\t0\t2\nchr10\t0\t2\n";
    fs::write(dir.join("ranges.bed"), ranges).unwrap();
    assert_eq!(
        output(dir, &["merge", "-i", "ranges.bed", "-g", "sizes"]),
        ranges
    );
    assert_eq!(
        output(
            dir,
            &[
                "multiinter",
                "-i",
                "ranges.bed",
                "ranges.bed",
                "-empty",
                "-g",
                "sizes"
            ]
        ),
        "chr2\t0\t2\t2\t1,2\t1\t1\nchr10\t0\t2\t2\t1,2\t1\t1\n"
    );
}
