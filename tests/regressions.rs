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

#[test]
fn block_denominator_controls_breadth_mean_depth_and_histogram() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let a = "c\t0\t10\ttx\t0\t+\t0\t10\t0\t2\t2,2\t0,8";
    fs::write(dir.join("a.bed"), format!("{a}\n")).unwrap();
    fs::write(dir.join("b.bed"), "c\t0\t2\nc\t8\t9\nc\t3\t7\n").unwrap();
    let mut args = vec!["coverage", "-a", "a.bed", "-b", "b.bed", "-split"];
    assert_eq!(output(dir, &args), format!("{a}\t2\t3\t10\t0.3000000\n"));
    args.extend(["--denominator", "blocks"]);
    assert_eq!(output(dir, &args), format!("{a}\t2\t3\t4\t0.7500000\n"));
    args.push("-hist");
    assert_eq!(
        output(dir, &args),
        format!(
            "{a}\t0\t1\t4\t0.2500000\n{a}\t1\t3\t4\t0.7500000\nall\t0\t1\t4\t0.2500000\nall\t1\t3\t4\t0.7500000\n"
        )
    );
    args.pop();
    args.push("-mean");
    assert_eq!(output(dir, &args), format!("{a}\t0.7500000\n"));
    args.pop();
    args.push("-d");
    assert_eq!(
        output(dir, &args),
        format!("{a}\t1\t1\n{a}\t2\t1\n{a}\t9\t1\n{a}\t10\t0\n")
    );
}

#[test]
fn fragment_coverage_unions_overlapping_mates_and_preserves_gaps() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("regions.bed"), "c\t0\t20\nc\t10\t12\n").unwrap();
    let rows = [
        "a\t99\tc\t1\t60\t6M\t=\t5\t10\tAAAAAA\t*",
        "b\t99\tc\t1\t60\t2M\t=\t13\t14\tAA\t*",
        "a\t147\tc\t5\t60\t6M\t=\t1\t-10\tAAAAAA\t*",
        "b\t147\tc\t13\t60\t2M\t=\t1\t-14\tAA\t*",
    ];
    for ids in [[0, 1, 2, 3], [0, 2, 1, 3]] {
        fs::write(
            dir.join("pairs.sam"),
            format!("@SQ\tSN:c\tLN:20\n{}\n", ids.map(|i| rows[i]).join("\n")),
        )
        .unwrap();
        let mut args = vec![
            "coverage",
            "-a",
            "regions.bed",
            "-b",
            "pairs.sam",
            "--unit",
            "fragment",
        ];
        assert_eq!(
            output(dir, &args),
            "c\t0\t20\t2\t12\t20\t0.6000000\nc\t10\t12\t0\t0\t2\t0.0000000\n"
        );
        args.push("-mean");
        assert_eq!(
            output(dir, &args),
            "c\t0\t20\t0.7000000\nc\t10\t12\t0.0000000\n"
        );
        args.pop();
        args.pop();
        args.extend(["read", "-counts"]);
        assert_eq!(output(dir, &args), "c\t0\t20\t4\nc\t10\t12\t0\n");
        #[cfg(feature = "alignment")]
        assert_eq!(
            output(
                dir,
                &[
                    "multicov",
                    "-bed",
                    "regions.bed",
                    "-bams",
                    "pairs.sam",
                    "--unit",
                    "fragment"
                ]
            ),
            "c\t0\t20\t2\nc\t10\t12\t0\n"
        );
    }
}

#[test]
fn missing_mapq_and_alignment_flags_are_explicit() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("regions.bed"), "c\t0\t10\n").unwrap();
    let mut sam = String::from("@SQ\tSN:c\tLN:100\n");
    for (i, (flag, q)) in [
        (0, 30),
        (256, 30),
        (2048, 30),
        (512, 30),
        (1024, 30),
        (0, 255),
        (0, 5),
    ]
    .into_iter()
    .enumerate()
    {
        sam.push_str(&format!("r{i}\t{flag}\tc\t1\t{q}\t1M\t*\t0\t0\tA\t*\n"));
    }
    fs::write(dir.join("reads.sam"), sam).unwrap();
    let mut args = vec![
        "coverage",
        "-a",
        "regions.bed",
        "-b",
        "reads.sam",
        "-counts",
        "-q",
        "10",
        "--primary-only",
        "--exclude-duplicates",
        "--exclude-qcfail",
    ];
    assert_eq!(output(dir, &args), "c\t0\t10\t1\n");
    args.extend(["--missing-mapq", "include"]);
    assert_eq!(output(dir, &args), "c\t0\t10\t2\n");
    #[cfg(feature = "alignment")]
    {
        let mut args = vec![
            "multicov",
            "-bed",
            "regions.bed",
            "-bams",
            "reads.sam",
            "-q",
            "10",
        ];
        assert_eq!(output(dir, &args), "c\t0\t10\t3\n");
        args.extend(["-D", "-F", "--primary-only", "--missing-mapq", "include"]);
        assert_eq!(output(dir, &args), "c\t0\t10\t4\n");
    }
}

#[cfg(feature = "alignment")]
#[test]
fn multicov_split_threshold_uses_the_requested_convention() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("regions.bed"), "c\t0\t100\nc\t0\t5\n").unwrap();
    fs::write(
        dir.join("reads.sam"),
        "@SQ\tSN:c\tLN:100\nr\t0\tc\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*\n",
    )
    .unwrap();
    let mut args = vec![
        "multicov",
        "-bed",
        "regions.bed",
        "-bams",
        "reads.sam",
        "-split",
        "-f",
        "0.5",
    ];
    assert_eq!(output(dir, &args), "c\t0\t100\t0\nc\t0\t5\t1\n");
    args.push("--bedtools");
    assert_eq!(output(dir, &args), "c\t0\t100\t1\nc\t0\t5\t0\n");
    args.push("-r");
    assert_eq!(output(dir, &args), "c\t0\t100\t0\nc\t0\t5\t0\n");
}

#[test]
fn fragment_identity_includes_the_read_group() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("a.bed"), "c\t0\t10\n").unwrap();
    let args = [
        "coverage", "-a", "a.bed", "-b", "b.sam", "--unit", "fragment", "-counts",
    ];
    let sam = "@SQ\tSN:c\tLN:10\nread\t73\tc\t1\t60\t1M\t*\t0\t0\tA\t*\tRG:Z:first\nread\t73\tc\t2\t60\t1M\t*\t0\t0\tA\t*\tRG:Z:second\n";
    fs::write(dir.join("b.sam"), sam).unwrap();
    assert_eq!(output(dir, &args), "c\t0\t10\t2\n");
    fs::write(dir.join("b.sam"), sam.replace("second", "first")).unwrap();
    assert!(!run(dir, &args).status.success());
}

#[test]
fn fragment_memory_is_reused_when_groups_are_drained() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("a.bed"), "c\t0\t10\n").unwrap();
    let mut sam = String::from("@SQ\tSN:c\tLN:10\n");
    for id in 0..10 {
        sam.push_str(&format!(
            "r{id}\t99\tc\t1\t60\t2M\t=\t2\t3\tAA\t*\nr{id}\t147\tc\t2\t60\t2M\t=\t1\t-3\tAA\t*\n"
        ));
    }
    fs::write(dir.join("b.sam"), sam).unwrap();
    let mut args = vec![
        "coverage",
        "-a",
        "a.bed",
        "-b",
        "b.sam",
        "--unit",
        "fragment",
        "-counts",
        "--memory-limit",
        "5900",
    ];
    assert_eq!(output(dir, &args), "c\t0\t10\t10\n");
    *args.last_mut().unwrap() = "1024";
    assert!(!run(dir, &args).status.success());
}

#[cfg(feature = "alignment")]
#[test]
fn multicov_compatibility_compares_unknown_strands_literally() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("regions.bed"), "c\t0\t10\n").unwrap();
    fs::write(
        dir.join("reads.sam"),
        "@SQ\tSN:c\tLN:10\nr\t0\tc\t1\t60\t1M\t*\t0\t0\tA\t*\n",
    )
    .unwrap();
    let mut args = vec![
        "multicov",
        "-bed",
        "regions.bed",
        "-bams",
        "reads.sam",
        "-S",
    ];
    assert_eq!(output(dir, &args), "c\t0\t10\t0\n");
    args.push("--bedtools");
    assert_eq!(output(dir, &args), "c\t0\t10\t1\n");
}

#[test]
fn aggregation_preserves_small_terms_and_selects_middles() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(
        path.join("signals"),
        "a\t1e16\na\t1\na\t-1e16\nb\t9\nb\t2\nb\t-1\nb\t3\n",
    )
    .unwrap();
    assert_eq!(
        output(
            path,
            &[
                "groupby",
                "-i",
                "signals",
                "-g",
                "1",
                "-c",
                "2",
                "-o",
                "count,sum,mean,min,max,median"
            ]
        ),
        "a\t3\t1\t0.3333333333333333\t-10000000000000000\t10000000000000000\t1\nb\t4\t13\t3.25\t-1\t9\t2.5\n"
    );
    fs::write(path.join("a.bed"), "a\t0\t4\na\t4\t5\n").unwrap();
    fs::write(
        path.join("b.bed"),
        "a\t0\t1\t1e16\na\t1\t2\t1\na\t2\t3\t-1e16\n",
    )
    .unwrap();
    assert_eq!(
        output(
            path,
            &["map", "-a", "a.bed", "-b", "b.bed", "-c", "4", "-o", "sum"]
        ),
        "a\t0\t4\t1\na\t4\t5\t.\n"
    );
    fs::write(path.join("signals"), "a\tinf\n").unwrap();
    assert!(
        !run(path, &["groupby", "-i", "signals", "-g", "1", "-c", "2"])
            .status
            .success()
    );
}

#[test]
fn large_groups_use_constant_space_for_simple_statistics() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("signals"), "a\t3\n".repeat(5000)).unwrap();
    let args = [
        "groupby",
        "-i",
        "signals",
        "-g",
        "1",
        "-c",
        "2",
        "--memory-limit",
        "1024",
        "-o",
    ];
    assert_eq!(
        output(
            path,
            &[&args[..], &["count,sum,mean,min,max,distinct"]].concat()
        ),
        "a\t5000\t15000\t3\t3\t3\t3\n"
    );
    for op in ["median", "collapse"] {
        let failed = run(path, &[&args[..], &[op]].concat());
        assert!(!failed.status.success());
        assert!(String::from_utf8_lossy(&failed.stderr).contains("memory-limit"));
    }
}

#[test]
fn live_inputs_and_scratch_share_one_limit() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("a.bed"), "a\t1\t2\n".repeat(3)).unwrap();
    fs::write(d.join("b.bed"), "a\t1\t2\n".repeat(3)).unwrap();
    let pair = ["-a", "a.bed", "-b", "b.bed", "--memory-limit", "920"];
    for prefix in [
        &["jaccard"][..],
        &["coverage"],
        &["closest"],
        &["intersect", "-wa", "-wb", "-sortout"],
    ] {
        let args = [prefix, &pair].concat();
        let failed = run(d, &args);
        assert!(!failed.status.success(), "{args:?}");
        assert!(
            String::from_utf8_lossy(&failed.stderr).contains("memory-limit"),
            "{args:?} {:?}",
            failed.stderr
        );
        assert!(run(d, &args[..args.len() - 2]).status.success());
    }
    assert_eq!(
        output(d, &[&["coverage", "-counts"][..], &pair].concat()),
        "a\t1\t2\t3\n".repeat(3)
    );
    fs::write(d.join("a.bed"), "a\t1\t2\n".repeat(100)).unwrap();
    fs::write(d.join("b.bed"), "a\t1\t2\n").unwrap();
    assert_eq!(
        output(d, &[&["coverage"][..], &pair].concat()),
        "a\t1\t2\t1\t1\t1\t1.0000000\n".repeat(100)
    );
}

#[test]
fn aliases_and_group_storage_share_the_execution_budget() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("aliases"), "1\ta\n2\tb\n3\tc\n4\td\n").unwrap();
    fs::write(d.join("data"), "1\t2\n".repeat(45)).unwrap();
    let args = [
        "groupby",
        "-i",
        "data",
        "-g",
        "1",
        "-c",
        "2",
        "-o",
        "median",
        "--memory-limit",
        "1024",
    ];
    assert_eq!(output(d, &args), "1\t2\n");
    let err = run(d, &[&args[..], &["--aliases", "aliases"]].concat());
    assert!(!err.status.success());
    assert!(String::from_utf8_lossy(&err.stderr).contains("memory-limit"));
}
