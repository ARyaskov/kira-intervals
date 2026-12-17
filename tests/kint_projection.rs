use kira_intervals::{
    formats::{Format, parse_record},
    persistent::{IndexBuilder, PersistentIndex},
};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn ok(dir: &Path, args: &[&str]) -> String {
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

fn rejects(dir: &Path, args: &[&str], message: &str) {
    let result = run(dir, args);
    assert!(
        !result.status.success() && result.stdout.is_empty(),
        "{args:?}"
    );
    let text = String::from_utf8_lossy(&result.stderr);
    assert!(text.contains(message), "{args:?}: {text}");
}

#[test]
fn vcf_policy_and_unobserved_reference_lengths_survive_indexing() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let header = "##contig=<ID=z,length=90>\n##contig=<ID=c,length=20>\n";
    let row = "c\t5\t.\tAT\tA\t.\tPASS\t.\n";
    fs::write(d.join("b.vcf"), format!("{header}{row}")).unwrap();
    fs::write(d.join("a.vcf"), "c\t5\t.\tA\tAG\t.\tPASS\t.\n").unwrap();
    fs::write(d.join("jobs"), "kira-intervals-batch\t1\nx\tcount\tc:4-5\n").unwrap();
    let join = ["intersect", "-a", "a.vcf", "--index", "db", "-c"];
    for (mode, count, span) in [
        ("record", 1, "c\t4\t6\n"),
        ("affected", 0, "c\t5\t6\n"),
        ("pos", 1, "c\t4\t5\n"),
    ] {
        ok(
            d,
            &[
                "index",
                "-i",
                "b.vcf",
                "--output",
                "db",
                "--variant-overlap",
                mode,
            ],
        );
        let inspect = ok(d, &["inspect", "--index", "db", "--verify-source", "b.vcf"]);
        assert!(inspect.contains(
            "index_version\t4\nprojection_version\t1\ncoordinates\tzero-based-half-open-u64\n"
        ));
        assert!(inspect.contains(&format!("variant_overlap\t{mode}\n")));
        assert!(inspect.contains("reference_length\tc\t20\nreference_length\tz\t90\n"));
        assert_eq!(
            ok(d, &["query", "--index", "db", "--region", "c:0-9", "--bed"]),
            span
        );
        assert_eq!(
            ok(d, &join),
            ok(
                d,
                &[
                    "intersect",
                    "-a",
                    "a.vcf",
                    "-b",
                    "b.vcf",
                    "-c",
                    "--variant-overlap",
                    mode
                ]
            )
        );
        assert_eq!(
            ok(d, &["batch", "--index", "db", "--manifest", "jobs"]),
            format!("x\t{count}\n")
        );
        let other = if mode == "record" { "pos" } else { "record" };
        for prefix in [
            &join[..],
            &["query", "--index", "db", "--region", "c:0-9"],
            &["batch", "--index", "db", "--manifest", "jobs"],
            &["inspect", "--index", "db"],
        ] {
            rejects(
                d,
                &[prefix, &["--variant-overlap", other]].concat(),
                "--variant-overlap",
            );
        }
    }
    rejects(d, &[&join[..], &["--b-format", "bed"]].concat(), "format");
    fs::write(d.join("a.vcf"), format!("##contig=<ID=z,length=91>\n{row}")).unwrap();
    rejects(d, &join, "conflicting reference lengths");
}

#[test]
fn tsv_projection_and_alias_fingerprint_are_checked_before_queries() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("a.tsv"), "x\t4\t1\t9\t+\n").unwrap();
    fs::write(d.join("aliases"), "1\tc\n2\td\n").unwrap();
    ok(
        d,
        &[
            "index",
            "-i",
            "a.tsv",
            "--columns",
            "3,2,4,5",
            "--aliases",
            "aliases",
            "--output",
            "db",
        ],
    );
    let info = ok(d, &["inspect", "--index", "db"]);
    assert!(info.contains("columns\t3,2,4,5\nalias_count\t2\n"));
    let query = ["query", "--index", "db", "--region", "1:5-6", "--bed"];
    rejects(d, &query, "--aliases");
    let aliased = [&query[..], &["--aliases", "aliases"]].concat();
    fs::write(d.join("aliases"), "2\td\n1\tc\n").unwrap();
    assert_eq!(ok(d, &aliased), "c\t4\t9\n");
    let join = [
        "intersect",
        "-a",
        "a.tsv",
        "--index",
        "db",
        "-c",
        "-s",
        "--aliases",
        "aliases",
    ];
    assert_eq!(ok(d, &join), "x\t4\t1\t9\t+\t1\n");
    rejects(
        d,
        &[&join[..], &["--columns", "3,2,4"]].concat(),
        "--columns",
    );
    fs::write(d.join("aliases"), "2\td\n1\tz\n").unwrap();
    rejects(d, &aliased, "--aliases");
}

#[test]
fn legacy_projection_is_unknown_and_stored_coordinates_remain_queryable() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let row = "c\t5\t.\tAT\tA\t.\tPASS\t.";
    let records = [parse_record(row, Format::Vcf).unwrap().unwrap()];
    for (version, builder) in [
        (1, IndexBuilder::new()),
        (2, IndexBuilder::new().with_format(Format::Vcf)),
        (
            3,
            IndexBuilder::new()
                .with_format(Format::Vcf)
                .with_endpoints(),
        ),
    ] {
        builder.build(d.join("db"), &records).unwrap();
        let info = ok(d, &["inspect", "--index", "db"]);
        assert!(info.contains(&format!(
            "index_version\t{version}\nprojection_version\tunknown\n"
        )));
        let query = ["query", "--index", "db", "--region", "c:5-6"];
        assert_eq!(ok(d, &query), format!("{row}\n"));
        rejects(
            d,
            &[&query[..], &["--variant-overlap", "record"]].concat(),
            "unknown",
        );
    }
}

#[test]
fn checksummed_but_invalid_projection_is_rejected() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(
        d.join("b.vcf"),
        "##contig=<ID=c,length=20>\n##contig=<ID=d,length=30>\n",
    )
    .unwrap();
    ok(d, &["index", "-i", "b.vcf", "--output", "db"]);
    let bytes = fs::read(d.join("db")).unwrap();
    for (pos, value) in [
        (104, 2),
        (106, 2),
        (107, 0),
        (108, 1),
        (120, 1),
        (152, 255),
        (160, 255),
        (176, 255),
        (193, b'c'),
        (194, 1),
    ] {
        let mut changed = bytes.clone();
        changed[pos] = value;
        let mut hasher = crc32fast::Hasher::new();
        hasher.update(&changed[..92]);
        hasher.update(&changed[96..]);
        changed[92..96].copy_from_slice(&hasher.finalize().to_le_bytes());
        fs::write(d.join("bad"), changed).unwrap();
        assert!(PersistentIndex::open(d.join("bad")).is_err(), "byte {pos}");
    }
}
