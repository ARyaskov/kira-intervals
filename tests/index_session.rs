use kira_intervals::{
    Interval,
    formats::{Format, parse_record},
    persistent::{IndexBuilder, PersistentIndex, SectionedIndex},
};
use std::{fs, path::Path, process::Command};

fn rows(text: &str) -> Vec<kira_intervals::Record> {
    text.lines()
        .map(|line| parse_record(line, Format::Bed).unwrap().unwrap())
        .collect()
}

#[test]
fn full_open_checks_endpoint_validation_within_budget() {
    let t = tempfile::tempdir().unwrap();
    let path = t.path().join("db");
    let builder = IndexBuilder::new().with_endpoints();
    builder
        .build(
            &path,
            &rows("c\t0\t2\nc\t0\t0\nc\t2\t3\nc\t2\t18446744073709551615"),
        )
        .unwrap();
    let size = fs::metadata(&path).unwrap().len() as usize;
    let db = PersistentIndex::open_with_limit(&path, size).unwrap();
    assert_eq!(db.count("c", Interval::new(0, u64::MAX).unwrap()), 3);

    builder
        .build(&path, &rows("c\t0\t10\nc\t2\t3\nc\t4\t4"))
        .unwrap();
    let size = fs::metadata(&path).unwrap().len() as usize;
    let err = PersistentIndex::open_with_limit(&path, size)
        .err()
        .expect("nonmonotone ends need validation scratch");
    assert!(err.to_string().contains("endpoint validation scratch"));
    let db = PersistentIndex::open_with_limit(&path, size + 16).unwrap();
    assert_eq!(db.count("c", Interval::new(2, 3).unwrap()), 2);
}

fn command(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn sectioned_queries_match_full_queries_and_detect_local_and_global_corruption() {
    let t = tempfile::tempdir().unwrap();
    let dir = t.path();
    let path = dir.join("db");
    let input = rows("b\t1\t3\tfirst\na\t0\t10\tlong\nb\t1\t2\tsecond\na\t4\t5\tshort");
    let builder = IndexBuilder::new()
        .with_format(Format::Bed)
        .with_endpoints();
    builder.build_sectioned(&path, &input).unwrap();
    builder.build(dir.join("full"), &input).unwrap();
    let full = PersistentIndex::open(dir.join("full")).unwrap();
    let mut index = SectionedIndex::open_with_limit(&path, 1024).unwrap();
    assert_eq!(index.record_count(), 4);
    assert_eq!(index.contig_names().collect::<Vec<_>>(), ["a", "b"]);
    assert!(index.load("missing").unwrap().is_none());
    index.validate_all().unwrap();
    for name in ["a", "b"] {
        let block = index.load(name).unwrap().unwrap();
        for start in 0..=10 {
            for stop in start..=11 {
                let span = Interval::new(start, stop).unwrap();
                assert_eq!(block.count(name, span), full.count(name, span));
                assert!(
                    block
                        .query(name, span)
                        .map(|hit| hit.payload)
                        .eq(full.query(name, span).map(|hit| hit.payload))
                );
            }
        }
    }
    let args = ["query", "--index", "db", "--sectioned", "--region"];
    let query = |region| command(dir, &[&args[..], &[region]].concat());
    let b = query("b:0-3");
    assert!(b.status.success(), "{}", String::from_utf8_lossy(&b.stderr));
    assert_eq!(b.stdout, b"b\t1\t3\tfirst\nb\t1\t2\tsecond\n");
    let inspect = command(dir, &["inspect", "--sectioned", "--index", "db"]);
    assert!(inspect.status.success());
    assert!(String::from_utf8_lossy(&inspect.stdout).contains("records\t4\n"));

    let original = fs::read(&path).unwrap();
    let dir_offset = u64::from_le_bytes(original[8..16].try_into().unwrap()) as usize;
    let a_offset = u64::from_le_bytes(
        original[dir_offset + 32..dir_offset + 40]
            .try_into()
            .unwrap(),
    ) as usize;
    let mut bad = original.clone();
    bad[a_offset + 110] ^= 1;
    fs::write(&path, &bad).unwrap();
    assert_eq!(query("b:0-3").stdout, b.stdout);
    let broken = query("a:0-10");
    assert!(!broken.status.success() && broken.stdout.is_empty());
    assert!(
        !command(dir, &["inspect", "--sectioned", "--index", "db"])
            .status
            .success()
    );
    bad = original.clone();
    bad[dir_offset + 64] ^= 1;
    fs::write(&path, &bad).unwrap();
    let broken = query("b:0-3");
    assert!(!broken.status.success() && broken.stdout.is_empty());
    // The block and directory checksums can agree while geometry is invalid.
    // Validation must still reject forged subtree metadata.
    bad = original;
    let integer = |at| u64::from_le_bytes(bad[at..at + 8].try_into().unwrap()) as usize;
    let start = a_offset + integer(a_offset + 40);
    let end = a_offset + integer(dir_offset + 40);
    bad[start + 16..start + 24].fill(255);
    let mut block_hash = crc32fast::Hasher::new();
    block_hash.update(&bad[a_offset..a_offset + 92]);
    block_hash.update(&bad[a_offset + 96..end]);
    let checksum = block_hash.finalize().to_le_bytes();
    bad[a_offset + 92..a_offset + 96].copy_from_slice(&checksum);
    bad[dir_offset + 56..dir_offset + 60].copy_from_slice(&checksum);
    let mut dir_hash = crc32fast::Hasher::new();
    dir_hash.update(&bad[..24]);
    dir_hash.update(&bad[dir_offset..]);
    bad[24..28].copy_from_slice(&dir_hash.finalize().to_le_bytes());
    fs::write(&path, &bad).unwrap();
    let broken = query("a:0-10");
    assert!(!broken.status.success() && broken.stdout.is_empty());
    assert!(String::from_utf8_lossy(&broken.stderr).contains("subtree maximum"));
}

#[test]
fn sectioned_cli_verifies_shared_projection_metadata() {
    let t = tempfile::tempdir().unwrap();
    let dir = t.path();
    fs::write(
        dir.join("input"),
        "##contig=<ID=a,length=10>\n1\t3\t.\tAC\tA\t.\tPASS\t.\n",
    )
    .unwrap();
    fs::write(dir.join("aliases"), "1\ta\n").unwrap();
    let result = command(
        dir,
        &[
            "index",
            "-i",
            "input",
            "--format",
            "vcf",
            "--variant-overlap",
            "affected",
            "--aliases",
            "aliases",
            "--sectioned",
            "--output",
            "db",
        ],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let query = [
        "query",
        "--sectioned",
        "--index",
        "db",
        "--region",
        "1:0-10",
        "--bed",
    ];
    assert!(!command(dir, &query).status.success());
    let verified = command(dir, &[&query[..], &["--aliases", "aliases"]].concat());
    assert!(verified.status.success());
    assert_eq!(verified.stdout, b"a\t3\t4\n");
    let bad = command(
        dir,
        &[
            &query[..],
            &["--aliases", "aliases", "--variant-overlap", "pos"],
        ]
        .concat(),
    );
    assert!(!bad.status.success() && bad.stdout.is_empty());
    let index = SectionedIndex::open_with_limit(dir.join("db"), 4096).unwrap();
    assert_eq!(
        index.metadata().reference_lengths().collect::<Vec<_>>(),
        [("a", 10)]
    );
}
