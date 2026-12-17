use std::{
    fmt::Write,
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(path: &Path, options: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(path)
        .args(options)
        .output()
        .unwrap()
}

fn pass(path: &Path, options: &[&str]) -> Vec<u8> {
    let result = run(path, options);
    assert!(
        result.status.success(),
        "{options:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result.stdout
}

#[test]
fn paged_query_and_batch_preserve_long_intervals_and_repeated_ties() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut rows = String::from("c\t0\t80000\tlong\n");
    for i in 0..6000 {
        writeln!(rows, "c\t{}\t{}\t{}", i * 8 + 2, i * 8 + 5, i).unwrap();
    }
    for i in 0..300 {
        writeln!(rows, "c\t47994\t47997\ttie{i}").unwrap();
    }
    writeln!(rows, "d\t7\t8\tlater").unwrap();
    fs::write(path.join("source.bed"), rows).unwrap();
    fs::write(path.join("aliases"), "chrC\tc\n").unwrap();
    fs::write(path.join("manifest"), "kira-intervals-batch\t1\nx\tcount\tchrC:47994-47995\ny\tquery\tchrC:47994-47995\nz\texists\tchrC:80000-80001\nw\tquery\td:0-10\nv\tquery\tchrC:60000-60001\n").unwrap();

    pass(
        path,
        &[
            "index",
            "-i",
            "source.bed",
            "--output",
            "legacy",
            "--sectioned",
        ],
    );
    pass(
        path,
        &[
            "index",
            "-i",
            "source.bed",
            "--output",
            "paged",
            "--sectioned",
            "--section-page-bytes",
            "8192",
        ],
    );
    let ordinary = pass(
        path,
        &[
            "query",
            "--sectioned",
            "--index",
            "legacy",
            "--region",
            "c:47994-47995",
        ],
    );
    assert_eq!(ordinary.split(|&c| c == b'\n').count(), 303);
    let options = [
        "query",
        "--sectioned",
        "--index",
        "paged",
        "--region",
        "chrC:47994-47995",
        "--aliases",
        "aliases",
        "--memory-limit",
        "64K",
    ];
    assert_eq!(pass(path, &options), ordinary);
    assert!(
        !run(
            path,
            &[
                "query",
                "--sectioned",
                "--index",
                "legacy",
                "--region",
                "c:47994-47995",
                "--memory-limit",
                "64K"
            ]
        )
        .status
        .success()
    );

    let legacy = pass(
        path,
        &[
            "batch",
            "--sectioned",
            "--index",
            "legacy",
            "--manifest",
            "manifest",
            "--aliases",
            "aliases",
            "--framed",
        ],
    );
    let paged = pass(
        path,
        &[
            "batch",
            "--sectioned",
            "--index",
            "paged",
            "--manifest",
            "manifest",
            "--aliases",
            "aliases",
            "--framed",
            "--memory-limit",
            "64K",
        ],
    );
    assert_eq!(legacy, paged);
    assert!(paged.starts_with(b"x\tcount\t302\nx\tcomplete\ny\thit\tc\t0\t80000\tlong\n"));
    assert_eq!(
        paged
            .windows(b"y\tcomplete\n".len())
            .filter(|w| *w == b"y\tcomplete\n")
            .count(),
        1
    );
    assert!(paged.ends_with(b"z\texists\t0\nz\tcomplete\nw\thit\td\t7\t8\tlater\nw\tcomplete\nv\thit\tc\t0\t80000\tlong\nv\tcomplete\n"));

    pass(
        path,
        &[
            "inspect",
            "--sectioned",
            "--index",
            "paged",
            "--verify-source",
            "source.bed",
            "--memory-limit",
            "64K",
        ],
    );
}

#[test]
fn selected_page_is_validated_before_emission() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    fs::write(path.join("a.bed"), b"c\t0\t100\n").unwrap();
    pass(
        path,
        &[
            "index",
            "-i",
            "a.bed",
            "--output",
            "paged",
            "--sectioned",
            "--section-page-bytes",
            "1024",
        ],
    );
    let mut bytes = fs::read(path.join("paged")).unwrap();
    let directory = u64::from_le_bytes(bytes[8..16].try_into().unwrap()) as usize;
    let first_data = directory + 64;
    let page_start =
        u64::from_le_bytes(bytes[first_data..first_data + 8].try_into().unwrap()) as usize;
    bytes[page_start + 40] ^= 1;
    fs::write(path.join("paged"), bytes).unwrap();
    let fail = run(
        path,
        &[
            "query",
            "--sectioned",
            "--index",
            "paged",
            "--region",
            "c:0-100",
        ],
    );
    assert!(!fail.status.success());
    assert!(fail.stdout.is_empty());
}

#[test]
fn sparse_query_prunes_directory_despite_leading_long_interval() {
    use kira_intervals::{
        Interval, Record, Strand,
        formats::Format,
        persistent::{IndexBuilder, SectionedIndex},
    };
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("index");
    let make = |start, end| Record {
        contig: "c".to_owned(),
        interval: Interval::new(start, end).unwrap(),
        strand: Strand::Unknown,
        payload: format!("c\t{start}\t{end}\t{}", "x".repeat(192)),
    };
    let mut rows = vec![make(0, 100_001)];
    rows.extend((1..=10_000).map(|i| make(10 * i, 10 * i + 1)));
    IndexBuilder::new()
        .with_format(Format::Bed)
        .build_paged(&path, &rows, 1024)
        .unwrap();
    let index = SectionedIndex::open_with_limit(&path, usize::MAX).unwrap();
    let region = Interval::new(100_000, 100_001).unwrap();
    assert!(index.query_pages("c", region).len() > 1_000);
    let mut cursor = index.candidate_pages("c", region);
    assert_eq!(index.next_page(&mut cursor), Some(1));
    let last = index.query_pages("c", region).end - 1;
    assert_eq!(index.next_page(&mut cursor), Some(last));
    assert_eq!(index.next_page(&mut cursor), None);
    assert!(
        cursor.examined() < 100,
        "examined {} nodes",
        cursor.examined()
    );
}
