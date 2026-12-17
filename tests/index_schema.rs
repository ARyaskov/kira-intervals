use std::{fs, path::Path, process::Command};

use kira_intervals::{
    formats::{Format, parse_record},
    persistent::{IndexBuilder, PersistentIndex},
};

fn run(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn stdout(dir: &Path, args: &[&str]) -> Vec<u8> {
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result.stdout
}

#[test]
fn indexed_outer_joins_keep_the_text_schema_on_hits_and_misses() {
    let workspace = tempfile::tempdir().unwrap();
    let dir = workspace.path();
    fs::write(dir.join("a.bed"), "chr1\t4\t7\nchr1\t20\t23\n").unwrap();
    for (path, format, payload, null) in [
        (
            "b.bed",
            Format::Bed,
            "chr1\t5\t8\tfeature\t9\t+",
            ".\t-1\t-1\t.\t-1\t.",
        ),
        (
            "b.gff3",
            Format::Gff,
            "chr1\tannotation\tgene\t6\t8\t.\t+\t.\tID=feature",
            ".\t.\t.\t-1\t-1\t.\t.\t.\t.",
        ),
    ] {
        fs::write(dir.join(path), format!("{payload}\n")).unwrap();
        stdout(dir, &["index", "-i", path, "--output", "b.kint"]);
        let index = PersistentIndex::open(dir.join("b.kint")).unwrap();
        assert_eq!(index.schema(), Some((format, payload.split('\t').count())));
        for mode in ["-wao", "-loj"] {
            let (hit, miss) = if mode == "-wao" {
                ("\t2", "\t0")
            } else {
                ("", "")
            };
            let expected = format!("chr1\t4\t7\t{payload}{hit}\nchr1\t20\t23\t{null}{miss}\n");
            assert_eq!(
                stdout(
                    dir,
                    &["intersect", "-a", "a.bed", "--index", "b.kint", mode]
                ),
                expected.as_bytes()
            );
            assert_eq!(
                stdout(dir, &["intersect", "-a", "a.bed", "-b", path, mode]),
                expected.as_bytes()
            );
        }
    }
}

#[test]
fn legacy_and_mixed_width_indexes_still_support_query_and_count() {
    let workspace = tempfile::tempdir().unwrap();
    let dir = workspace.path();
    let payload = "chr1\t5\t8\tfeature\t9\t+";
    fs::write(dir.join("a.bed"), "chr1\t4\t7\nchr1\t20\t23\n").unwrap();
    let record = parse_record(payload, Format::Bed).unwrap().unwrap();
    IndexBuilder::new()
        .build(dir.join("v1.kint"), &[record])
        .unwrap();
    assert_eq!(
        PersistentIndex::open(dir.join("v1.kint")).unwrap().schema(),
        None
    );
    fs::write(dir.join("mixed.bed"), format!("{payload}\nchr1\t25\t26\n")).unwrap();
    stdout(dir, &["index", "-i", "mixed.bed", "--output", "mixed.kint"]);
    assert_eq!(
        PersistentIndex::open(dir.join("mixed.kint"))
            .unwrap()
            .schema(),
        Some((Format::Bed, 0))
    );
    for path in ["v1.kint", "mixed.kint"] {
        assert_eq!(
            stdout(dir, &["query", "--index", path, "--region", "chr1:4-7"]),
            format!("{payload}\n").as_bytes()
        );
        assert_eq!(
            stdout(dir, &["intersect", "-a", "a.bed", "--index", path, "-c"]),
            b"chr1\t4\t7\t1\nchr1\t20\t23\t0\n"
        );
        let out = run(dir, &["intersect", "-a", "a.bed", "--index", path, "-wao"]);
        assert!(!out.status.success());
        assert!(out.stdout.is_empty());
        let diagnostic = String::from_utf8_lossy(&out.stderr);
        assert!(diagnostic.contains("schema") || diagnostic.contains("width"));
    }
}

#[test]
fn fingerprint_includes_the_original_stream_beyond_the_gff_features() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let input = "c\ts\tgene\t1\t2\t.\t+\t.\tID=x\n##FASTA\n>c\nAT\n";
    fs::write(dir.join("in.gff"), input).unwrap();
    stdout(
        dir,
        &[
            "index",
            "-i",
            "in.gff",
            "--output",
            "db.kint",
            "--buffer-size",
            "2",
        ],
    );
    let verify = ["inspect", "--index", "db.kint", "--verify-source", "in.gff"];
    let inspected = String::from_utf8(stdout(dir, &verify)).unwrap();
    assert!(inspected.contains("records\t1\n"));
    assert!(inspected.contains(&format!("source_bytes\t{}\n", input.len())));
    fs::write(dir.join("in.gff"), input.replace("AT", "AC")).unwrap();
    assert!(!run(dir, &verify).status.success());
}

#[cfg(feature = "compression")]
#[test]
fn compressed_index_fingerprint_uses_the_raw_gzip_bytes() {
    use std::io::Write;
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(b"chr1\t5\t10\n").unwrap();
    let compressed = encoder.finish().unwrap();
    fs::write(dir.join("in.bed.gz"), &compressed).unwrap();
    stdout(dir, &["index", "-i", "in.bed.gz", "--output", "db.kint"]);
    let index = PersistentIndex::open(dir.join("db.kint")).unwrap();
    index.verify_source(&compressed[..]).unwrap();
    assert!(index.verify_source(&b"chr1\t5\t10\n"[..]).is_err());
}
