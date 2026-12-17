use std::{fs, process::Command};
#[test]
fn faidx_supports_crlf_crossings_reverse_order_and_invalid_offsets() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.fa"), ">c header\r\nACGT\r\nTTGG\r\nCA\r\n").unwrap();
    fs::write(d.join("a.bed"), "c\t6\t10\tb\t0\t-\nc\t2\t9\ta\t0\t+\n").unwrap();
    let run = |cmd: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d)
            .args([cmd, "-fi", "a.fa", "-bed", "a.bed", "-s"])
            .output()
            .unwrap()
    };
    let a = run("getfasta");
    let b = run("nuc");
    assert_eq!(a.stdout, b">c:6-10(-)\nTGCC\n>c:2-9(+)\nGTTTGGC\n");
    fs::write(d.join("a.fa.fai"), "c\t10\t11\t4\t6\n").unwrap();
    for (cmd, expected) in [("getfasta", a), ("nuc", b)] {
        let r = run(cmd);
        assert!(r.status.success());
        assert_eq!(r.stdout, expected.stdout);
    }
    for bad in [
        "c\t10\t11\t0\t6\n",
        "c\t10\t18446744073709551615\t4\t6\n",
        "c\t10\t11\t4\t5\n",
    ] {
        fs::write(d.join("a.fa.fai"), bad).unwrap();
        assert!(!run("getfasta").status.success());
    }
}

fn run(dir: &std::path::Path, command: &str, fasta: &str, extra: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args([command, "-fi", fasta, "-bed", "a.bed"])
        .args(extra)
        .output()
        .unwrap()
}

fn manifest_row(kind: &str, bytes: &[u8]) -> String {
    format!("{kind}\t{}\t{:08x}\n", bytes.len(), crc32fast::hash(bytes))
}

#[test]
fn stale_offsets_and_sequence_bounds_are_rejected_on_first_access() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.fa"), ">a description\nAAAA\n>b\nCCCC").unwrap();
    fs::write(d.join("a.bed"), "alias\t0\t2\n").unwrap();
    fs::write(d.join("aliases"), "a\talias\n").unwrap();
    let options = ["--aliases", "aliases"];
    for fai in ["a\t4\t23\t4\t4\n", "a\t2\t15\t2\t2\n", "a\t4\t16\t4\t4\n"] {
        fs::write(d.join("a.fa.fai"), fai).unwrap();
        for command in ["getfasta", "nuc"] {
            let result = run(d, command, "a.fa", &options);
            assert!(!result.status.success());
            assert!(result.stdout.is_empty());
            assert!(String::from_utf8_lossy(&result.stderr).contains("FAI and FASTA disagree"));
        }
    }
    fs::write(d.join("a.fa.fai"), "a\t4\t15\t4\t5\nb\t4\t23\t4\t4\n").unwrap();
    let result = run(d, "getfasta", "a.fa", &options);
    assert!(result.status.success(), "{:?}", result.stderr);
    assert_eq!(result.stdout, b">alias:0-2\nAA\n");

    fs::write(d.join("a.bed"), "b\t1\t4\n").unwrap();
    let last = run(d, "getfasta", "a.fa", &[]);
    assert!(last.status.success(), "{:?}", last.stderr);
    assert_eq!(last.stdout, b">b:1-4\nCCC\n");
}

#[test]
fn strict_manifest_detects_base_edits_and_sidecar_replacement() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let fasta = b">a\nAAAA\n";
    let fai = b"a\t4\t3\t4\t5\n";
    fs::write(d.join("a.fa"), fasta).unwrap();
    fs::write(d.join("a.fa.fai"), fai).unwrap();
    fs::write(d.join("a.bed"), "a\t0\t4\n").unwrap();
    fs::write(
        d.join("fingerprints"),
        format!(
            "kira-fasta-fingerprint\t1\n{}{}",
            manifest_row("fasta", fasta),
            manifest_row("fai", fai),
        ),
    )
    .unwrap();
    let flags = ["--verify-reference", "fingerprints"];
    let original = run(d, "getfasta", "a.fa", &flags);
    assert!(original.status.success(), "{:?}", original.stderr);
    assert_eq!(original.stdout, b">a:0-4\nAAAA\n");

    fs::write(d.join("a.fa"), ">a\nCCCC\n").unwrap();
    assert_eq!(run(d, "getfasta", "a.fa", &[]).stdout, b">a:0-4\nCCCC\n");
    let result = run(d, "getfasta", "a.fa", &flags);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("FASTA fingerprint"));
    fs::write(d.join("a.fa"), fasta).unwrap();

    fs::write(d.join("a.fa.fai"), "a\t4\t3\t4\t5\r\n").unwrap();
    let result = run(d, "nuc", "a.fa", &flags);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("FAI fingerprint"));

    let bypass = run(
        d,
        "nuc",
        "a.fa",
        &["--verify-reference", "fingerprints", "-fullHeader"],
    );
    assert!(!bypass.status.success());
    fs::remove_file(d.join("a.fa.fai")).unwrap();
    assert!(!run(d, "getfasta", "a.fa", &flags).status.success());
}

#[cfg(feature = "compression")]
#[test]
fn bgzf_crossings_and_gzi_block_boundaries_match_fasta() {
    use flate2::{Compression, GzBuilder};
    use std::io::Write;

    let block = |data: &[u8]| {
        let mut out = GzBuilder::new()
            .extra(b"BC\x02\0\0\0".to_vec())
            .write(Vec::new(), Compression::default());
        out.write_all(data).unwrap();
        let mut bytes = out.finish().unwrap();
        let size = u16::try_from(bytes.len() - 1).unwrap();
        bytes[16..18].copy_from_slice(&size.to_le_bytes());
        bytes
    };

    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let first = b">a header\r";
    let second = b"\nAAAA\r\nAA";
    let third = b"\r\n>b\r\nCC\r\n";
    let members = [block(first), block(second), block(third), block(&[])];
    let fasta = members.concat();
    let fai = b"a\t6\t11\t4\t6\nb\t2\t25\t2\t4\n";
    let gzi = [
        2u64,
        members[0].len() as u64,
        first.len() as u64,
        (members[0].len() + members[1].len()) as u64,
        (first.len() + second.len()) as u64,
    ]
    .into_iter()
    .flat_map(u64::to_le_bytes)
    .collect::<Vec<_>>();
    fs::write(d.join("a.fa.gz"), &fasta).unwrap();
    fs::write(d.join("a.fa.gz.fai"), fai).unwrap();
    fs::write(d.join("a.fa.gz.gzi"), &gzi).unwrap();
    fs::write(d.join("a.bed"), "a\t1\t6\nb\t0\t2\n").unwrap();
    fs::write(
        d.join("fingerprints"),
        format!(
            "kira-fasta-fingerprint\t1\n{}{}{}",
            manifest_row("fasta", &fasta),
            manifest_row("fai", fai),
            manifest_row("gzi", &gzi),
        ),
    )
    .unwrap();

    let flags = ["--verify-reference", "fingerprints"];
    let result = run(d, "getfasta", "a.fa.gz", &flags);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b">a:1-6\nAAAAA\n>b:0-2\nCC\n");

    let mut stale = gzi.clone();
    stale[8..16].copy_from_slice(&(members[0].len() as u64 + 1).to_le_bytes());
    fs::write(d.join("a.fa.gz.gzi"), stale).unwrap();
    let strict = run(d, "getfasta", "a.fa.gz", &flags);
    assert!(!strict.status.success());
    assert!(String::from_utf8_lossy(&strict.stderr).contains("GZI fingerprint"));
    let ordinary = run(d, "getfasta", "a.fa.gz", &[]);
    assert!(!ordinary.status.success());
    assert!(ordinary.stdout.is_empty());
}
