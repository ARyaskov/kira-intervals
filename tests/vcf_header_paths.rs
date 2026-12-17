use std::process::Command;

#[test]
fn external_fetch_recognizes_reordered_and_quoted_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("variants.vcf");
    std::fs::write(
        &path,
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=c,description=\"quoted \\\"text\\\",length=1,tail\",length=100>\n\
         ##INFO=<Description=\"Structural, variant length\",Type=Integer,Number=.,ID=SVLEN>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         c\t10\tdel\tA\t<DEL>\t.\tPASS\tSVLEN=-20\n",
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args([
            "fetch",
            "--fetch-backend",
            "external",
            "--project",
            "--coordinates",
            "hts",
            "--region",
            "c:30-30",
            "-i",
        ])
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, b"c\t9\t30\n");
}

#[test]
fn duplicate_structured_keys_are_rejected() {
    use kira_intervals::reference::vcf_header_fields;
    assert!(vcf_header_fields("##contig=<ID=a,ID=b>", "contig").is_err());
    assert!(vcf_header_fields("##INFO=<ID=SVLEN,Description=\"unterminated>", "INFO").is_err());
}
