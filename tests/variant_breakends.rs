use std::process::{Command, Output};

fn validate(mode: &str, records: &str) -> Output {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("breakends.vcf");
    std::fs::write(
        &path,
        format!("##fileformat=VCFv4.5\n##contig=<ID=a,length=50>\n##contig=<ID=b,length=60>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n{records}"),
    )
    .unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(["validate", "--breakends", mode, "-i"])
        .arg(path)
        .output()
        .unwrap()
}

const LEFT: &str = "a\t10\tleft\tA\tA[b:20[\t.\tPASS\tMATEID=right;EVENT=one\n";
const RIGHT: &str = "b\t20\tright\tC\t]a:10]C\t.\tPASS\tMATEID=left;EVENT=one\n";

#[test]
fn complete_checks_reciprocal_geometry_and_event() {
    let paired = [LEFT, RIGHT].concat();
    for right in [
        RIGHT.replace("]a:10]C", "[a:10[C"),
        RIGHT.replace("]a:10]C", "]a:11]C"),
        RIGHT.replace("EVENT=one", "EVENT=two"),
    ] {
        let output = validate("complete", &[LEFT, &right].concat());
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("inconsistent VCF breakend pair"));
    }
    let output = validate("complete", &paired);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(validate("remote", LEFT).status.success());
    assert!(!validate("complete", LEFT).status.success());
}

#[test]
fn bounds_admit_telomeres_and_virtual_contigs() {
    for (locus, valid) in [
        ("b:0", true),
        ("b:61", true),
        ("b:62", false),
        ("c:1", false),
        ("<virtual>:1", true),
    ] {
        let output = validate("remote", &LEFT.replace("b:20", locus));
        assert_eq!(
            output.status.success(),
            valid,
            "{locus}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}
