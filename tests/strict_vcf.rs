use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(command: &str, path: &Path, mode: &str, strict: bool) -> Output {
    let mut cli = Command::new(env!("CARGO_BIN_EXE_kira-intervals"));
    cli.args([command, "-i"])
        .arg(path)
        .args(["--variant-overlap", mode]);
    if strict {
        cli.arg("--strict");
    }
    cli.output().unwrap()
}

fn expect_error(output: Output, needle: &str) {
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(needle),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn malformed_geometry_fields_fail_even_in_position_mode() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("a.vcf");
    for (alt, info_and_samples, message) in [
        ("R", ".", "ALT"),
        ("<>", ".", "ALT"),
        ("<D E L>", ".", "ALT"),
        ("A,.", ".", "ALT"),
        ("A[chr2:2]", ".", "breakend"),
        ("A[chr2:2[A", ".", "breakend"),
        ("A]chr2:-2]", ".", "breakend"),
        ("]chr2:2]", ".", "breakend"),
        ("A[chr2[", ".", "breakend"),
        ("A[:2[", ".", "breakend"),
        (".A.", ".", "breakend"),
        ("A", "END", "END"),
        ("A", "END=bad", "END"),
        ("A", "END=.;END=7", "END"),
        ("<DEL>", "SVLEN", "SVLEN"),
        ("<DEL>", "SVLEN=-.", "SVLEN"),
        ("<DEL>,<DUP>", "SVLEN=2", "SVLEN"),
        ("<*>", ".\tGT:LEN\t0/0:no", "FORMAT/LEN"),
        ("<*>", ".\tGT:LEN\t0/0:3\t0/0:0", "FORMAT/LEN"),
        ("<*>", ".\tLEN:LEN\t1:1", "FORMAT/LEN"),
    ] {
        fs::write(
            &input,
            format!("##fileformat=VCFv4.5\nchr1\t2\t.\tT\t{alt}\t.\tPASS\t{info_and_samples}\n"),
        )
        .unwrap();
        for mode in ["pos", "record", "affected"] {
            expect_error(run("validate", &input, mode, false), message);
            expect_error(run("validate", &input, mode, true), message);
        }
    }
}

#[test]
fn strict_position_mode_validates_geometry_consistency() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("a.vcf");
    for (alt, info_and_samples, message) in [
        ("<DEL>", "SVLEN=8;END=7", "disagrees"),
        ("<DEL>", "END=1", "SVLEN"),
        ("<DEL>,<DUP>", "END=12", "multiple missing SVLEN"),
        ("<INV>", "SVLEN=0;END=12", "nonzero"),
        ("<INS>", "END=2", "SVLEN"),
        ("<*>", "END=3\tGT:LEN\t0/0:3", "disagrees"),
        ("C", "SVLEN=1", "symbolic structural ALT"),
        ("C", ".\tGT:LEN\t0/0:3", "reference-block ALT"),
        ("<BND>", ".", "breakend notation"),
        ("]chr2:60]T", "END=60", "disagrees"),
    ] {
        fs::write(
            &input,
            format!("##fileformat=VCFv4.5\nchr1\t2\t.\tT\t{alt}\t.\tPASS\t{info_and_samples}\n"),
        )
        .unwrap();
        assert!(run("validate", &input, "pos", false).status.success());
        expect_error(run("validate", &input, "pos", true), message);
    }
}

#[test]
fn valid_breakend_orientations_keep_their_expected_boundaries() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("a.vcf");
    fs::write(
        &input,
        concat!(
            "##fileformat=VCFv4.5\n",
            "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n",
            "##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Structural length\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
            "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Block length\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tfirst\tsecond\n",
            "chr1\t10\t.\tA\tA[chr2:0[\t.\tPASS\tEND=10\tGT\t.\t.\n",
            "chr1\t20\t.\tA\tAN]chr:contig:2]\t.\tPASS\t.\tGT\t.\t.\n",
            "chr1\t30\t.\tA\t[<assembled>:2[A\t.\tPASS\t.\tGT\t.\t.\n",
            "chr1\t40\t.\tA\t]chr2:2]TA\t.\tPASS\t.\tGT\t.\t.\n",
            "chr1\t50\t.\tA\tAT.\t.\tPASS\t.\tGT\t.\t.\n",
            "chr1\t60\t.\tA\t.TA\t.\tPASS\tSVLEN=.\tGT\t.\t.\n",
            "chr1\t70\t.\tAT\tA,ATC\t.\tPASS\t.\tGT\t.\t.\n",
            "chr1\t80\t.\tA\t<DEL>,<NON_REF>\t.\tPASS\tSVLEN=-4,.;END=84\tGT:LEN\t0/0:5\t0/1\n"
        ),
    )
    .unwrap();
    for mode in ["pos", "record", "affected"] {
        let output = run("validate", &input, mode, true);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let output = run("convert", &input, "affected", false);
    assert!(output.status.success());
    assert_eq!(
        output.stdout,
        b"chr1\t10\t10\nchr1\t20\t20\nchr1\t29\t29\nchr1\t39\t39\nchr1\t50\t50\nchr1\t59\t59\nchr1\t70\t71\nchr1\t80\t84\n"
    );
}

#[test]
fn strict_reader_preserves_older_end_and_signed_svlens() {
    let temp = tempfile::tempdir().unwrap();
    let input = temp.path().join("legacy.vcf");
    fs::write(
        &input,
        concat!(
            "##fileformat=VCFv4.2\n",
            "ctg\t10\t.\tA\t<INV>\t.\tPASS\tEND=30;SVLEN=0\n",
            "ctg\t20\t.\tA\t<DEL>\t.\tPASS\tSVLEN=-20\n",
            "ctg\t30\t.\tA\tA]ctg:20]\t.\tPASS\tEND=20\n",
        ),
    )
    .unwrap();
    assert!(run("validate", &input, "pos", true).status.success());
    let output = run("convert", &input, "record", false);
    assert!(output.status.success());
    assert_eq!(output.stdout, b"ctg\t9\t30\nctg\t19\t40\nctg\t29\t30\n");
}
