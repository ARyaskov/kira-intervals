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
fn full_record_bounds_and_fasta_reference_identity() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    fs::write(d.join("sizes"), "c\t6\n").unwrap();
    fs::write(d.join("ref.fa"), ">c\nacg\ntac\n").unwrap();
    for (file, text) in [
        ("a.bed", "c\t2\t7"),
        ("a.gff", "c\t.\texon\t1\t7\t.\t+\t.\t."),
        ("a.bedpe", "c\t0\t1\tc\t2\t7"),
    ] {
        fs::write(d.join(file), format!("{text}\n")).unwrap();
        rejects(d, &["validate", "-i", file, "-g", "sizes"], "exceeds");
    }
    let vcf = |pos, allele| {
        fs::write(
            d.join("v.vcf"),
            format!("##contig=<ID=c,length=6>\nc\t{pos}\t.\t{allele}\tA\t.\tPASS\t.\n"),
        )
        .unwrap()
    };
    vcf(6, "CA");
    rejects(
        d,
        &["validate", "-i", "v.vcf", "--variant-overlap", "pos"],
        "exceeds",
    );
    let args = [
        "validate",
        "-i",
        "v.vcf",
        "--check-ref",
        "ref.fa",
        "-g",
        "sizes",
    ];
    vcf(3, "GT");
    ok(d, &args);
    fs::write(d.join("ref.fa.fai"), "c\t6\t3\t3\t4\n").unwrap();
    ok(d, &args);
    vcf(3, "GA");
    rejects(d, &args, "REF mismatch");
}
