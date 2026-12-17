use std::{fs, process::Command};
#[test]
fn manifest_catches_edits_outside_the_ref_allele() {
    let d = tempfile::tempdir().unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d.path())
            .args(args)
            .output()
            .unwrap()
    };
    let mut manifest = String::from("kira-fasta-fingerprint\t1\n");
    for (kind, name, data) in [
        ("fasta", "x.fa", ">c\nAAAA\n"),
        ("fai", "x.fa.fai", "c\t4\t3\t4\t5\n"),
    ] {
        fs::write(d.path().join(name), data).unwrap();
        manifest.push_str(&format!(
            "{kind}\t{}\t{:08x}\n",
            data.len(),
            crc32fast::hash(data.as_bytes())
        ));
    }
    fs::write(d.path().join("m"), manifest).unwrap();
    fs::write(d.path().join("a.vcf"), "c\t1\t.\tA\tT\t.\t.\t.\n").unwrap();
    let check = [
        "validate",
        "-i",
        "a.vcf",
        "--check-ref",
        "x.fa",
        "--verify-reference",
        "m",
        "--identity-report",
    ];
    let good = run(&check);
    assert!(good.status.success(), "{:?}", good.stderr);
    assert!(
        String::from_utf8(good.stdout)
            .unwrap()
            .contains("verified\nref_records_matched\t1")
    );
    fs::write(d.path().join("x.fa"), ">c\nAAAT\n").unwrap();
    assert!(run(&check[..5]).status.success());
    let stale = run(&check);
    assert!(!stale.status.success());
    assert!(stale.stdout.is_empty());
    assert!(
        !run(&["validate", "-i", "a.vcf", "--verify-reference", "m"])
            .status
            .success()
    );
}

#[test]
fn inspection_distinguishes_per_contig_declarations_from_sequence_verification() {
    let d = tempfile::tempdir().unwrap();
    let md5 = "0123456789abcdef0123456789abcdef";
    fs::write(
        d.path().join("s.sam"),
        format!(
            "@SQ\tSN:c\tLN:9\tAS:test\tM5:{md5}\tTP:circular\nx\t0\tc\t1\t60\t1M\t*\t0\t0\tA\tI\n"
        ),
    )
    .unwrap();
    for opts in [&[][..], &["--sectioned"]] {
        let run = |args: &[&str]| {
            Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                .current_dir(d.path())
                .args(args)
                .args(opts)
                .output()
                .unwrap()
        };
        assert!(
            run(&["index", "-i", "s.sam", "--output", "db"])
                .status
                .success()
        );
        let out = run(&["inspect", "--index", "db"]);
        assert!(out.status.success());
        assert!(String::from_utf8(out.stdout).unwrap().contains(&format!(
            "reference_identity\tc\ttest\t{md5}\tcircular\tdeclared"
        )));
    }
}
