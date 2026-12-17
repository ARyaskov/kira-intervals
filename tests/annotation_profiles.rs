use std::{
    fs,
    process::{Command, Output},
};

fn run(input: &str, format: &str, profile: &str, model: &str) -> Output {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join(format!("models.{format}"));
    fs::write(&path, input).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args([
            "transcripts",
            "--model",
            model,
            "--annotation-profile",
            profile,
            "-i",
        ])
        .arg(path)
        .output()
        .unwrap()
}

fn success(result: Output) -> String {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn refseq_models_allow_direct_gene_parts_without_fabricating_transcripts() {
    let annotation = "##gff-version 3\n\
c\tRefSeq\tCDS\t11\t14\t.\t+\t0\tID=cds;Parent=g\n\
c\tRefSeq\tCDS\t21\t29\t.\t+\t2\tID=cds;Parent=g\n\
c\tRefSeq\tgene\t1\t35\t.\t+\t.\tID=g\n\
c\tRefSeq\tpseudogenic_exon\t41\t49\t.\t-\t.\tID=e;Parent=p\n\
c\tRefSeq\tpseudogene\t37\t52\t.\t-\t.\tID=p\n";
    assert_eq!(
        success(run(annotation, "gff3", "refseq", "gene")),
        "c\t10\t29\tg\t0\t+\t10\t29\t0\t2\t4,9,\t0,10,\nc\t40\t49\tp\t0\t-\t40\t40\t0\t1\t9,\t0,\n"
    );
    assert_eq!(success(run(annotation, "gff3", "refseq", "transcript")), "");
    assert!(!run(annotation, "gff3", "strict", "gene").status.success());
}

#[test]
fn ensembl_checks_minus_strand_phase_order_and_cds_utr_intersection() {
    let annotation = "c\tensembl\tgene\t1\t30\t.\t-\t.\tgene_id \"g\";\n\
c\tensembl\ttranscript\t1\t30\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n\
c\tensembl\texon\t1\t9\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n\
c\tensembl\texon\t21\t30\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n\
c\tensembl\tCDS\t3\t9\t.\t-\t2\tgene_id \"g\"; transcript_id \"t\";\n\
c\tensembl\tCDS\t21\t24\t.\t-\t0\tgene_id \"g\"; transcript_id \"t\";\n\
c\tensembl\tfive_prime_UTR\t25\t30\t.\t-\t.\tgene_id \"g\"; transcript_id \"t\";\n";
    assert_eq!(
        success(run(annotation, "gtf", "ensembl", "transcript")),
        "c\t0\t30\tt\t0\t-\t2\t24\t0\t2\t9,10,\t0,20,\n"
    );
    for (input, error) in [
        (annotation.replace("\t-\t2\t", "\t-\t1\t"), "CDS phase"),
        (
            annotation.replace("\t25\t30\t", "\t24\t30\t"),
            "CDS overlaps UTR",
        ),
    ] {
        let result = run(&input, "gtf", "ensembl", "transcript");
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains(error));
        assert!(result.stdout.is_empty());
    }
}
