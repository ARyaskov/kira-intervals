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

#[test]
fn refseq_validates_each_cds_and_requires_context_for_overlaps() {
    let annotation = "c\tRefSeq\tgene\t1\t31\t.\t+\t.\tID=g\n\
c\tRefSeq\tmRNA\t1\t31\t.\t+\t.\tID=t;Parent=g\n\
c\tRefSeq\tCDS\t1\t5\t.\t+\t0\tID=a;Parent=t\n\
c\tRefSeq\tCDS\t10\t15\t.\t+\t1\tID=a;Parent=t\n\
c\tRefSeq\tCDS\t3\t6\t.\t+\t0\tID=b;Parent=t\n";
    assert!(success(run(annotation, "gff3", "refseq", "transcript")).contains("\tt\t"));
    let overlap = annotation.replace("\t10\t15\t", "\t5\t15\t");
    assert!(
        !run(&overlap, "gff3", "refseq", "transcript")
            .status
            .success()
    );
    let marked = overlap.replace(
        "ID=a;Parent=t\n",
        "ID=a;Parent=t;exception=ribosomal%20slippage\n",
    );
    assert!(
        run(&marked, "gff3", "refseq", "transcript")
            .status
            .success()
    );
    let conflict = format!("{marked}c\tRefSeq\tCDS\t1\t5\t.\t+\t1\tID=a;Parent=t\n");
    assert!(
        !run(&conflict, "gff3", "refseq", "transcript")
            .status
            .success()
    );
}

#[test]
fn invalid_direct_cds_is_rejected_for_either_output_model() {
    let annotation = "c\tRefSeq\tCDS\t1\t4\t.\t+\t0\tID=a;Parent=g\n\
c\tRefSeq\tCDS\t7\t12\t.\t+\t0\tID=a;Parent=g\n\
c\tRefSeq\tgene\t1\t31\t.\t+\t.\tID=g\n";
    for model in ["transcript", "gene"] {
        let result = run(annotation, "gff3", "refseq", model);
        assert!(!result.status.success());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("inconsistent annotation CDS phase")
        );
    }
}

#[test]
fn closed_components_release_the_graph_and_keep_global_output_order() {
    let first = "c\ttest\texon\t51\t56\t.\t+\t.\tParent=txZ\n\
c\ttest\tmRNA\t51\t56\t.\t+\t.\tID=txZ;Parent=geneZ\n\
c\ttest\tgene\t51\t56\t.\t+\t.\tID=geneZ\n";
    let second = "c\ttest\texon\t11\t16\t.\t+\t.\tParent=txA\n\
c\ttest\tmRNA\t11\t16\t.\t+\t.\tID=txA;Parent=geneA\n\
c\ttest\tgene\t11\t16\t.\t+\t.\tID=geneA\n";
    let whole = success(run(
        &format!("{first}{second}"),
        "gff3",
        "strict",
        "transcript",
    ));
    let closed = success(run(
        &format!("{first}###\n{second}###\n"),
        "gff3",
        "strict",
        "transcript",
    ));
    assert_eq!(whole, closed);
    assert!(closed.starts_with("c\t10\t16\ttxA"));
    let reopened = format!("{first}###\n{second}c\ttest\texon\t51\t53\t.\t+\t.\tParent=txZ\n");
    let error = run(&reopened, "gff3", "strict", "transcript");
    assert!(!error.status.success());
    assert!(String::from_utf8_lossy(&error.stderr).contains("closed component"));
}
