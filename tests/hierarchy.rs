use std::process::{Command, Output};

fn run(extension: &str, input: &str, flags: &[&str]) -> Output {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join(format!("model.{extension}"));
    std::fs::write(&path, input).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(["transcripts", "-i"])
        .arg(path)
        .args(flags)
        .output()
        .unwrap()
}

fn assert_output(result: Output, expected: &str) {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(String::from_utf8(result.stdout).unwrap(), expected);
}

const GFF3: &str = "##gff-version 3\n\
chr1\tx\texon\t11\t20\t.\t+\t.\tParent=tx%3Aone,tx2\n\
chr1\tx\texon\t41\t50\t.\t+\t.\tParent=tx%3Aone\n\
chr1\tx\texon\t71\t80\t.\t+\t.\tParent=tx2\n\
chr1\tx\tCDS\t14\t20\t.\t+\t0\tParent=tx%3Aone\n\
chr1\tx\tthree_prime_UTR\t41\t50\t.\t+\t.\tParent=tx%3Aone\n\
chr1\tx\tmRNA\t11\t50\t.\t+\t.\tID=tx%3Aone;Parent=g\n\
chr1\tx\tmRNA\t11\t80\t.\t+\t.\tID=tx2;Parent=g\n\
chr1\tx\tgene\t1\t100\t.\t+\t.\tID=g\n";

#[test]
fn gff3_children_precede_parents_and_a_shared_exon_contributes_once_to_union() {
    assert_output(
        run("gff3", GFF3, &["--model", "transcript"]),
        "chr1\t10\t80\ttx2\t0\t+\t10\t10\t0\t2\t10,10,\t0,60,\n\
chr1\t10\t50\ttx:one\t0\t+\t13\t20\t0\t2\t10,10,\t0,30,\n",
    );
    assert_output(
        run("gff3", GFF3, &["--model", "gene"]),
        "chr1\t10\t80\tg\t0\t+\t13\t20\t0\t3\t10,10,10,\t0,30,60,\n",
    );
    assert_output(
        run("gff3", GFF3, &[]),
        "chr1\t10\t50\ttx%3Aone\t0\t+\t10\t10\t0\t2\t10,10,\t0,30,\n\
chr1\t10\t80\ttx2\t0\t+\t10\t10\t0\t2\t10,10,\t0,60,\n",
    );
}

#[test]
fn gtf_infers_parent_models_with_explicit_policy_and_retains_quoted_ids() {
    const GTF: &str = "chr7\tx\tCDS\t5\t8\t.\t-\t0\tgene_id \"G;1\"; transcript_id \"T1\";\n\
chr7\tx\tUTR\t9\t12\t.\t-\t.\tgene_id \"G;1\"; transcript_id \"T1\";\n\
chr7\tx\texon\t21\t25\t.\t-\t.\tgene_id \"G;1\"; transcript_id \"T2\";\n";
    assert_output(
        run(
            "gtf",
            GTF,
            &["--model", "gene", "--missing-parent", "infer"],
        ),
        "chr7\t4\t25\tG;1\t0\t-\t4\t8\t0\t2\t8,5,\t0,16,\n",
    );
    assert_output(run("gtf", GTF, &["--missing-parent", "skip"]), "");
    let result = run("gtf", GTF, &[]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("missing annotation parent"));
}

#[test]
fn models_reject_cycles_invalid_parents_and_child_geometry_before_output() {
    let cycle = "chr1\tx\tgene\t1\t10\t.\t.\t.\tID=g;Parent=t\n\
chr1\tx\tmRNA\t1\t10\t.\t.\t.\tID=t;Parent=g\n";
    let wrong_type = "chr1\tx\tgene\t1\t10\t.\t.\t.\tID=g\n\
chr1\tx\texon\t1\t10\t.\t.\t.\tParent=g\n";
    let outside = "chr1\tx\tmRNA\t2\t10\t.\t.\t.\tID=t\n\
chr1\tx\texon\t1\t10\t.\t.\t.\tParent=t\n";
    let cds_outside = "chr1\tx\tmRNA\t1\t10\t.\t.\t.\tID=t\n\
chr1\tx\texon\t1\t5\t.\t.\t.\tParent=t\n\
chr1\tx\tCDS\t6\t9\t.\t.\t0\tParent=t\n";
    for (input, expected) in [
        (cycle, "cycle"),
        (wrong_type, "parent type"),
        (outside, "outside parent"),
        (cds_outside, "outside exons"),
    ] {
        let result = run("gff3", input, &["--model", "transcript"]);
        assert!(!result.status.success());
        assert!(result.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(expected),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
}
