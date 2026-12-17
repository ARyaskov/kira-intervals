use std::{
    fs,
    process::{Command, Output},
};

fn run(directive: &str, features: &str, command: &str, with_genome: bool) -> Output {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("features.gff3");
    let sizes = dir.path().join("genome.sizes");
    fs::write(&path, format!("##gff-version 3\n{directive}{features}")).unwrap();
    fs::write(&sizes, "c\t100\n").unwrap();
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_kira-intervals"));
    cmd.args([command, "-i"]).arg(path);
    if with_genome {
        cmd.arg("-g").arg(sizes);
    }
    cmd.output().unwrap()
}

#[test]
fn sequence_region_validates_both_bounds_for_validation_and_conversion() {
    let region = "##sequence-region c 20 80\n";
    for command in ["validate", "convert"] {
        let malformed = run("##sequence-region\n", "", command, false);
        assert!(!malformed.status.success());
        assert!(String::from_utf8_lossy(&malformed.stderr).contains("sequence-region ID"));
        for (coords, valid) in [("20\t80", true), ("19\t80", false), ("20\t81", false)] {
            let feature = format!("c\ttest\tgene\t{coords}\t.\t+\t.\tID=g\n");
            let result = run(region, &feature, command, false);
            assert_eq!(
                result.status.success(),
                valid,
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
        assert!(
            !run(
                &format!("{region}##sequence-region c 20 79\n"),
                "",
                command,
                false
            )
            .status
            .success()
        );
    }
}

#[test]
fn circular_landmark_preserves_valid_wrapped_spans_with_known_genome() {
    let region = "##sequence-region c 1 100\n";
    let landmark = "c\ttest\tregion\t1\t100\t.\t+\t.\tID=c;Is_circular=true\n";
    let wrap = "c\ttest\tgene\t91\t110\t.\t+\t.\tID=g\n";
    assert!(!run(region, wrap, "validate", true).status.success());
    let annotation = format!("{landmark}{wrap}");
    let valid = run(region, &annotation, "validate", true);
    assert!(
        valid.status.success(),
        "{}",
        String::from_utf8_lossy(&valid.stderr)
    );
    let converted = run(region, &annotation, "convert", false);
    assert!(converted.status.success());
    assert!(String::from_utf8_lossy(&converted.stdout).ends_with("c\t90\t110\n"));
    let overflow = annotation.replace("\t91\t110\t", "\t91\t191\t");
    assert!(!run(region, &overflow, "validate", true).status.success());
}
