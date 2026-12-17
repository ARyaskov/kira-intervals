#![cfg(feature = "alignment")]

use std::{
    fs,
    process::{Command, Output},
};

fn run(reads: &str, options: &[&str]) -> Output {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("genes.bed"),
        "a\t0\t4\tx\na\t0\t4\ty\nb\t0\t4\tz\n",
    )
    .unwrap();
    fs::write(
        dir.join("reads.sam"),
        format!("@SQ\tSN:b\tLN:10\n@SQ\tSN:a\tLN:10\n@RG\tID:g\n{reads}"),
    )
    .unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(["multicov", "-bed", "genes.bed", "-bams", "reads.sam"])
        .args(options)
        .output()
        .unwrap()
}

const PAIR: &str = "pair\t65\tb\t1\t60\t2M\ta\t1\t0\tAA\tII\tRG:Z:g\tNH:i:2\n\
pair\t129\ta\t1\t60\t2M\tb\t1\t0\tAA\tII\tRG:Z:g\tNH:i:2\n";

fn counts(output: &Output) -> Vec<f64> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::str::from_utf8(&output.stdout)
        .unwrap()
        .lines()
        .map(|line| line.rsplit_once('\t').unwrap().1.parse().unwrap())
        .collect()
}

#[test]
fn assignment_can_normalize_one_fragment_across_contigs() {
    let previous = run(PAIR, &["--unit", "fragment", "--assignment", "fractional"]);
    assert_eq!(counts(&previous), [0.5, 0.5, 1.0]);
    for order in ["arbitrary", "queryname", "external", "coordinate"] {
        let result = run(
            PAIR,
            &[
                "--unit",
                "fragment",
                "--fragment-scope",
                "template",
                "--fragment-order",
                order,
                "--multimapping",
                "fractional",
                "--assignment",
                "fractional",
                "--assignment-summary",
            ],
        );
        assert_eq!(counts(&result), [1.0 / 6.0; 3]);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains("units=1\tassigned=1\tno_feature=0\tambiguous=1\tmissing_nh=0\tmultimapping=1\trejected_nh=0\tdiscordant=1\trejected_discordant=0"), "{stderr}");
    }
    for policy in [["--assignment", "none"], ["--discordant", "exclude"]] {
        assert_eq!(
            counts(&run(
                PAIR,
                &[
                    "--unit",
                    "fragment",
                    "--fragment-scope",
                    "template",
                    policy[0],
                    policy[1],
                ]
            )),
            [0.0; 3]
        );
    }
}

#[test]
fn missing_nh_and_multiple_loci_are_independent_of_region_ambiguity() {
    let reads = "multi\t0\ta\t1\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:2\n\
multi\t256\tb\t1\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:2\n\
unique\t0\ta\t1\t60\t2M\t*\t0\t0\tAA\tII\tNH:i:1\n\
missing\t0\tb\t1\t60\t2M\t*\t0\t0\tAA\tII\n";
    assert_eq!(
        counts(&run(
            reads,
            &[
                "--assignment",
                "fractional",
                "--multimapping",
                "fractional",
                "--missing-nh",
                "exclude"
            ]
        )),
        [0.75, 0.75, 0.5]
    );
    let result = run(
        reads,
        &[
            "--assignment",
            "fractional",
            "--multimapping",
            "none",
            "--assignment-summary",
        ],
    );
    assert_eq!(counts(&result), [0.5, 0.5, 1.0]);
    assert!(String::from_utf8_lossy(&result.stderr).contains("units=4\tassigned=2\tno_feature=0\tambiguous=1\tmissing_nh=1\tmultimapping=2\trejected_nh=2"));
    assert!(!run(reads, &["--missing-nh", "error"]).status.success());
    assert!(
        !run(
            &reads.replace("NH:i:2", "NH:Z:bad"),
            &["--multimapping", "fractional"]
        )
        .status
        .success()
    );
}

#[test]
fn hit_indices_keep_alternative_templates_distinct_and_report_missing_mass() {
    let primary = "p\t65\ta\t1\t60\t2M\t=\t1\t0\tAA\tII\tNH:i:2\tHI:i:1\np\t129\ta\t1\t60\t2M\t=\t1\t0\tAA\tII\tNH:i:2\tHI:i:1\n";
    let alt = primary
        .replace("\t65\ta", "\t321\tb")
        .replace("\t129\ta", "\t385\tb")
        .replace("HI:i:1", "HI:i:2");
    let options = [
        "--unit",
        "fragment",
        "--fragment-scope",
        "template",
        "--multimapping",
        "loci",
        "--assignment",
        "fractional",
        "--assignment-summary",
    ];
    for order in ["queryname", "arbitrary", "external", "coordinate"] {
        let flags = [&options[..], &["--fragment-order", order]].concat();
        let full = run(&format!("{primary}{alt}"), &flags);
        assert_eq!(counts(&full), [0.25, 0.25, 0.5]);
        assert!(String::from_utf8_lossy(&full.stderr).contains("missing_weight=0\n"));
        let partial = run(primary, &flags);
        assert_eq!(counts(&partial), [0.25, 0.25, 0.0]);
        assert!(String::from_utf8_lossy(&partial.stderr).contains("missing_weight=0.5"));
    }
    for invalid in [
        primary.replacen("NH:i:2", "NH:i:1", 1),
        primary.replace("\tHI:i:1", ""),
        primary.replace("\tNH:i:2", ""),
        format!("{primary}{primary}"),
    ] {
        assert!(!run(&invalid, &options).status.success());
    }
}
