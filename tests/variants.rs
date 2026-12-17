use std::{
    io::Write,
    process::{Command, Output, Stdio},
};

fn convert(version: Option<&str>, rows: &str, mode: Option<&str>) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-intervals"));
    command.args(["convert", "--format", "vcf"]);
    if let Some(mode) = mode {
        command.args(["--variant-overlap", mode]);
    }
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    if let Some(version) = version {
        writeln!(input, "##fileformat=VCFv{version}").unwrap();
        write!(input, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO").unwrap();
        if rows.contains("\tGT:LEN\t") {
            write!(input, "\tFORMAT\tSample1\tSample2").unwrap();
        }
        writeln!(input).unwrap();
    }
    write!(input, "{rows}").unwrap();
    drop(input);
    child.wait_with_output().unwrap()
}

fn bed(version: Option<&str>, rows: &str, mode: Option<&str>, expected: &str) {
    let output = convert(version, rows, mode);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, expected.as_bytes());
}

#[test]
fn projects_sequence_and_symbolic_events_with_distinct_overlap_policies() {
    let rows = concat!(
        "ctg\t9\t.\tGAA\tG\t.\tPASS\t.\n",
        "ctg\t20\t.\tA\tAGG\t.\tPASS\t.\n",
        "ctg\t30\t.\tACGT\tATGT\t.\tPASS\t.\n",
        "ctg\t100\t.\tA\t<DEL>\t.\tPASS\tSVLEN=1000\n",
        "ctg\t1200\t.\tA\t<INV>,<DUP:TANDEM>\t.\tPASS\tSVLEN=20,50\n",
        "ctg\t1300\t.\tA\t<INS>\t.\tPASS\tSVLEN=500\n",
        "ctg\t1400\t.\tA\tA]other:10]\t.\tPASS\t.\n",
        "ctg\t1500\t.\tA\t.A\t.\tPASS\t.\n",
    );
    bed(
        Some("4.5"),
        rows,
        None,
        "ctg\t8\t11\nctg\t19\t20\nctg\t29\t33\nctg\t99\t1100\nctg\t1199\t1250\nctg\t1299\t1300\nctg\t1399\t1400\nctg\t1499\t1500\n",
    );
    bed(
        Some("4.5"),
        rows,
        Some("affected"),
        "ctg\t9\t11\nctg\t20\t20\nctg\t30\t31\nctg\t100\t1100\nctg\t1200\t1250\nctg\t1300\t1300\nctg\t1400\t1400\nctg\t1499\t1499\n",
    );
    bed(
        Some("4.5"),
        rows,
        Some("pos"),
        "ctg\t8\t9\nctg\t19\t20\nctg\t29\t30\nctg\t99\t100\nctg\t1199\t1200\nctg\t1299\t1300\nctg\t1399\t1400\nctg\t1499\t1500\n",
    );
}

#[test]
fn projects_reference_blocks_and_legacy_end() {
    let blocks = concat!(
        "ctg\t10\t.\tA\t<*>\t.\tPASS\t.\tGT:LEN\t0/0:4\t0/0:8\n",
        "ctg\t30\t.\tA\t<NON_REF>\t.\tPASS\tEND=40\tGT:LEN\t0/0:.\t0/0\n",
        "ctg\t50\t.\tA\t<DEL>,<*>\t.\tPASS\tSVLEN=5,.\tGT:LEN\t0/1\t0/0:9\n",
    );
    bed(
        Some("4.5"),
        blocks,
        None,
        "ctg\t9\t17\nctg\t29\t40\nctg\t49\t58\n",
    );
    bed(
        Some("4.4"),
        blocks,
        None,
        "ctg\t9\t10\nctg\t29\t40\nctg\t49\t55\n",
    );
    bed(
        Some("4.5"),
        blocks,
        Some("affected"),
        "ctg\t9\t9\nctg\t29\t29\nctg\t50\t55\n",
    );
    bed(
        Some("4.2"),
        "ctg\t100\t.\tA\t<DEL>\t.\tPASS\tEND=120\n",
        Some("affected"),
        "ctg\t100\t120\n",
    );
    bed(
        Some("4.2"),
        "ctg\t100\t.\tA\tA]ctg:20]\t.\tPASS\tEND=20\n",
        None,
        "ctg\t99\t100\n",
    );
    bed(
        None,
        "ctg\t100\t.\tA\t<DEL>\t.\tPASS\tSVLEN=-20\n",
        None,
        "ctg\t99\t120\n",
    );
}

#[test]
fn rejects_inconsistent_or_unrepresentable_geometry() {
    for (row, mode, diagnostic) in [
        (
            "ctg\t100\t.\tA\t<DEL>\t.\tPASS\tEND=105;SVLEN=20\n",
            "record",
            "END",
        ),
        (
            "ctg\t100\t.\tA\t<DEL>,<INV>\t.\tPASS\tSVLEN=20\n",
            "record",
            "SVLEN",
        ),
        ("ctg\t100\t.\tA\t<DEL>\t.\tPASS\t.\n", "record", "SVLEN"),
        (
            "ctg\t100\t.\tACG\tTCG,ACA\t.\tPASS\t.\n",
            "affected",
            "disjoint",
        ),
    ] {
        let output = convert(Some("4.5"), row, Some(mode));
        assert!(!output.status.success(), "{row}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(diagnostic),
            "{:?}",
            output
        );
    }
}

#[test]
fn intersection_modes_distinguish_anchor_interior_and_outside() {
    let directory = tempfile::tempdir().unwrap();
    let queries = directory.path().join("queries.bed");
    let variants = directory.path().join("variants.vcf");
    std::fs::write(&queries, "ctg\t99\t100\nctg\t119\t120\nctg\t120\t121\n").unwrap();
    std::fs::write(
        &variants,
        "##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nctg\t100\t.\tA\t<DEL>\t.\tPASS\tSVLEN=20\n",
    )
    .unwrap();
    let queries = queries.to_str().unwrap();
    let variants = variants.to_str().unwrap();
    for (mode, expected) in [
        (
            "pos",
            "ctg\t99\t100\t1\nctg\t119\t120\t0\nctg\t120\t121\t0\n",
        ),
        (
            "record",
            "ctg\t99\t100\t1\nctg\t119\t120\t1\nctg\t120\t121\t0\n",
        ),
        (
            "affected",
            "ctg\t99\t100\t0\nctg\t119\t120\t1\nctg\t120\t121\t0\n",
        ),
    ] {
        for extra in [&[][..], &["--algorithm", "external"][..], &["-sorted"][..]] {
            let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                .args([
                    "intersect",
                    "-a",
                    queries,
                    "-b",
                    variants,
                    "-c",
                    "--variant-overlap",
                    mode,
                ])
                .args(extra)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{mode} {extra:?}: {}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert_eq!(output.stdout, expected.as_bytes(), "{mode} {extra:?}");
        }
    }
}
