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

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn error(output: Output, expected: &str) {
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(expected),
        "{:?}",
        output
    );
}

const HEADER: &str = "@SQ\tSN:c\tLN:20000\n@SQ\tSN:d\tLN:20000\n@RG\tID:A\n@RG\tID:B\n";

fn row(name: &str, flag: u16, chrom: &str, pos: usize, quality: u8, group: &str) -> String {
    format!("{name}\t{flag}\t{chrom}\t{pos}\t{quality}\t4M\t*\t0\t0\tAAAA\tIIII\tRG:Z:{group}\n")
}

#[test]
fn grouping_order_preserves_read_groups_contigs_and_first_mate_strand() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    fs::write(dir.join("targets.bed"), "c\t0\t20\ta\t0\t+\nc\t20\t100\tb\t0\t+\nc\t100\t220\tc\t0\t+\nc\t0\t220\td\t0\t-\nd\t0\t20\te\t0\t+\n").unwrap();
    let mut records = [
        ("r0", 145, "c", 201, 60, "A"),
        ("r0", 65, "c", 1, 60, "B"),
        ("r0", 65, "c", 1, 60, "A"),
        ("r0", 129, "c", 1, 60, "B"),
        ("r0", 65, "d", 1, 60, "A"),
        ("r0", 321, "c", 201, 60, "A"),
        ("r0", 129, "d", 9, 0, "A"),
        ("r1", 145, "c", 201, 60, "A"),
    ];
    for (mode, sorting) in [
        ("arbitrary", false),
        ("queryname", false),
        ("external", false),
        ("coordinate", true),
    ] {
        if sorting {
            records.sort_by_key(|&(_, _, chr, pos, _, _)| (chr, pos));
        }
        let mut sam = HEADER.to_owned();
        for (name, flag, chrom, pos, quality, group) in records {
            sam.push_str(&row(name, flag, chrom, pos, quality, group));
        }
        fs::write(dir.join("reads.sam"), sam).unwrap();
        let output = run(
            dir,
            &[
                "coverage",
                "-a",
                "targets.bed",
                "-b",
                "reads.sam",
                "--unit",
                "fragment",
                "--fragment-order",
                mode,
                "-q",
                "10",
                "-s",
                "-counts",
            ],
        );
        assert_eq!(
            success(output),
            "c\t0\t20\ta\t0\t+\t2\nc\t20\t100\tb\t0\t+\t0\nc\t100\t220\tc\t0\t+\t1\nc\t0\t220\td\t0\t-\t1\nd\t0\t20\te\t0\t+\t1\n",
            "{mode}"
        );
    }
}

#[test]
fn bad_order_and_cross_run_duplicate_mates_are_rejected() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    fs::write(dir.join("targets.bed"), "c\t0\t20\n").unwrap();
    let args = [
        "coverage",
        "-a",
        "targets.bed",
        "-b",
        "reads.sam",
        "--unit",
        "fragment",
        "--memory-limit",
        "64K",
        "-counts",
        "--fragment-order",
    ];
    let mut records = HEADER.to_owned();
    records.push_str(&row("r2", 65, "c", 9, 60, "A"));
    records.push_str(&row("r1", 65, "c", 1, 60, "A"));
    fs::write(dir.join("reads.sam"), &records).unwrap();
    error(
        run(dir, &[&args[..], &["queryname"]].concat()),
        "queryname input is out",
    );
    error(
        run(dir, &[&args[..], &["coordinate"]].concat()),
        "coordinate input is out",
    );
    error(
        run(dir, &[&args[..], &["queryname", "--tmp-dir", "."]].concat()),
        "--tmp-dir requires",
    );
    records = HEADER.to_owned();
    records.push_str(&row("dup", 65, "c", 1, 60, "A"));
    for i in 0..300 {
        records.push_str(&row(&format!("r{i:04}"), 65, "c", i + 1, 60, "A"));
    }
    records.push_str(&row("dup", 65, "c", 10000, 60, "A"));
    fs::write(dir.join("reads.sam"), records).unwrap();
    for mode in ["external", "coordinate"] {
        error(
            run(dir, &[&args[..], &[mode]].concat()),
            "ambiguous primary mate for template \"dup\"",
        );
    }
}

#[cfg(feature = "alignment")]
#[test]
fn multicov_releases_finished_groups_under_a_shared_small_budget() {
    use kira_bam::{BamReader, BamWriter, types::OutputFormat};
    use noodles_sam::alignment::RecordBuf;
    use std::io::Cursor;
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    fs::write(dir.join("targets.bed"), "c\t0\t10000\n").unwrap();
    fs::create_dir(dir.join("spill")).unwrap();
    let fixture = |by_name: bool, file: &str| {
        let mut sam = HEADER.to_owned();
        for i in 0..600 {
            let name = format!("r{i:04}");
            sam.push_str(&row(&name, 65, "c", 1 + i * 4, 60, "A"));
            if by_name {
                sam.push_str(&row(&name, 129, "c", 6001 + i * 4, 60, "A"));
            }
        }
        if !by_name {
            for i in 0..600 {
                sam.push_str(&row(&format!("r{i:04}"), 129, "c", 6001 + i * 4, 60, "A"));
            }
        }
        let mut reader = BamReader::from_reader(Cursor::new(sam.into_bytes()), None).unwrap();
        let mut writer = BamWriter::create_with_reference(
            Some(&dir.join(file)),
            reader.header().clone(),
            OutputFormat::Bam,
            None::<&Path>,
        )
        .unwrap();
        writer.write_header().unwrap();
        let mut record = RecordBuf::default();
        while reader.read_record_buf(&mut record).unwrap() {
            writer.write_record_buf(&record).unwrap();
        }
        writer.finish().unwrap();
    };
    fixture(true, "name.bam");
    fixture(false, "coordinate.bam");
    let base = [
        "multicov",
        "-bed",
        "targets.bed",
        "--unit",
        "fragment",
        "--memory-limit",
        "64K",
    ];
    error(
        run(dir, &[&base[..], &["-bams", "name.bam"]].concat()),
        "fragment grouping exceeds",
    );
    for (mode, file) in [
        ("queryname", "name.bam"),
        ("external", "coordinate.bam"),
        ("coordinate", "coordinate.bam"),
    ] {
        let output = run(
            dir,
            &[
                &base[..],
                &["--stats", "--fragment-order", mode, "-bams", file],
                if mode == "queryname" {
                    &[][..]
                } else {
                    &["--tmp-dir", "spill"]
                },
            ]
            .concat(),
        );
        let diagnostics = String::from_utf8(output.stderr.clone()).unwrap();
        assert_eq!(success(output), "c\t0\t10000\t600\n", "{mode}");
        let spill = diagnostics
            .split_whitespace()
            .find_map(|item| item.strip_prefix("spill_bytes="))
            .unwrap()
            .parse::<u64>()
            .unwrap();
        assert_eq!(spill != 0, mode != "queryname");

        assert_eq!(fs::read_dir(dir.join("spill")).unwrap().count(), 0);
    }
}

#[test]
fn genomecov_fragment_union_preserves_deletion_and_mate_gap_policy() {
    let root = tempfile::tempdir().unwrap();
    let dir = root.path();
    fs::write(dir.join("sizes"), "c\t20000\nd\t20000\n").unwrap();
    let sam = format!(
        "{HEADER}r\t65\tc\t1\t60\t2M2D2M\t*\t0\t0\tAAAA\tIIII\tRG:Z:A\n{}",
        row("r", 129, "c", 5, 60, "A")
    );
    fs::write(dir.join("reads.sam"), sam).unwrap();
    for mode in ["arbitrary", "queryname", "external", "coordinate"] {
        assert_eq!(
            success(run(
                dir,
                &[
                    "genomecov",
                    "-i",
                    "reads.sam",
                    "-g",
                    "sizes",
                    "--unit",
                    "fragment",
                    "--fragment-order",
                    mode,
                    "-bg"
                ]
            )),
            "c\t0\t2\t1\nc\t4\t8\t1\n",
            "{mode}"
        );
    }
}
