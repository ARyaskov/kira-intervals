use std::{
    fs,
    io::Write,
    path::Path,
    process::{Command, Output, Stdio},
};

fn cli(directory: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(directory)
        .args(args)
        .output()
        .unwrap()
}

fn assert_stdout(output: Output, expected: &str) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, expected.as_bytes());
}

#[test]
fn endpoint_sweep_and_persistent_paths_agree_on_duplicates_and_empty_ranges() {
    let workspace = tempfile::tempdir().unwrap();
    let directory = workspace.path();
    fs::write(
        directory.join("a.bed"),
        "chr2\t5\t8\nchr1\t6\t9\nchr1\t7\t7\n",
    )
    .unwrap();
    fs::write(
        directory.join("b.bed"),
        "chr2\t0\t100\nchr2\t8\t10\nchr1\t0\t8\nchr1\t0\t8\nchr1\t7\t7\n",
    )
    .unwrap();
    fs::write(directory.join("genome"), "chr2\t100\nchr1\t100\n").unwrap();
    let expected = "chr2\t5\t8\t1\nchr1\t6\t9\t2\nchr1\t7\t7\t0\n";
    for options in [
        vec![],
        vec!["--algorithm", "indexed"],
        vec!["-sorted", "-g", "genome"],
    ] {
        let mut args = vec!["intersect", "-a", "a.bed", "-b", "b.bed", "-c"];
        args.extend(options);
        assert_stdout(cli(directory, &args), expected);
    }
    assert_stdout(
        cli(directory, &["index", "-i", "b.bed", "--output", "db.kint"]),
        "",
    );
    assert_stdout(
        cli(
            directory,
            &["intersect", "-a", "a.bed", "--index", "db.kint", "-c"],
        ),
        expected,
    );
    fs::write(directory.join("batch.tsv"), "kira-intervals-batch\t1\nx\tcount\tchr1:7-8\ny\texists\tmissing:0-10\nz\tquery\tchr2:9-10\n").unwrap();
    assert_stdout(
        cli(
            directory,
            &["batch", "--index", "db.kint", "--manifest", "batch.tsv"],
        ),
        "x\t2\ny\t0\nz\tchr2\t0\t100\nz\tchr2\t8\t10\n",
    );
    let invalid = cli(
        directory,
        &["intersect", "-a", "a.bed", "-b", "b.bed", "-sorted"],
    );
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("out of order"));
}

#[test]
fn stdin_supports_short_buffer_reads_and_final_line_without_newline() {
    let mut process = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(["convert", "--buffer-size", "2", "--format", "gff"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    process
        .stdin
        .take()
        .unwrap()
        .write_all(b"ctg\ttest\tgene\t4294967297\t4294967300\t.\t+\t.\tID=f")
        .unwrap();
    assert_stdout(
        process.wait_with_output().unwrap(),
        "ctg\t4294967296\t4294967300\n",
    );
}

#[cfg(feature = "compression")]
#[test]
fn gzip_detection_validates_members_and_output_round_trips() {
    use flate2::{Compression, write::GzEncoder};

    fn member(input: &[u8]) -> Vec<u8> {
        let mut writer = GzEncoder::new(Vec::new(), Compression::fast());
        writer.write_all(input).unwrap();
        writer.finish().unwrap()
    }

    let workspace = tempfile::tempdir().unwrap();
    let directory = workspace.path();
    let mut input = member(b"ctg\t2\t4\n");
    input.extend(member(b"ctg\t4\t8\n"));
    fs::write(directory.join("input.bed"), &input).unwrap();
    let output = cli(
        directory,
        &["merge", "-i", "input.bed", "--gzip", "--stats"],
    );
    assert!(output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("command=merge"));
    fs::write(directory.join("output.bed"), output.stdout).unwrap();
    assert_stdout(
        cli(directory, &["convert", "-i", "output.bed"]),
        "ctg\t2\t8\n",
    );

    input.truncate(input.len() - 3);
    fs::write(directory.join("bad.bed"), input).unwrap();
    assert!(
        !cli(directory, &["validate", "-i", "bad.bed"])
            .status
            .success()
    );
}

#[cfg(feature = "alignment")]
#[test]
fn bam_coverage_preserves_logical_reads_and_sparse_split_depth() {
    let workspace = tempfile::tempdir().unwrap();
    let directory = workspace.path();
    fs::write(directory.join("genome"), "ctg\t20\n").unwrap();
    fs::write(
        directory.join("reads.bed"),
        "ctg\t2\t12\tread\t42\t+\t2\t12\t0\t2\t3,2\t0,8\n",
    )
    .unwrap();
    fs::write(directory.join("regions.bed"), "ctg\t0\t15\nctg\t5\t10\n").unwrap();
    let bam = cli(
        directory,
        &["bedtobam", "-i", "reads.bed", "-g", "genome", "-bed12"],
    );
    assert!(
        bam.status.success(),
        "{}",
        String::from_utf8_lossy(&bam.stderr)
    );
    fs::write(directory.join("reads.bam"), bam.stdout).unwrap();
    assert_stdout(
        cli(
            directory,
            &["coverage", "-a", "regions.bed", "-b", "reads.bam", "-split"],
        ),
        "ctg\t0\t15\t1\t5\t15\t0.3333333\nctg\t5\t10\t0\t0\t5\t0.0000000\n",
    );
    assert_stdout(
        cli(
            directory,
            &["genomecov", "-ibam", "reads.bam", "-bg", "-split"],
        ),
        "ctg\t2\t5\t1\nctg\t10\t12\t1\n",
    );
}
