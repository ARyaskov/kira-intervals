use std::{fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn assert_error(output: std::process::Output, expected: &str) {
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(expected), "{stderr}");
}

#[test]
fn validates_sam_against_its_own_reference_dictionary() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("query.bed"), "c\t8\t14\n").unwrap();
    let coverage = ["coverage", "-a", "query.bed", "-b", "data.sam", "-counts"];
    for (sq, name, pos, cigar, expected) in [
        ("@SQ\tSN:c\tLN:10\n", "c", 10, "4M", "reference length"),
        (
            "@SQ\tSN:c\tLN:10\n",
            "d",
            1,
            "4M",
            "absent from the SAM @SQ",
        ),
        (
            "@SQ\tSN:c\tLN:10\n",
            "c",
            1,
            "4I",
            "consumes no reference bases",
        ),
        (
            "@SQ\tSN:c\tLN:10\tTP:circular\n",
            "c",
            10,
            "4M",
            "origin of a circular reference",
        ),
        ("@SQ\tSN:c\tLN:10\tTP:unknown\n", "c", 1, "4M", "topology"),
        ("@SQ\tSN:c\tLN:0\n", "c", 1, "4M", "must be positive"),
        ("@SQ\tSN:c\n", "c", 1, "4M", "LN reference length"),
        ("", "c", 1, "4I", "consumes no reference bases"),
    ] {
        fs::write(
            dir.join("data.sam"),
            format!("{sq}r\t0\t{name}\t{pos}\t60\t{cigar}\t*\t0\t0\tAAAA\tIIII\n"),
        )
        .unwrap();
        assert_error(run(dir, &["validate", "-i", "data.sam"]), expected);
        assert_error(run(dir, &coverage), expected);
    }

    for header in ["", "@SQ\tSN:c\tLN:10\n", "@SQ\tSN:c\tLN:10\tTP:circular\n"] {
        fs::write(
            dir.join("data.sam"),
            format!("{header}r\t0\tc\t10\t60\t1M\t*\t0\t0\tA\tI\n"),
        )
        .unwrap();
        let output = run(dir, &coverage);
        assert!(output.status.success(), "{:?}", output.stderr);
        assert_eq!(output.stdout, b"c\t8\t14\t1\n");
    }
}

#[cfg(feature = "alignment")]
#[test]
fn coverage_agrees_on_alignment_bounds_in_sam_bam_and_cram() {
    use kira_bam::{BamReader, BamWriter, types::OutputFormat};
    use noodles_sam::alignment::RecordBuf;
    use std::io::Cursor;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let fasta = dir.join("ref.fa");
    // Supply the encoder enough bases to write deliberately out-of-bounds
    // records while retaining the shorter @SQ length for the reader.
    fs::write(&fasta, ">c\nAAAAAAAAAAAAAA\n").unwrap();
    fs::write(dir.join("ref.fa.fai"), "c\t14\t3\t14\t15\n").unwrap();
    fs::write(dir.join("query.bed"), "c\t8\t10\nc\t10\t14\n").unwrap();
    for (pos, cigar, topology, expected) in [
        (7, "4M", "", None),
        (10, "4M", "", Some("reference length")),
        (7, "4I", "", Some("consumes no reference bases")),
        (
            10,
            "4M",
            "\tTP:circular",
            Some("origin of a circular reference"),
        ),
    ] {
        let sam = format!(
            "@SQ\tSN:c\tLN:10{topology}\nr\t0\tc\t{pos}\t60\t{cigar}\t*\t0\t0\tAAAA\tIIII\n"
        );
        fs::write(dir.join("data.sam"), &sam).unwrap();
        for (path, format) in [
            ("data.bam", OutputFormat::Bam),
            ("data.cram", OutputFormat::Cram),
        ] {
            // An insertion-only record cannot form a reference-encoded
            // CRAM slice in the fixture writer.
            if path == "data.cram" && cigar == "4I" {
                continue;
            }
            let mut reader =
                BamReader::from_reader(Cursor::new(sam.clone().into_bytes()), None).unwrap();
            let mut writer = BamWriter::create_with_reference(
                Some(&dir.join(path)),
                reader.header().clone(),
                format,
                (path == "data.cram").then_some(&fasta),
            )
            .unwrap();
            writer.write_header().unwrap();
            let mut record = RecordBuf::default();
            assert!(reader.read_record_buf(&mut record).unwrap());
            writer.write_record_buf(&record).unwrap();
            writer.finish().unwrap();
        }

        let base = ["coverage", "-a", "query.bed", "-b"];
        for path in ["data.sam", "data.bam", "data.cram"] {
            if path == "data.cram" && cigar == "4I" {
                continue;
            }
            let args = [&base[..], &[path, "-counts"]].concat();
            let output = if path == "data.cram" {
                run(dir, &[&args[..], &["--reference", "ref.fa"]].concat())
            } else {
                run(dir, &args)
            };
            if let Some(expected) = expected {
                assert_error(output, expected);
            } else {
                assert!(output.status.success(), "{path}: {:?}", output.stderr);
                assert_eq!(output.stdout, b"c\t8\t10\t1\nc\t10\t14\t0\n");
            }
        }
    }
}
