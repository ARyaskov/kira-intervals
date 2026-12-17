use std::{fs, process::Command};

#[test]
fn builders_validate_full_spans_before_replacing_an_index() {
    let d = tempfile::tempdir().unwrap();
    let input = d.path().join("x.vcf");
    let output = d.path().join("db");
    for mode in [&[][..], &["-sorted"], &["--algorithm", "external"]] {
        for layout in [&[][..], &["--sectioned"]] {
            for (pos, reference, alt, info, valid) in [
                (10, "A", "C", ".", true),
                (11, "A", "C", ".", false),
                (10, "AT", "A", ".", false),
                (9, "A", "<DEL>", "SVLEN=-2", false),
            ] {
                fs::write(
                    &input,
                    format!(
                        "##contig=<ID=c,length=10>\nc\t{pos}\t.\t{reference}\t{alt}\t.\t.\t{info}\n"
                    ),
                )
                .unwrap();
                let previous = fs::read(&output).ok();
                let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                    .current_dir(d.path())
                    .args([
                        "index",
                        "-i",
                        "x.vcf",
                        "--variant-overlap",
                        "pos",
                        "--output",
                        "db",
                    ])
                    .args(mode)
                    .args(layout)
                    .output()
                    .unwrap();
                let stderr = String::from_utf8_lossy(&result.stderr);
                assert_eq!(
                    result.status.success(),
                    valid,
                    "{mode:?} {layout:?} {pos} {stderr}"
                );
                if !valid {
                    assert!(stderr.contains("exceeds reference length"), "{stderr}");
                    assert_eq!(previous, fs::read(&output).ok());
                }
            }
        }
    }
}
