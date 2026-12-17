use std::{fmt::Write, fs, path::Path, process::Command};

fn run(dir: &Path, args: &[&str]) -> Vec<u8> {
    let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

#[test]
fn batch_loads_and_evicts_contigs_in_manifest_order() {
    let directory = tempfile::tempdir().unwrap();
    let directory = directory.path();
    let mut source = String::new();
    for name in ["a", "b", "c", "d"] {
        for i in 0..4800 {
            writeln!(source, "{name}\t{i}\t{}\t{name}{i:04}", i + 1).unwrap();
        }
    }
    fs::write(directory.join("source.bed"), source).unwrap();
    fs::write(directory.join("aliases"), "alias\ta\n").unwrap();
    fs::write(
        directory.join("jobs"),
        "kira-intervals-batch\t1\nx\tcount\talias:0-4800\ny\texists\tb:0-1\nz\tquery\tc:1-2\nw\tcount\td:0-4800\nrepeat\tquery\talias:0-1\nmiss\tcount\te:0-1\n",
    ).unwrap();

    for (filename, layout) in [("full.kint", None), ("sections.ksec", Some("--sectioned"))] {
        let mut options = vec![
            "index",
            "-i",
            "source.bed",
            "--output",
            filename,
            "--aliases",
            "aliases",
        ];
        options.extend(layout);
        run(directory, &options);
    }
    // The entire container exceeds the batch limit. Several sections are
    // accessed, including a repeat of the first after other sections fill the cache.
    assert!(fs::metadata(directory.join("sections.ksec")).unwrap().len() > 1_048_576);
    let full = run(
        directory,
        &[
            "batch",
            "--manifest",
            "jobs",
            "--index",
            "full.kint",
            "--aliases",
            "aliases",
        ],
    );
    let sections = run(
        directory,
        &[
            "batch",
            "--sectioned",
            "--manifest",
            "jobs",
            "--index",
            "sections.ksec",
            "--aliases",
            "aliases",
            "--memory-limit",
            "1M",
        ],
    );
    assert_eq!(sections, full);
    assert_eq!(
        sections,
        b"x\t4800\ny\t1\nz\tc\t1\t2\tc0001\nw\t4800\nrepeat\ta\t0\t1\ta0000\nmiss\t0\n"
    );
}
