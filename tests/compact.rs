use std::{fs, path::Path, process::Command};
fn output(dir: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .args(args)
        .current_dir(dir)
        .output()
        .unwrap()
}
fn run(dir: &Path, args: &[&str]) -> String {
    let r = output(dir, args);
    assert!(
        r.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&r.stderr)
    );
    String::from_utf8(r.stdout).unwrap()
}

#[test]
fn large_unused_columns_are_not_retained() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a"), "c\t0\t10\n").unwrap();
    fs::write(d.join("g"), "c\t20\n").unwrap();
    fs::write(
        d.join("b"),
        format!("c\t0\t10\t{}\t3\t+\n", "X".repeat(4096)).repeat(100),
    )
    .unwrap();
    for (cmd, extra, answer) in [
        ("map", vec![], "c\t0\t10\t300\n"),
        ("coverage", vec!["-mean"], "c\t0\t10\t100.0000000\n"),
        ("intersect", vec!["-f", "1", "-c"], "c\t0\t10\t100\n"),
        (
            "jaccard",
            vec![],
            "intersection\tunion\tjaccard\tn_intersections\n10\t10\t1\t1\n",
        ),
    ] {
        let mut args = vec![cmd, "-a", "a", "-b", "b", "--memory-limit", "48K"];
        args.extend(extra);
        assert_eq!(run(d, &args), answer);
    }
    assert_eq!(
        run(
            d,
            &["complement", "-i", "b", "-g", "g", "--memory-limit", "48K"]
        ),
        "c\t10\t20\n"
    );
}

#[test]
fn map_defers_field_errors_and_preserves_text_and_strands() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a"), "c\t1\t2\tx\t0\t+\n").unwrap();
    fs::write(
        d.join("b"),
        "d\t1\t2\nc\t1\t2\ty\tbad\t-\nc\t1\t2\tz\t03.00\t+\n",
    )
    .unwrap();
    for (op, value) in [("sum", "3"), ("collapse", "03.00"), ("distinct", "03.00")] {
        assert_eq!(
            run(d, &["map", "-a", "a", "-b", "b", "-s", "-o", op]),
            format!("c\t1\t2\tx\t0\t+\t{value}\n")
        );
    }
    let args = ["map", "-a", "a", "-b", "b"];
    assert!(!output(d, &args).status.success());
    fs::write(d.join("a"), "d\t1\t2\n").unwrap();
    assert!(String::from_utf8_lossy(&output(d, &args).stderr).contains("lacks column"));
}

#[test]
fn simultaneous_contig_maps_reserve_their_initial_nodes_and_vectors() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("one"), "a\t1\t2\n").unwrap();
    fs::write(d.join("zero"), "").unwrap();
    let args = |other| ["jaccard", "-a", "one", "-b", other, "--memory-limit", "920"];
    assert!(run(d, &args("zero")).ends_with("0\t1\t0\t0\n"));
    let result = output(d, &args("one"));
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("memory-limit"));
}
