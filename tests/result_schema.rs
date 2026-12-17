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

fn ok(dir: &Path, args: &[&str]) -> String {
    let out = run(dir, args);
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn rejects(dir: &Path, args: &[&str], message: &str) {
    let out = run(dir, args);
    assert!(!out.status.success(), "{args:?}");
    assert!(
        String::from_utf8_lossy(&out.stderr).contains(message),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn custom_tsv_columns_match_through_text_kint_and_closest() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"), "c\t0\t3\nd\t2\t3\n").unwrap();
    fs::write(d.join("b.tsv"), "tag\t4\tc\t1\t+\n").unwrap();
    ok(
        d,
        &[
            "index",
            "-i",
            "b.tsv",
            "--columns",
            "3,4,2,5",
            "--output",
            "db",
        ],
    );
    let expected = "c\t0\t3\ttag\t4\tc\t1\t+\t2\nd\t2\t3\t.\t-1\t.\t-1\t.\t0\n";
    let join = ["intersect", "-a", "a.bed", "-wao"];
    assert_eq!(
        ok(
            d,
            &[&join[..], &["-b", "b.tsv", "--columns", "3,4,2,5"]].concat()
        ),
        expected
    );
    assert_eq!(ok(d, &[&join[..], &["--index", "db"]].concat()), expected);
    let info = ok(d, &["inspect", "--index", "db"]);
    assert!(info.contains("columns\t3,4,2,5\n"));
    assert!(info.contains("format\tTsv\nfields\t5\n"));
    assert_eq!(
        ok(
            d,
            &[
                "closest",
                "-a",
                "a.bed",
                "-b",
                "b.tsv",
                "--columns",
                "3,4,2,5",
                "-d"
            ]
        ),
        "c\t0\t3\ttag\t4\tc\t1\t+\t0\nd\t2\t3\t.\t-1\t.\t-1\t.\t-1\n"
    );
}

#[test]
fn fixed_width_overrides_resolve_empty_b_and_validate_nonempty_b() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"), "c\t0\t2\n").unwrap();
    fs::write(d.join("b.bed"), "").unwrap();
    let join = ["intersect", "-a", "a.bed", "-loj", "-b", "b.bed"];
    rejects(d, &join, "empty B input");
    assert_eq!(
        ok(d, &[&join[..], &["--b-fields", "6"]].concat()),
        "c\t0\t2\t.\t-1\t-1\t.\t-1\t.\n"
    );
    let close = ["closest", "-a", "a.bed", "-b", "b.bed", "-d"];
    rejects(d, &close, "empty B input");
    assert_eq!(
        ok(d, &[&close[..], &["--b-fields", "3"]].concat()),
        "c\t0\t2\t.\t-1\t-1\t-1\n"
    );
    ok(d, &["index", "-i", "b.bed", "--output", "db"]);
    assert_eq!(
        ok(
            d,
            &[
                "intersect",
                "-a",
                "a.bed",
                "-loj",
                "--index",
                "db",
                "--b-fields",
                "3"
            ]
        ),
        "c\t0\t2\t.\t-1\t-1\n"
    );
    fs::write(d.join("b.bed"), "c\t1\t2\n").unwrap();
    rejects(
        d,
        &[&join[..], &["--b-fields", "6"]].concat(),
        "disagrees with B width",
    );
}

#[test]
fn inconsistent_widths_and_formats_fail_even_in_unvisited_sorted_tail() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"), "c\t0\t2\n").unwrap();
    fs::write(d.join("mixed.bed"), "c\t1\t2\nz\t0\t2\ttail\t0\t+\n").unwrap();
    ok(d, &["index", "-i", "mixed.bed", "--output", "mixed.kint"]);
    rejects(
        d,
        &[
            "intersect",
            "-a",
            "a.bed",
            "--index",
            "mixed.kint",
            "-loj",
            "--b-fields",
            "3",
        ],
        "fixed-width B schema",
    );
    for mode in [vec![], vec!["-sorted"], vec!["--algorithm", "external"]] {
        rejects(
            d,
            &[
                &["intersect", "-a", "a.bed", "-b", "mixed.bed", "-loj"][..],
                &mode,
            ]
            .concat(),
            "mixed B field counts",
        );
    }
    rejects(
        d,
        &["closest", "-a", "a.bed", "-b", "mixed.bed"],
        "mixed B field counts",
    );
    assert_eq!(
        ok(d, &["intersect", "-a", "a.bed", "-b", "mixed.bed", "-c"]),
        "c\t0\t2\t1\n"
    );
    fs::write(d.join("b.vcf"), "c\t2\t.\tA\tT\t.\tPASS\t.\n").unwrap();
    fs::write(d.join("b.bed"), "c\t1\t2\tname\t0\t+\t1\t2\n").unwrap();
    rejects(
        d,
        &["intersect", "-a", "a.bed", "-b", "b.vcf", "b.bed", "-wao"],
        "incompatible B schemas",
    );
    rejects(
        d,
        &["closest", "-a", "a.bed", "-b", "b.vcf", "b.bed"],
        "incompatible B schemas",
    );
}

#[test]
fn sam_uses_unmapped_placeholders_for_outer_join_miss() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.bed"), "d\t0\t2\n").unwrap();
    fs::write(
        d.join("b.sam"),
        "@SQ\tSN:c\tLN:10\nr\t0\tc\t1\t60\t2M\t*\t0\t0\tAA\tII\tNM:i:0\n",
    )
    .unwrap();
    let miss = "d\t0\t2\t*\t4\t*\t0\t255\t*\t*\t0\t0\t*\t*\t.\n";
    assert_eq!(
        ok(d, &["intersect", "-a", "a.bed", "-b", "b.sam", "-loj"]),
        miss
    );
    ok(d, &["index", "-i", "b.sam", "--output", "db"]);
    assert_eq!(
        ok(d, &["intersect", "-a", "a.bed", "--index", "db", "-loj"]),
        miss
    );
    assert_eq!(ok(d, &["closest", "-a", "a.bed", "-b", "b.sam"]), miss);
}
