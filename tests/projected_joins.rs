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
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout).unwrap()
}

#[test]
fn cached_and_legacy_indexes_match_split_and_map() {
    let temp = tempfile::tempdir().unwrap();
    let d = temp.path();
    fs::write(
        d.join("a.bed"),
        "c\t0\t20\ta\t0\t+\t0\t20\t0\t2\t2,2\t0,18\nc\t8\t12\tb\t0\t+\n",
    )
    .unwrap();
    fs::write(
        d.join("b.bed"),
        "c\t0\t20\tb\t2.50\t+\t0\t20\t0\t2\t4,4\t0,16\nc\t2\t4\tc\t5\t-\n",
    )
    .unwrap();
    for extra in [&[][..], &["-split", "--numeric-column", "5"]] {
        ok(
            d,
            &[&["index", "-i", "b.bed", "--output", "db"][..], extra].concat(),
        );
        for params in [
            &["intersect", "-split", "-c"][..],
            &["intersect", "-split", "-wo", "-F", "0.5"],
            &["intersect", "-split", "-v"],
            &["map", "-o", "mean"],
            &["map", "-o", "collapse"],
            &["map", "-s", "-o", "sum"],
        ] {
            let text = ok(d, &[params, &["-a", "a.bed", "-b", "b.bed"]].concat());
            assert_eq!(
                text,
                ok(
                    d,
                    &[params, &["-a", "a.bed", "--index", "db", "--threads", "3"]].concat()
                )
            );
        }
    }
}
