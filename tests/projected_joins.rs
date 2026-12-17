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

#[test]
fn map_and_intersect_inherit_the_same_index_coordinates() {
    let temp = tempfile::tempdir().unwrap();
    let d = temp.path();
    fs::write(d.join("a.vcf"), "c\t10\t.\tAT\tA\t.\t.\t.\n").unwrap();
    fs::write(d.join("b.vcf"), "c\t11\t.\tA\tT\t.\t.\t.\n").unwrap();
    fs::write(d.join("a.tsv"), "a\t9\tc\t11\t+\n").unwrap();
    fs::write(d.join("b.tsv"), "b\t10\tc\t11\t+\n").unwrap();
    for (ext, flag, mode, expected) in [
        ("vcf", "--variant-overlap", "pos", "0"),
        ("vcf", "--variant-overlap", "record", "1"),
        ("vcf", "--variant-overlap", "affected", "1"),
        ("tsv", "--columns", "3,2,4,5", "1"),
    ] {
        ok(
            d,
            &[
                "index",
                "-i",
                &format!("b.{ext}"),
                flag,
                mode,
                "--output",
                "db",
            ],
        );
        let input = format!("a.{ext}");
        for op in [
            &["intersect", "-c"][..],
            &["map", "-o", "count", "-c", "2", "-null", "0"],
        ] {
            let args = [op, &["-a", &input, "--index", "db"]].concat();
            assert_eq!(ok(d, &args).trim().split('\t').next_back(), Some(expected));
            assert!(
                !run(
                    d,
                    &[
                        &args[..],
                        &[
                            flag,
                            if ext == "tsv" {
                                "1,2,3"
                            } else if mode == "pos" {
                                "record"
                            } else {
                                "pos"
                            }
                        ]
                    ]
                    .concat()
                )
                .status
                .success()
            );
        }
    }
}
