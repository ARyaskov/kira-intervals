use std::{
    fmt::Write,
    fs,
    path::Path,
    process::{Command, Output},
};

fn cli(dir: &Path, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .args(flags)
        .output()
        .unwrap()
}

fn success(output: Output) -> Vec<u8> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

#[test]
fn sorted_build_matches_legacy_bytes_for_both_layouts() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut data = String::new();
    for chrom in ["a", "b"] {
        for i in 0..9000 {
            let end = if i % 20 == 1 {
                i
            } else {
                i + (9001 - i % 1000) * 2
            };
            writeln!(data, "{chrom}\t{i}\t{end}\tname{i}").unwrap();
        }
        writeln!(data, "{chrom}\t9000\t9001\tlast").unwrap();
    }
    fs::write(path.join("a.bed"), data).unwrap();
    for layout in [None, Some("--sectioned"), Some("--compact")] {
        let mut args = vec!["index", "-i", "a.bed", "--output", "in-memory"];
        args.extend(layout);
        success(cli(path, &args));
        args[4] = "bounded";
        args.extend(["-sorted", "--memory-limit", "256K"]);
        success(cli(path, &args));
        let ordinary = fs::read(path.join("in-memory")).unwrap();
        let bounded = fs::read(path.join("bounded")).unwrap();
        assert!(bounded.len() > 256 * 1024);
        assert_eq!(ordinary, bounded);
        let mut inspect = vec!["inspect", "--index", "bounded", "--verify-source", "a.bed"];
        inspect.extend(layout.filter(|flag| *flag == "--sectioned"));
        success(cli(path, &inspect));
    }
}

#[test]
fn external_build_sorts_stable_records_and_checks_original_provenance() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut data = "##fileformat=VCFv4.5\n##contig=<ID=c,length=100000>\n##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Structural length\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".to_owned();
    for i in (1..=5000).rev() {
        writeln!(data, "c\t{i}\tfirst\tA\t<DEL>\t.\tPASS\tSVLEN=20").unwrap();
        writeln!(data, "c\t{i}\tsecond\tA\t<DEL>\t.\tPASS\tSVLEN=10").unwrap();
    }
    fs::write(path.join("a.vcf"), data).unwrap();
    success(cli(
        path,
        &[
            "index",
            "-i",
            "a.vcf",
            "--output",
            "in-memory",
            "--variant-overlap",
            "affected",
        ],
    ));
    success(cli(
        path,
        &[
            "index",
            "-i",
            "a.vcf",
            "--output",
            "bounded",
            "--variant-overlap",
            "affected",
            "--algorithm",
            "external",
            "--tmp-dir",
            ".",
            "--memory-limit",
            "256K",
        ],
    ));
    assert_eq!(
        fs::read(path.join("in-memory")).unwrap(),
        fs::read(path.join("bounded")).unwrap()
    );
    success(cli(
        path,
        &["inspect", "--index", "bounded", "--verify-source", "a.vcf"],
    ));

    let rejected = cli(
        path,
        &["index", "-i", "a.vcf", "--output", "bounded", "-sorted"],
    );
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("not sorted"));
    assert_eq!(
        fs::read(path.join("in-memory")).unwrap(),
        fs::read(path.join("bounded")).unwrap()
    );
}

#[test]
fn projected_and_paged_disk_builds_match_in_memory_serialization() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut rows = String::new();
    for (name, start) in [("a", 0), ("b", 0), ("b", 91)]
        .into_iter()
        .chain((1..100).map(|i| ("c", i * 13)))
    {
        writeln!(
            rows,
            "{name}\t{start}\t{}\tread\t1.5\t+\t{start}\t{}\t0\t2\t2,2\t0,16",
            start + 20,
            start + 20
        )
        .unwrap();
    }
    fs::write(path.join("source.bed"), rows).unwrap();
    for layout in [
        &["-split", "--numeric-column", "5"][..],
        &["--sectioned", "--section-page-bytes", "1024"],
    ] {
        let mut options = vec!["index", "-i", "source.bed", "--output", "ordinary"];
        options.extend(layout);
        success(cli(path, &options));
        let ordinary = fs::read(path.join("ordinary")).unwrap();
        options[4] = "bounded";
        options.extend(["--memory-limit", "256K"]);
        for sort in [&["-sorted"][..], &["--algorithm", "external"]] {
            let mut bounded = options.clone();
            bounded.extend(sort);
            success(cli(path, &bounded));
            assert_eq!(
                ordinary,
                fs::read(path.join("bounded")).unwrap(),
                "{bounded:?}"
            );
        }
    }
}
