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

use kira_intervals::memory::{Class, Pool};
#[test]
fn reservations_share_one_limit_and_release_on_failure() {
    let pool = Pool::new(256);
    let mut a = pool.reserve(Class::Active, 160).unwrap();
    {
        let _scratch = pool.reserve(Class::Scratch, 96).unwrap();
        assert!(a.grow(1).is_err());
        assert_eq!(pool.available(), 0);
    }
    a.grow(96).unwrap();
    drop(a);
    assert_eq!(pool.available(), 256);
    let usage = pool.usage();
    assert_eq!(usage.peak, 256);
    assert_eq!(usage.peaks, [0, 256, 96]);
}
fn fails(d: &Path, args: &[&str]) {
    let r = output(d, args);
    let text = String::from_utf8_lossy(&r.stderr);
    assert!(
        !r.status.success() && text.contains("memory-limit"),
        "{args:?} {text}"
    );
}
fn stats(d: &Path, args: &[&str]) -> std::collections::HashMap<String, usize> {
    let r = output(d, &[args, &["--stats"]].concat());
    assert!(
        r.status.success(),
        "{:?}",
        String::from_utf8_lossy(&r.stderr)
    );
    let fields: std::collections::HashMap<_, _> = String::from_utf8(r.stderr)
        .unwrap()
        .split_whitespace()
        .filter_map(|s| {
            let (k, v) = s.split_once('=')?;
            Some((k.to_owned(), v.parse().ok()?))
        })
        .collect();
    assert!(fields["memory_peak_reserved_bytes"] <= fields["memory_limit_bytes"]);
    for k in [
        "memory_index_bytes",
        "memory_active_bytes",
        "memory_scratch_bytes",
        "spill_bytes",
    ] {
        assert!(fields.contains_key(k));
    }
    fields
}
#[test]
fn header_lengths_and_local_names_are_bounded() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    for (file, template) in [
        ("a.sam", "@SQ\tSN:c#\tLN:100\n"),
        ("a.vcf", "##contig=<ID=c#,length=100>\n"),
        ("n.vcf", "##contig=<ID=c#>\n"),
    ] {
        fs::write(
            d.join(file),
            (0..50)
                .map(|i| template.replace("c#", &format!("c{i}")))
                .collect::<String>(),
        )
        .unwrap();
        fails(d, &["validate", "-i", file, "--memory-limit", "1K"]);
        let f = stats(d, &["validate", "-i", file, "--memory-limit", "64K"]);
        assert!(f["memory_active_bytes"] >= 4800);
    }
}
#[test]
fn pair_maps_are_charged_and_then_released() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a"), "c\t0\t10\td\t0\t10\n".repeat(10)).unwrap();
    fs::write(d.join("b"), "c\t0\t1\td\t0\t1\n".repeat(100)).unwrap();
    let args = ["pairtopair", "-a", "a", "-b", "b"];
    let f = stats(d, &[&args[..], &["-c"]].concat());
    assert_eq!(f["memory_scratch_bytes"], 8000);
    let limit = f["memory_index_bytes"].to_string();
    fails(d, &[&args[..], &["-c", "--memory-limit", &limit]].concat());
    assert_eq!(
        run(d, &[&args[..], &["-u", "--memory-limit", &limit]].concat())
            .lines()
            .count(),
        10
    );
}
#[test]
fn histogram_bins_and_spilled_bytes_are_visible() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("sizes"), "c\t32\n").unwrap();
    fs::write(
        d.join("stairs"),
        (0..32)
            .map(|i| format!("c\t{i}\t{}\n", i + 1).repeat(i + 1))
            .collect::<String>(),
    )
    .unwrap();
    let args = ["genomecov", "-sorted", "-i", "stairs", "-g", "sizes"];
    fails(d, &[&args[..], &["--memory-limit", "1024"]].concat());
    let f = stats(d, &args);
    assert!(f["memory_scratch_bytes"] >= 32 * 96);
    let f = stats(
        d,
        &[
            "sort",
            "-i",
            "stairs",
            "--algorithm",
            "external",
            "--memory-limit",
            "8K",
        ],
    );
    assert!(f["spill_bytes"] > 0);
    fs::write(d.join("a"), "c\t0\t32\n").unwrap();
    for plan in [&[][..], &["-sorted"]] {
        let f = stats(
            d,
            &[&["coverage", "-hist", "-a", "a", "-b", "stairs"][..], plan].concat(),
        );
        assert!(f["memory_scratch_bytes"] >= 32 * 96);
    }
}
#[test]
fn distinct_streams_values_and_frees_each_group() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let group = "z\na\nz\n";
    let mut rows = String::new();
    for i in 0..100 {
        for v in group.lines() {
            rows += &format!("{i}\t{v}\n");
        }
    }
    fs::write(d.join("v"), rows).unwrap();
    let args = [
        "groupby",
        "-i",
        "v",
        "-g",
        "1",
        "-c",
        "2",
        "-o",
        "distinct",
        "--memory-limit",
        "256",
    ];
    assert_eq!(
        run(d, &args),
        (0..100).map(|i| format!("{i}\ta,z\n")).collect::<String>()
    );
    assert!(stats(d, &args)["memory_active_bytes"] > 192);
}
