use std::{fs, process::Command};

#[test]
fn bed_v1_roundtrip_preserves_present_fields_and_row_order() {
    let dir = tempfile::tempdir().unwrap();
    let bed = dir.path().join("regions.bed");
    let table = dir.path().join("regions.tsv");
    let original = "c\t1\t20\tname\t0\t?\t3\t18\t0\t2\t4,5,\t0,14,\t\tvalue:like,length\t0007\nc\t4\t6\nc\t2\t8\tother\t17\t-\n";
    fs::write(&bed, original).unwrap();
    let run = |path: &std::path::Path, a, b, coords| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .args(["table", "-i"])
            .arg(path)
            .args([
                "--from",
                a,
                "--to",
                b,
                "--coordinates",
                coords,
                "--schema",
                "bed-v1",
            ])
            .output()
            .unwrap()
    };
    for (kind, coords) in [
        ("bioframe", "bed"),
        ("pyranges", "bed"),
        ("genomicranges", "hts"),
    ] {
        let exported = run(&bed, "bed", kind, coords);
        assert!(
            exported.status.success(),
            "{}",
            String::from_utf8_lossy(&exported.stderr)
        );
        let exported = String::from_utf8(exported.stdout).unwrap();
        if kind == "genomicranges" {
            assert!(exported.contains("c\t2\t20\t*\tname"));
        }
        let rearranged = exported
            .lines()
            .map(|line| line.split('\t').rev().collect::<Vec<_>>().join("\t"))
            .collect::<Vec<_>>()
            .join("\n");
        fs::write(&table, rearranged).unwrap();
        let restored = run(&table, kind, "bed", coords);
        assert!(
            restored.status.success(),
            "{}",
            String::from_utf8_lossy(&restored.stderr)
        );
        assert_eq!(restored.stdout, original.as_bytes());
    }
}
