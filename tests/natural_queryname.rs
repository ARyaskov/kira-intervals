use std::{fs, process::Command};

#[test]
fn natural_sort_groups_equivalent_numbers_without_merging_identifiers() {
    let root = tempfile::tempdir().unwrap();
    let d = root.path();
    fs::write(d.join("t.bed"), "c\t0\t10\n").unwrap();
    let mut text =
        "@HD\tVN:1.6\tSO:queryname\tSS:queryname:natural\n@SQ\tSN:c\tLN:100\n".to_string();
    for (name, flag) in [
        ("r2", 65),
        ("r02", 65),
        ("r2", 129),
        ("r02", 129),
        ("r10", 65),
        ("r1234567890123456789012345", 65),
    ] {
        text.push_str(&format!(
            "{name}\t{flag}\tc\t1\t60\t2M1N2M\t*\t0\t0\tAAAA\tIIII\n"
        ));
    }
    fs::write(d.join("s.sam"), &text).unwrap();
    let mut commands = vec![vec!["coverage", "-a", "t.bed", "-b", "s.sam", "-counts"]];
    if cfg!(feature = "alignment") {
        commands.push(vec!["multicov", "-bed", "t.bed", "-bams", "s.sam"]);
    }
    for op in commands {
        for mode in ["natural", "queryname", "lexicographical"] {
            let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                .current_dir(d)
                .args(&op)
                .args(["-split", "--unit", "fragment", "--fragment-order", mode])
                .output()
                .unwrap();
            if mode == "lexicographical" {
                assert!(!output.status.success());
                assert!(String::from_utf8_lossy(&output.stderr).contains("bytewise order"));
            } else {
                assert!(
                    output.status.success(),
                    "{op:?} {mode}: {}",
                    String::from_utf8_lossy(&output.stderr)
                );
                assert_eq!(output.stdout, b"c\t0\t10\t4\n");
            }
        }
    }
}
