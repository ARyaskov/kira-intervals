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

fn rejects(dir: &Path, args: &[&str], message: &str) {
    let result = run(dir, args);
    assert!(
        !result.status.success() && result.stdout.is_empty(),
        "{args:?}"
    );
    let text = String::from_utf8_lossy(&result.stderr);
    assert!(text.contains(message), "{args:?}: {text}");
}

#[test]
fn sequence_identity_survives_indexing_without_a_global_assembly() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let row = "r\t0\tc\t1\t60\t1M\t*\t0\t0\tA\t*";
    let sam = |hash: &str, topology: &str| {
        format!(
            "@SQ\tSN:c\tLN:20\tAS:one\tM5:{hash}\tTP:{topology}\n@SQ\tSN:z\tLN:5\tAS:two\n{row}\n"
        )
    };
    fs::write(d.join("b.sam"), sam(&"a".repeat(32), "linear")).unwrap();
    ok(d, &["index", "-i", "b.sam", "--output", "db"]);
    assert!(ok(d, &["inspect", "--index", "db"]).contains("projection_version\t2"));
    for pair in [["-b", "b.sam"], ["--index", "db"]] {
        let args = ["intersect", "-a", "a.sam", pair[0], pair[1], "-c"];
        fs::write(d.join("a.sam"), sam(&"A".repeat(32), "linear")).unwrap();
        assert_eq!(ok(d, &args), format!("{row}\t1\n"));
        fs::write(d.join("a.sam"), sam(&"b".repeat(32), "linear")).unwrap();
        rejects(d, &args, "M5");
        fs::write(d.join("a.sam"), sam(&"a".repeat(32), "circular")).unwrap();
        rejects(d, &args, "topologies");
    }
}
