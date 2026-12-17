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

use kira_intervals::{Interval, algorithms::subtract_blocks};
#[test]
fn cursor_retains_mask_across_gaps_and_ignores_empty_masks() {
    let span = |a, b| Interval::new(a, b).unwrap();
    let blocks = [span(0, 4), span(8, 12), span(14, 18), span(18, 24)];
    let masks = [
        span(20, 22),
        span(3, 16),
        span(2, 6),
        span(1, 1),
        span(20, 22),
    ];
    let mut out = vec![];
    subtract_blocks(&blocks, masks, |part| {
        out.push(part);
        Ok(())
    })
    .unwrap();
    assert_eq!(out, [span(0, 2), span(16, 18), span(18, 20), span(22, 24)]);
    assert!(subtract_blocks(&[blocks[1], blocks[0]], masks, |_| Ok(())).is_err());
}
#[test]
fn split_subtraction_preserves_sorted_fragments() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(
        d.join("a"),
        "c\t0\t24\tx\t0\t+\t0\t24\t0\t3\t4,4,10\t0,8,14\n",
    )
    .unwrap();
    fs::write(d.join("b"), "c\t20\t22\nc\t3\t16\nc\t2\t6\nc\t20\t22\n").unwrap();
    let text = run(d, &["subtract", "-a", "a", "-b", "b", "-split"]);
    assert_eq!(
        text.lines()
            .map(|s| s.split('\t').take(3).collect::<Vec<_>>().join(":"))
            .collect::<Vec<_>>(),
        ["c:0:2", "c:16:20", "c:22:24"]
    );
}
