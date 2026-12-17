use std::{fs, process::Command};
#[test]
fn faidx_supports_crlf_crossings_reverse_order_and_invalid_offsets() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    fs::write(d.join("a.fa"), ">c header\r\nACGT\r\nTTGG\r\nCA\r\n").unwrap();
    fs::write(d.join("a.bed"), "c\t6\t10\tb\t0\t-\nc\t2\t9\ta\t0\t+\n").unwrap();
    let run = |cmd: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d)
            .args([cmd, "-fi", "a.fa", "-bed", "a.bed", "-s"])
            .output()
            .unwrap()
    };
    let a = run("getfasta");
    let b = run("nuc");
    assert_eq!(a.stdout, b">c:6-10(-)\nTGCC\n>c:2-9(+)\nGTTTGGC\n");
    fs::write(d.join("a.fa.fai"), "c\t10\t11\t4\t6\n").unwrap();
    for (cmd, expected) in [("getfasta", a), ("nuc", b)] {
        let r = run(cmd);
        assert!(r.status.success());
        assert_eq!(r.stdout, expected.stdout);
    }
    for bad in [
        "c\t10\t11\t0\t6\n",
        "c\t10\t18446744073709551615\t4\t6\n",
        "c\t10\t11\t4\t5\n",
    ] {
        fs::write(d.join("a.fa.fai"), bad).unwrap();
        assert!(!run("getfasta").status.success());
    }
}
