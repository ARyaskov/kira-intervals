use std::{fs, process::Command};
#[test]
fn pairs_keep_endpoint_identity_and_transcripts_preserve_shared_exons() {
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let run = |options: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(d)
            .args(options)
            .output()
            .unwrap()
    };
    fs::write(d.join("a"), "c\t0\t5\td\t3\t4\n").unwrap();
    fs::write(d.join("b"), "d\t3\t4\tc\t4\t5\nc\t0\t4\tc\t0\t5\n").unwrap();
    for (mode, count) in [("both", 1), ("either", 2), ("neither", 0)] {
        let r = run(&["pairtopair", "-a", "a", "-b", "b", "-type", mode, "-c"]);
        assert!(r.status.success());
        assert_eq!(r.stdout, format!("c\t0\t5\td\t3\t4\t{count}\n").as_bytes());
    }
    fs::write(d.join("x"),"c\ts\texon\t8\t10\t.\t-\t.\tParent=t1,t2\nc\ts\tmRNA\t1\t10\t.\t-\t.\tID=t1;Parent=g\nc\ts\texon\t1\t3\t.\t-\t.\tParent=t1\n").unwrap();
    let r = run(&["transcripts", "-i", "x"]);
    assert!(r.status.success());
    assert_eq!(
        r.stdout,
        b"c\t0\t10\tt1\t0\t-\t0\t0\t0\t2\t3,3,\t0,7,\nc\t7\t10\tt2\t0\t-\t7\t7\t0\t1\t3,\t0,\n"
    );
    assert!(
        !run(&["fetch", "-i", "a", "--region", "c:0-1"])
            .status
            .success()
    );
    assert!(
        !run(&[
            "fetch",
            "-i",
            "a",
            "--region",
            "c:0-1",
            "--coordinates",
            "hts"
        ])
        .status
        .success()
    );
}

#[cfg(feature = "compression")]
#[test]
fn bgzf_has_valid_member_sizes_and_eof() {
    use std::io::Read;
    let t = tempfile::tempdir().unwrap();
    let d = t.path();
    let rows = "c\t0\t10\n".repeat(20000);
    fs::write(d.join("x.bed"), &rows).unwrap();
    let r = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(d)
        .args(["convert", "-i", "x.bed", "--bgzf"])
        .output()
        .unwrap();
    assert!(r.status.success());
    let mut bytes = &r.stdout[..];
    let mut blocks = 0;
    while !bytes.is_empty() {
        assert_eq!(&bytes[12..16], b"BC\x02\x00");
        let n = u16::from_le_bytes([bytes[16], bytes[17]]) as usize + 1;
        if n == 28 {
            assert_eq!(bytes.len(), 28);
        }
        bytes = &bytes[n..];
        blocks += 1;
    }
    assert_eq!(blocks, 4);
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(&r.stdout[..])
        .read_to_string(&mut text)
        .unwrap();
    assert_eq!(text, rows);
}
