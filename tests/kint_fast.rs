use kira_intervals::{Interval, persistent::PersistentIndex};
use std::{fs, ops::ControlFlow, process::Command};

#[test]
fn endpoints_match_scan_and_filtered_cli_joins() {
    let t = tempfile::tempdir().unwrap();
    let run = |args: &[&str]| {
        let r = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
            .current_dir(t.path())
            .args(args)
            .output()
            .unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
        r.stdout
    };
    fs::write(
        t.path().join("a.bed"),
        "c\t1\t4\ta\t0\t+\nc\t9\t10\tz\t0\t-\n",
    )
    .unwrap();
    fs::write(t.path().join("b.bed"),"c\t1\t1\ta\t0\t+\nc\t1\t2\tb\t0\t-\nc\t1\t2\tc\t0\t+\nc\t3\t8\td\t0\t+\nd\t0\t18446744073709551615\te\t0\t+\n").unwrap();
    fs::write(
        t.path().join("manifest"),
        "kira-intervals-batch\t1\nx\tcount\tc:1-4\ny\texists\tc:7-8\nz\texists\tc:8-9\n",
    )
    .unwrap();
    for compact in [true, false] {
        let mut args = vec!["index", "-i", "b.bed", "--output", "db"];
        if compact {
            args.push("--compact");
        }
        run(&args);
        let path = t.path().join("db");
        let db = PersistentIndex::open(&path).unwrap();
        for name in ["c", "d", "e"] {
            for start in 0..10 {
                for end in start..=11 {
                    let span = Interval::new(start, end).unwrap();
                    let expected = db.query(name, span).count();
                    assert_eq!(db.count(name, span), expected);
                    assert_eq!(db.exists(name, span), expected > 0);
                }
            }
        }
        assert_eq!(
            db.visit("c", Interval::new(1, 4).unwrap(), |hit| ControlFlow::Break(
                hit.payload().to_owned()
            )),
            ControlFlow::Break("c\t1\t2\tb\t0\t-".to_owned())
        );
        assert_eq!(
            run(&["batch", "--index", "db", "--manifest", "manifest"]),
            b"x\t3\ny\t1\nz\t0\n"
        );
        for flags in [
            &["-c"][..],
            &["-u"],
            &["-v"],
            &["-S", "-c"],
            &["-s", "-u", "-f", "0.5"],
            &["-wo"],
            &["-wao"],
        ] {
            let left = ["intersect", "-a", "a.bed"];
            assert_eq!(
                run(&[&left[..], &["--index", "db"], flags].concat()),
                run(&[&left[..], &["-b", "b.bed"], flags].concat())
            );
        }
        let mut bytes = fs::read(&path).unwrap();
        assert_eq!(bytes[8], if compact { 2 } else { 4 });
        if !compact {
            let offset = u64::from_le_bytes(bytes[48..56].try_into().unwrap()) as usize;
            bytes[offset - 8] ^= 1;
            let mut hash = crc32fast::Hasher::new();
            hash.update(&bytes[..92]);
            hash.update(&bytes[96..]);
            bytes[92..96].copy_from_slice(&hash.finalize().to_le_bytes());
            fs::write(&path, bytes).unwrap();
            assert!(PersistentIndex::open(path).is_err());
        }
    }
}
