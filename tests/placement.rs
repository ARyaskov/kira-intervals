use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(dir: &Path, command: &str, args: &[&str]) -> Output {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
        .current_dir(dir)
        .arg(command)
        .args(args)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

#[test]
fn randomized_commands_report_replayable_seeds() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    fs::write(dir.join("g"), "a\t100\nb\t100\n").unwrap();
    fs::write(
        dir.join("a.bed"),
        "a\t0\t8\na\t0\t4\na\t0\t3\na\t0\t2\na\t0\t1\n",
    )
    .unwrap();
    for (command, args) in [
        ("shuffle", &["-g", "g", "-i", "a.bed"][..]),
        ("random", &["-g", "g", "-l", "5", "-n", "5"][..]),
        ("sample", &["-i", "a.bed", "-n", "3"][..]),
    ] {
        assert_eq!(
            run(dir, command, args).stdout,
            run(dir, command, &[args, &["--seed", "0"]].concat()).stdout
        );
        let auto = run(dir, command, &[args, &["--seed", "auto"]].concat());
        let replica = &[args, &["--seed", "9", "--replicate", "0"]].concat();
        let first = run(dir, command, replica);
        let repeat = run(dir, command, replica);
        let second = run(
            dir,
            command,
            &[args, &["--seed", "9", "--replicate", "1"]].concat(),
        );
        assert_eq!(first.stdout, repeat.stdout);
        assert_eq!(first.stderr, repeat.stderr);
        assert_ne!(first.stderr, second.stderr);
        for draw in [auto, first, second] {
            let report = std::str::from_utf8(&draw.stderr).unwrap();
            let seed = report.strip_prefix("seed\t").unwrap().trim();
            assert_eq!(
                draw.stdout,
                run(dir, command, &[args, &["--seed", seed]].concat()).stdout
            );
        }
    }
}

#[test]
fn shuffle_respects_coordinate_and_chromosome_uniformity() {
    let dir = tempfile::tempdir().unwrap();
    let dir = dir.path();
    fs::write(dir.join("g"), "a\t10\nb\t4\nc\t3\n").unwrap();
    fs::write(dir.join("a.bed"), "a\t0\t2\n".repeat(11000)).unwrap();
    fs::write(dir.join("exclude.bed"), "b\t0\t1\nc\t0\t3\n").unwrap();
    let args = &[
        "-i",
        "a.bed",
        "-g",
        "g",
        "-excl",
        "exclude.bed",
        "--seed",
        "73",
    ];
    for (flags, expected) in [
        (&[][..], 2000),
        (&["-chromFirst"][..], 5500),
        (&["-chrom"][..], 0),
    ] {
        let options = &[args.as_slice(), flags].concat();
        let output = run(dir, "shuffle", options);
        let bounded = run(
            dir,
            "shuffle",
            &[options.as_slice(), &["--memory-limit", "1024"]].concat(),
        );
        assert_eq!(output.stdout, bounded.stdout);
        let mut locations = [[0_i32; 10]; 2];
        for row in std::str::from_utf8(&output.stdout).unwrap().lines() {
            let fields: Vec<_> = row.split('\t').collect();
            let start = fields[1].parse::<usize>().unwrap();
            let end = fields[2].parse::<usize>().unwrap();
            assert_eq!(end - start, 2);
            let chrom = match fields[0] {
                "a" if end <= 10 => 0,
                "b" if start >= 1 && end <= 4 => 1,
                _ => panic!("invalid placement {row}"),
            };
            locations[chrom][start] += 1;
        }
        let b = locations[1].iter().sum::<i32>();
        assert_eq!(locations.iter().flatten().sum::<i32>(), 11000);
        if expected == 0 {
            assert_eq!(b, 0);
        } else {
            assert!(
                (b - expected).abs() < 160,
                "observed {b}, expected {expected}"
            );
            for &count in &locations[1][1..3] {
                assert!((count - expected / 2).abs() < 160);
            }
        }
        for &count in &locations[0][..9] {
            assert!((count - (11000 - expected) / 9).abs() < 160);
        }
    }
}
