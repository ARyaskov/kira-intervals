use std::{collections::BTreeMap, fmt::Write as _, fs, process::Command};

#[derive(Clone, Copy)]
struct Feature {
    contig: &'static str,
    start: u64,
    end: u64,
    strand: char,
    id: usize,
}

impl Feature {
    fn bed(self) -> String {
        format!(
            "{}\t{}\t{}\tf{}\t0\t{}",
            self.contig, self.start, self.end, self.id, self.strand
        )
    }
}

fn data(n: usize, seed: usize) -> Vec<Feature> {
    (0..n)
        .map(|i| {
            let start = ((i * 19 + seed) % 37) as u64;
            Feature {
                contig: ["x", "y", "x"][i % 3],
                start,
                end: start + ((i * 13 + seed) % 7) as u64,
                strand: ['+', '-', '.', '+'][((i + seed) * 3) % 4],
                id: i,
            }
        })
        .collect()
}

#[test]
fn nearest_matches_a_direct_enumeration_with_directions_and_ties() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path();
    let mut queries = data(29, 3);
    queries.push(Feature {
        contig: "z",
        start: 0,
        end: 1,
        strand: '+',
        id: 500,
    });
    let mut first = data(97, 7);
    first.push(Feature {
        id: 200,
        ..first[12]
    });
    let second = data(59, 15);
    for (name, rows) in [("a", &queries), ("b1", &first), ("b2", &second)] {
        let mut contents = String::new();
        for feature in rows {
            writeln!(&mut contents, "{}", feature.bed()).unwrap();
        }
        fs::write(path.join(format!("{name}.bed")), contents).unwrap();
    }
    let cases: &[&[&str]] = &[
        &[],
        &["-io", "-fu"],
        &["-s", "-fd"],
        &["-S", "-iu"],
        &["-s", "-id", "-fd"],
        &["-fu", "-fd", "--min-distance", "2", "--max-distance", "5"],
        &["--min-distance", "0", "--max-distance", "0"],
        &["--min-distance", "18446744073709551615"],
    ];
    for (i, flags) in cases.iter().enumerate() {
        for direction in ["ref", "a", "b"] {
            let ties = ["all", "first", "last"][(i + direction.len()) % 3];
            let mdb = if i % 2 == 0 { "all" } else { "each" };
            let limit = i % 4 + 1;
            let k = limit.to_string();
            let args = [
                "closest", "-a", "a.bed", "-b", "b1.bed", "b2.bed", "-D", direction, "-mdb", mdb,
                "-k", &k, "-t", ties, "-names", "first", "second",
            ];
            let output = Command::new(env!("CARGO_BIN_EXE_kira-intervals"))
                .current_dir(path)
                .args(args)
                .args(*flags)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let has = |flag: &str| flags.contains(&flag);
            let bound = |flag, default| {
                flags
                    .windows(2)
                    .find(|w| w[0] == flag)
                    .map_or(default, |w| w[1].parse().unwrap())
            };
            let min = bound("--min-distance", 0);
            let max = bound("--max-distance", u64::MAX);
            let mut expected = String::new();
            for a in &queries {
                let mut groups = BTreeMap::<_, Vec<_>>::new();
                for (db, rows) in [&first, &second].into_iter().enumerate() {
                    for (ordinal, b) in rows.iter().enumerate() {
                        if a.contig != b.contig || a.start == a.end || b.start == b.end {
                            continue;
                        }
                        if (has("-s") || has("-S"))
                            && (a.strand == '.'
                                || b.strand == '.'
                                || (a.strand == b.strand) != has("-s"))
                        {
                            continue;
                        }
                        let raw = if b.end <= a.start {
                            i128::from(b.end) - i128::from(a.start) - 1
                        } else if b.start >= a.end {
                            i128::from(b.start) - i128::from(a.end) + 1
                        } else {
                            0
                        };
                        let distance = if (direction == "a" && a.strand == '-')
                            || (direction == "b" && b.strand == '+')
                        {
                            -raw
                        } else {
                            raw
                        };
                        if !(u128::from(min)..=u128::from(max)).contains(&distance.unsigned_abs())
                            || (has("-io") && distance == 0)
                            || (has("-iu") && distance < 0)
                            || (has("-id") && distance > 0)
                        {
                            continue;
                        }
                        let priority = match distance {
                            d if d < 0 && has("-fu") => 0,
                            d if d > 0 && has("-fd") => 1,
                            _ => 2,
                        };
                        let group = if mdb == "all" { 0 } else { db };
                        groups
                            .entry((group, priority, distance.unsigned_abs()))
                            .or_default()
                            .push((db, ordinal, distance, b));
                    }
                }
                if groups.is_empty() {
                    writeln!(&mut expected, "{}\t.\t.\t-1\t-1\t.\t-1\t.\t-1", a.bed()).unwrap();
                    continue;
                }
                let mut ranks = [0, 0];
                for ((group, _, _), mut hits) in groups {
                    if ranks[group] >= limit {
                        continue;
                    }
                    // With all ties, k counts records through the cutoff tie.
                    ranks[group] += if ties == "all" { hits.len() } else { 1 };
                    match ties {
                        "first" => hits.truncate(1),
                        "last" => hits = vec![hits.pop().unwrap()],
                        _ => hits.sort_unstable_by_key(|&(db, ordinal, distance, _)| {
                            (distance, db, ordinal)
                        }),
                    }
                    for (db, _, distance, b) in hits {
                        writeln!(
                            &mut expected,
                            "{}\t{}\t{}\t{distance}",
                            a.bed(),
                            ["first", "second"][db],
                            b.bed()
                        )
                        .unwrap();
                    }
                }
            }
            assert_eq!(
                String::from_utf8(output.stdout).unwrap(),
                expected,
                "{args:?} {flags:?}"
            );
        }
    }
}
