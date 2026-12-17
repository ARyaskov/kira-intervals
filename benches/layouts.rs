//! Experimental layout comparison. Keep candidate code out of production builds.
#[path = "support/layout.rs"]
mod layout;

use kira_intervals::{Interval, Record, Strand, algorithms::IntervalIndex};
use layout::*;
use std::{hint::black_box, time::Instant};

fn timed<T>(run: impl FnOnce() -> T) -> (T, f64) {
    let start = Instant::now();
    let output = black_box(run());
    (output, start.elapsed().as_secs_f64() * 1000.)
}

type Digest = (usize, usize);
fn digest(
    queries: &[Interval],
    mut visit: impl FnMut(Interval, &mut dyn FnMut(usize)),
) -> Vec<Digest> {
    queries
        .iter()
        .map(|&q| {
            let mut summary = (0usize, 0usize);
            visit(q, &mut |id| {
                summary.0 += 1;
                summary.1 = summary.1.wrapping_add(id.wrapping_mul(0x9e3779b9));
            });
            summary
        })
        .collect()
}

fn compare<L: Layout>(
    case: &str,
    label: &str,
    input: &[Interval],
    queries: &[Interval],
    expected: &[Digest],
) {
    let (index, build) = timed(|| L::build(input));
    let (actual, query) = timed(|| digest(queries, |q, emit| index.visit(q, emit)));
    assert_eq!(actual, expected);
    println!("{case}\t{label}\t{build:.3}\t{query:.3}");
}

fn interval_cases() {
    let n = 131072;
    for case in ["sparse", "nested", "skew"] {
        let input: Vec<_> = (0..n)
            .map(|i| {
                let k = (i * 65537) % n;
                let base = k * 8;
                let offset = k % 128;
                let (start, end) = match case {
                    "nested" => (base - offset * 8 + offset, base - offset * 8 + 512 - offset),
                    "skew" if k % 256 == 0 => (base, base + 16384),
                    _ => (base, base + 5),
                };
                Interval::new(start, end).unwrap()
            })
            .collect();
        let queries: Vec<_> = (0..32768)
            .map(|i| {
                let start = (i * 32771) % (n * 8);
                Interval::new(start, start + 17).unwrap()
            })
            .collect();
        let records: Vec<_> = input
            .iter()
            .map(|&interval| Record {
                contig: "c".to_string(),
                payload: String::new(),
                interval,
                strand: Strand::Unknown,
            })
            .collect();
        let (tree, build) = timed(|| IntervalIndex::new(&records));
        let (expected, query) =
            timed(|| digest(&queries, |q, emit| tree.visit("c", q, |id, _| emit(id))));
        println!("{case}\tinterval-index\t{build:.3}\t{query:.3}");
        compare::<AugmentedLists>(case, "augmented-lists", &input, &queries, &expected);
        compare::<NestedLists>(case, "nested-lists", &input, &queries, &expected);
        compare::<VebTree>(case, "veb-tree", &input, &queries, &expected);
    }
}

fn main() {
    println!("case\tlayout\tbuild_ms\tquery_ms");
    interval_cases();
    let mut state = 7u64;
    let mut generate = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        state
    };
    let mut sorted: Vec<_> = (0..524288).map(|_| generate()).collect();
    let queries: Vec<_> = (0..131073).map(|_| generate()).collect();
    let input = sorted.clone();
    let (_, sort) = timed(|| sorted.sort_unstable());
    let (expected, query) = timed(|| {
        queries
            .iter()
            .map(|q| sorted.partition_point(|k| k < q))
            .collect::<Vec<_>>()
    });
    println!("keys\tbinary\t{sort:.3}\t{query:.3}");
    let (actual, build) = timed(|| radix(input));
    assert_eq!(actual, sorted);
    println!("keys\tradix\t{build:.3}\t-");
    let (index, build) = timed(|| Eytzinger::new(&sorted));
    let (actual, query) = timed(|| queries.iter().map(|&q| index.rank(q)).collect::<Vec<_>>());
    assert_eq!(actual, expected);
    println!("keys\teytzinger-extra\t{build:.3}\t{query:.3}");
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    {
        let (actual, query) = timed(|| ranks(&sorted, &queries));
        assert_eq!(actual, expected);
        println!("keys\tneon-pairs\t-\t{query:.3}");
    }
}
