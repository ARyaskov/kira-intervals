#[path = "../benches/support/layout.rs"]
mod layout;
use kira_intervals::Interval;
use layout::*;

#[test]
fn layouts_return_the_same_multiset_as_a_scan() {
    let span = |s, e| Interval::new(s, e).unwrap();
    let mut rows = vec![
        span(0, u64::MAX),
        span(0, 2),
        span(0, 2),
        span(2, 2),
        span(1, 4),
    ];
    for i in 0..101 {
        rows.push(span(i, 202 - i));
        rows.push(span(i, i + 7));
    }
    fn check<L: Layout>(rows: &[Interval], q: Interval, expected: &[usize]) {
        let index = L::build(rows);
        let mut actual = Vec::new();
        index.visit(q, |id| actual.push(id));
        actual.sort_unstable();
        assert_eq!(actual, expected);
    }
    for n in [0, 1, 2, 5, 31, 128, rows.len()] {
        let input = &rows[..n];
        for i in 0..220 {
            let q = span(i, i + i % 11);
            let expected: Vec<_> = input
                .iter()
                .enumerate()
                .filter_map(|(id, r)| {
                    (r.start() < r.end()
                        && q.start() < q.end()
                        && r.start() < q.end()
                        && r.end() > q.start())
                    .then_some(id)
                })
                .collect();
            check::<AugmentedLists>(input, q, &expected);
            check::<NestedLists>(input, q, &expected);
            check::<VebTree>(input, q, &expected);
        }
    }
}

#[test]
fn coordinate_search_handles_duplicates_tails_and_unsigned_extremes() {
    let mut keys = vec![u64::MAX, 0, 1, 1, 1, 0, 1 << 63, 1 << 60, 32, 2, 3];
    let queries = [0, 1, 2, 3, 32, 33, 1 << 63, u64::MAX - 1, u64::MAX];
    for n in (0..=keys.len()).rev() {
        keys.truncate(n);
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        assert_eq!(radix(keys.clone()), sorted);
        let index = Eytzinger::new(&sorted);
        let expected: Vec<_> = queries
            .iter()
            .map(|q| keys.iter().filter(|&k| k < q).count())
            .collect();
        assert_eq!(queries.map(|q| index.rank(q)).as_slice(), expected);
        #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
        assert_eq!(ranks(&sorted, &queries), expected);
    }
}
