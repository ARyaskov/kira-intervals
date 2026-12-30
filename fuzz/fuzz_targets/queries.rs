#![no_main]

use kira_intervals::{
    Interval, Record, Strand,
    algorithms::{EndpointIndex, IntervalIndex},
};
use libfuzzer_sys::fuzz_target;

fn interval(bytes: &[u8]) -> Interval {
    let a = u64::from_le_bytes(bytes[..8].try_into().unwrap());
    let b = u64::from_le_bytes(bytes[8..16].try_into().unwrap());
    Interval::new(a.min(b), a.max(b)).unwrap()
}

fuzz_target!(|input: &[u8]| {
    if input.len() < 16 {
        return;
    }
    let query = interval(input);
    let rows: Vec<_> = input[16..]
        .as_chunks::<16>()
        .0
        .iter()
        .take(256)
        .map(|chunk| Record {
            contig: "chr1".into(),
            interval: interval(chunk),
            strand: Strand::Unknown,
            payload: String::new(),
        })
        .collect();
    let index = IntervalIndex::new(&rows);
    let endpoint = EndpointIndex::from_records(rows.iter().cloned().map(Ok)).unwrap();
    let count = rows
        .iter()
        .filter(|record| {
            !query.is_empty()
                && !record.interval.is_empty()
                && query.start().max(record.interval.start())
                    < query.end().min(record.interval.end())
        })
        .count();
    let mut emitted = 0;
    index.visit("chr1", query, |_, _| emitted += 1);
    assert_eq!(count, emitted);
    assert_eq!(count, endpoint.count("chr1", query));
});
