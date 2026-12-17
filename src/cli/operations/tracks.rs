//! A single pending boundary per input track, plus a genome sentinel.
use super::*;
use std::{cmp::Reverse, collections::BinaryHeap};

struct Span {
    rank: usize,
    contig: String,
    start: u64,
    end: u64,
    value: String,
}

fn coalesced(
    rows: impl Iterator<Item = Result<Span, Error>>,
    union: bool,
) -> impl Iterator<Item = Result<Span, Error>> {
    let mut rows = rows.peekable();
    std::iter::from_fn(move || {
        let mut first = match rows.next()? {
            Ok(row) => row,
            Err(e) => return Some(Err(e)),
        };
        if !union {
            while let Some(Ok(other)) = rows.peek() {
                if other.contig != first.contig || other.start > first.end {
                    break;
                }
                first.end = first.end.max(other.end);
                rows.next();
            }
        }
        Some(Ok(first))
    })
}

pub(super) fn combine(
    args: &Args,
    union: bool,
    genome: Vec<(String, u64)>,
    labels: &[String],
    out: Output<'_>,
) -> Result<(), Error> {
    let indices: HashMap<_, _> = genome
        .iter()
        .enumerate()
        .map(|(i, (c, len))| (c.as_str(), (i, *len)))
        .collect();
    let mut sources = Vec::new();
    let mut queue = BinaryHeap::new();
    let paths = args.list("-i");
    let empty = args.has("-empty");
    let mut pending = Vec::new();
    let mut mask = vec![0u64; paths.len().div_ceil(64)];
    let mut values = vec![None; paths.len()];
    let mut count = 0usize;
    let budget = args.budget.after_genome(&genome)?.remaining / paths.len();
    for (id, path) in paths.iter().enumerate() {
        let mut previous = None;
        let indices = &indices;
        let rows = records(args.reader(path, "--format")?.0).filter_map(move |result| {
            let row = match result {
                Ok(row) => row,
                Err(e) => return Some(Err(e)),
            };
            if row.interval.is_empty() {
                return None;
            }
            Some((|| {
                let contig = row.contig;
                let start = row.interval.start();
                let end = row.interval.end();
                let rank = if empty {
                    let &(rank, len) = indices
                        .get(contig.as_str())
                        .ok_or_else(|| invalid("unknown track contig"))?;
                    if end > len {
                        return Err(invalid("track exceeds contig length"));
                    }
                    rank
                } else {
                    0
                };
                if let Some((prev, name, bound)) = &previous
                    && (*prev, name, *bound) > (rank, &contig, start)
                {
                    return Err(invalid(
                        "track is out of order or has overlapping signal intervals",
                    ));
                }
                previous = Some((rank, contig.clone(), if union { end } else { start }));
                let value = if union {
                    let value = row
                        .payload
                        .split('\t')
                        .nth(3)
                        .ok_or_else(|| invalid("missing bedGraph value"))?;
                    if !value.parse::<f64>().is_ok_and(f64::is_finite) {
                        return Err(invalid("invalid bedGraph value"));
                    }
                    value.to_owned()
                } else {
                    String::new()
                };
                if 256 + 2 * (value.len() + contig.len()) > budget {
                    return Err(invalid("track state exceeds --memory-limit"));
                }
                Ok(Span {
                    rank,
                    contig,
                    start,
                    end,
                    value,
                })
            })())
        });
        let mut source = coalesced(rows, union);
        let next = source.next().transpose()?;
        if let Some(r) = &next {
            queue.push(Reverse((r.rank, r.contig.clone(), r.start, id)));
        }
        pending.push(next);
        sources.push(source);
    }
    let sentinel = paths.len();
    if let Some((c, len)) = genome.first() {
        queue.push(Reverse((0, c.clone(), *len, sentinel)));
    }
    let mut current = String::new();
    let mut start = 0;
    while let Some(Reverse((rank, contig, at, id))) = queue.pop() {
        if current != contig {
            current.clone_from(&contig);
            start = 0;
        }
        // All events at one coordinate are applied before the next segment.
        if start < at && (count != 0 || empty) {
            write!(out, "{contig}\t{start}\t{at}")?;
            if !union {
                write!(out, "\t{count}\t")?;
                if count == 0 {
                    write!(out, "none")?;
                }
                let mut sep = "";
                for (i, label) in labels.iter().enumerate() {
                    if mask[i / 64] & (1 << (i % 64)) != 0 {
                        write!(out, "{sep}{label}")?;
                        sep = ",";
                    }
                }
            }
            for value in &values {
                let field = if union {
                    value
                        .as_deref()
                        .unwrap_or(args.get("-filler").unwrap_or("0"))
                } else if value.is_some() {
                    "1"
                } else {
                    "0"
                };
                write!(out, "\t{field}")?;
            }
            writeln!(out)?;
        }
        start = at;
        if id == sentinel {
            if let Some((c, len)) = genome.get(rank + 1) {
                queue.push(Reverse((rank + 1, c.clone(), *len, id)));
            }
        } else if let Some(row) = pending[id].take() {
            mask[id / 64] |= 1 << (id % 64);
            count += 1;
            values[id] = Some(row.value);
            queue.push(Reverse((rank, contig, row.end, id)));
        } else {
            mask[id / 64] &= !(1 << (id % 64));
            count -= 1;
            values[id] = None;
            pending[id] = sources[id].next().transpose()?;
            if let Some(r) = &pending[id] {
                queue.push(Reverse((r.rank, r.contig.clone(), r.start, id)));
            }
        }
    }
    Ok(())
}
