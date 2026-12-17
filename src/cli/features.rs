use super::*;
use kira_intervals::{
    Strand,
    algorithms::{IntervalIndex, merge},
    formats::parse_bedpe,
};

mod hierarchy;
pub(super) use hierarchy::transform_keys;

fn pair_rows<'a>(
    args: &'a Args,
    path: &'a str,
) -> Result<impl Iterator<Item = Result<String, Error>> + 'a, Error> {
    Ok(native::rows(args, path)?.filter(|r| {
        r.is_err()
            || r.as_ref().is_ok_and(|s| {
                !s.is_empty()
                    && !s.starts_with(['#'])
                    && !s.starts_with("track ")
                    && !s.starts_with("browser ")
            })
    }))
}

pub(super) fn pairs(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let a = args.require("-a")?;
    let b = args.require("-b")?;
    check_stdin([a, b])?;
    args.one_of(&["-c", "-u", "-v"])?;
    let mode = args.get("-type").unwrap_or("both");
    if !matches!(mode, "both" | "either" | "neither") {
        return Err(invalid("-type must be both, either or neither"));
    }
    let filter = intersect::Filter::new(args)?;
    let mut rows = Vec::new();
    let mut endpoints = Vec::new();
    let mut keys = Vec::new();
    let mut memory = args.budget.remaining;
    for row in pair_rows(args, b)? {
        let row = row?;
        memory = memory
            .checked_sub(row.len() + 32)
            .ok_or_else(|| invalid("pairs exceed --memory-limit"))?;
        let pair = parse_bedpe(&row)?;
        for (side, end) in [pair.first, pair.second].into_iter().enumerate() {
            if let Some(e) = end {
                let feature = Record {
                    contig: args.references.canonical(e.contig).to_owned(),
                    interval: e.interval,
                    strand: e.strand,
                    payload: String::new(),
                };
                charge(&mut memory, &feature)?;
                endpoints.push(feature);
                keys.push((rows.len(), side));
            }
        }
        rows.push(row);
    }
    let _index = args.retained(memory)?;
    let index = IntervalIndex::with_threads(&endpoints, args.threads, |_| true);
    for row in pair_rows(args, a)? {
        let row = row?;
        let pair = parse_bedpe(&row)?;
        if args.has("-u") || args.has("-v") || mode == "neither" {
            let matches = |e: &kira_intervals::formats::PairedEnd<'_>, other: &Record| {
                args.references.canonical(e.contig) == other.contig
                    && filter.strand_matches(e.strand, other.strand)
                    && e.interval.intersection(other.interval).is_some_and(|x| {
                        filter.fractions(x.len(), e.interval.len(), other.interval.len())
                    })
            };
            let found = [(pair.first, pair.second), (pair.second, pair.first)]
                .into_iter()
                .any(|(end, opposite)| {
                    let Some(e) = end else {
                        return false;
                    };
                    index.any(
                        args.references.canonical(e.contig),
                        e.interval,
                        |id, other| {
                            if !matches(&e, other) {
                                return false;
                            }
                            if mode != "both" {
                                return true;
                            }
                            // Both mapped endpoints of one B row are adjacent in source order.
                            let (record, side) = keys[id];
                            let mate = if side == 0 {
                                Some(id + 1)
                            } else {
                                id.checked_sub(1)
                            };

                            mate.is_some_and(|m| {
                                keys.get(m) == Some(&(record, 1 - side))
                                    && opposite.is_some_and(|a| matches(&a, &endpoints[m]))
                            })
                        },
                    )
                });
            let selected = found != (mode == "neither");
            if args.has("-c") {
                writeln!(out, "{row}\t{}", usize::from(selected))?;
            } else if selected != args.has("-v") {
                writeln!(out, "{row}")?;
            }
            continue;
        }
        // Four possible endpoint matches, grouped by the original B pair.
        let mut hits = BTreeMap::new();
        let mut hit_memory = args.memory().empty(Class::Scratch);
        for (i, end) in [pair.first, pair.second].into_iter().enumerate() {
            if let Some(e) = end
                && let std::ops::ControlFlow::Break(error) = index.try_visit(
                    args.references.canonical(e.contig),
                    e.interval,
                    |id, other| {
                        let n = e.interval.intersection(other.interval).unwrap().len();
                        if filter.strand_matches(e.strand, other.strand)
                            && filter.fractions(n, e.interval.len(), other.interval.len())
                        {
                            let (record, j) = keys[id];
                            let mask = 1u8 << (2 * i + j);
                            match hits.entry(record) {
                                std::collections::btree_map::Entry::Occupied(mut entry) => {
                                    *entry.get_mut() |= mask
                                }
                                std::collections::btree_map::Entry::Vacant(entry) => {
                                    if let Err(e) = hit_memory.grow(80) {
                                        return std::ops::ControlFlow::Break(e);
                                    }
                                    entry.insert(mask);
                                }
                            }
                        }
                        std::ops::ControlFlow::Continue(())
                    },
                )
            {
                return Err(error);
            }
        }
        let mut n = 0;
        for (id, bits) in hits {
            if mode == "either" || bits & 9 == 9 || bits & 6 == 6 {
                n += 1;
                if !args.has("-c") {
                    writeln!(out, "{row}\t{}", rows[id])?;
                }
            }
        }
        if args.has("-c") {
            writeln!(out, "{row}\t{n}")?;
        }
    }
    Ok(())
}

struct Model {
    contig: String,
    strand: Strand,
    span: Option<Interval>,
    exons: Vec<Interval>,
}

pub(super) fn transcripts(args: &Args, out: Output<'_>) -> Result<(), Error> {
    if args.has("--model")
        || args.has("--annotation-profile")
        || args.has("--annotation-format")
        || args.has("--missing-parent")
        || Format::infer(args.input()?).is_ok_and(|format| format == Format::Gtf)
    {
        return hierarchy::run(args, out);
    }
    let reader = args.configured_reader(open_text(args.input()?, args.buffer()?)?, Format::Gff)?;
    let mut models = BTreeMap::<String, Model>::new();
    let mut memory = args.budget.remaining;
    for row in records(reader) {
        let row = row?;
        let mut f = row.payload.split('\t');
        let feature = f.nth(2).unwrap();
        let attrs = f.nth(5).unwrap();
        let key = match feature {
            "exon" => "Parent=",
            "mRNA" | "transcript" => "ID=",
            _ => continue,
        };
        let ids = attrs
            .split(';')
            .find_map(|a| a.strip_prefix(key))
            .ok_or_else(|| invalid(format!("missing {key} in {feature}")))?;
        for id in ids.split(',') {
            if id.is_empty() {
                return Err(invalid("empty GFF3 identifier"));
            }
            memory = memory
                .checked_sub(id.len() + row.contig.len() + 192)
                .ok_or_else(|| invalid("transcripts exceed --memory-limit"))?;
            let model = models.entry(id.to_owned()).or_insert_with(|| Model {
                contig: row.contig.clone(),
                strand: row.strand,
                span: None,
                exons: vec![],
            });
            if model.contig != row.contig
                || (row.strand != Strand::Unknown
                    && model.strand != Strand::Unknown
                    && model.strand != row.strand)
            {
                return Err(invalid(format!("inconsistent transcript {id:?}")));
            }
            if model.strand == Strand::Unknown {
                model.strand = row.strand;
            }
            if feature == "exon" {
                model.exons.push(row.interval);
            } else if model.span.replace(row.interval).is_some() {
                return Err(invalid("duplicate transcript ID"));
            }
        }
    }
    for (id, model) in models {
        let blocks = merge(model.exons, 0);
        if blocks.is_empty() {
            continue;
        }
        let start = blocks[0].start();
        let end = blocks.last().unwrap().end();
        if model
            .span
            .is_some_and(|s| s.start() > start || s.end() < end)
        {
            return Err(invalid("exon extends outside parent"));
        }
        let strand = match model.strand {
            Strand::Plus => "+",
            Strand::Minus => "-",
            Strand::Unknown => ".",
        };
        write!(
            out,
            "{}\t{start}\t{end}\t{id}\t0\t{strand}\t{start}\t{start}\t0\t{}\t",
            model.contig,
            blocks.len()
        )?;
        for block in &blocks {
            write!(out, "{},", block.len())?;
        }
        write!(out, "\t")?;
        for block in &blocks {
            write!(out, "{},", block.start() - start)?;
        }
        writeln!(out)?;
    }
    Ok(())
}
