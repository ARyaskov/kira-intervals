use super::*;
use kira_intervals::{
    Strand,
    algorithms::{IntervalIndex, merge},
    formats::parse_bedpe,
};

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
    let index = IntervalIndex::with_threads(&endpoints, args.threads, |_| true);
    for row in pair_rows(args, a)? {
        let row = row?;
        let pair = parse_bedpe(&row)?;
        // Four possible endpoint matches, grouped by the original B pair.
        let mut hits = BTreeMap::new();
        for (i, end) in [pair.first, pair.second].into_iter().enumerate() {
            if let Some(e) = end {
                index.visit(
                    args.references.canonical(e.contig),
                    e.interval,
                    |id, other| {
                        let n = e.interval.intersection(other.interval).unwrap().len();
                        if filter.strand_matches(e.strand, other.strand)
                            && filter.fractions(n, e.interval.len(), other.interval.len())
                        {
                            let (record, j) = keys[id];
                            *hits.entry(record).or_insert(0u8) |= 1 << (2 * i + j);
                        }
                    },
                );
            }
        }
        let mut n = 0;
        let predicates = args.has("-c") || args.has("-u") || args.has("-v");
        if mode == "neither" {
            n = usize::from(hits.is_empty());
            if n == 1 && !predicates {
                writeln!(out, "{row}")?;
            }
        } else {
            for (id, bits) in hits {
                if mode == "either" || bits & 9 == 9 || bits & 6 == 6 {
                    n += 1;
                    if !predicates {
                        writeln!(out, "{row}\t{}", rows[id])?;
                    }
                }
            }
        }
        if args.has("-c") {
            writeln!(out, "{row}\t{n}")?;
        }
        if (args.has("-u") && n != 0) || (args.has("-v") && n == 0) {
            writeln!(out, "{row}")?;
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
