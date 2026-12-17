use super::*;
use std::io::Read;

fn fields(args: &Args, key: &str, default: &str) -> Result<Vec<usize>, Error> {
    let list = args.get(key).unwrap_or(default);
    list.split(',')
        .map(|column| {
            column
                .parse::<usize>()
                .ok()
                .and_then(|n| n.checked_sub(1))
                .ok_or_else(|| invalid(format!("{key} requires positive comma-separated columns")))
        })
        .collect()
}

pub(super) fn rows(
    args: &Args,
    path: &str,
) -> Result<impl Iterator<Item = Result<String, Error>>, Error> {
    let memory = args
        .budget
        .remaining
        .min(kira_intervals::formats::DEFAULT_MAX_LINE);
    let mut reader = open_text(path, args.buffer()?)?;
    let mut finished = false;
    Ok(std::iter::from_fn(move || {
        if finished {
            return None;
        }
        let mut text = String::new();
        match (&mut reader).take(memory as u64 + 1).read_line(&mut text) {
            Ok(0) => None,
            Ok(n) if n > memory => {
                finished = true;
                Some(Err(invalid("TSV line exceeds input limit")))
            }
            Ok(_) => {
                text.truncate(text.trim_end_matches(['\r', '\n']).len());
                Some(Ok(text))
            }
            Err(error) => {
                finished = true;
                Some(Err(error.into()))
            }
        }
    }))
}

fn take_field<'a>(row: &[&'a str], column: usize) -> Result<&'a str, Error> {
    row.get(column)
        .copied()
        .ok_or_else(|| invalid(format!("TSV input lacks column {}", column + 1)))
}

fn flush_group(
    key: &[String],
    values: &mut [Aggregate],
    ops: &[&str],
    out: Output<'_>,
) -> Result<(), Error> {
    write!(out, "{}", key.join("\t"))?;
    for (values, op) in values.iter_mut().zip(ops) {
        let finished = std::mem::replace(values, Aggregate::new(op)?);
        out.write_all(b"\t")?;
        finished.write(out)?;
    }
    writeln!(out)?;
    Ok(())
}

fn groupby(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let groups = fields(args, "-g", "1,2,3")?;
    let mut columns = fields(args, "-c", "5")?;
    let mut ops: Vec<_> = args.get("-o").unwrap_or("sum").split(',').collect();
    if columns.len() == 1 {
        columns.resize(ops.len(), columns[0]);
    }
    if ops.len() == 1 {
        ops.resize(columns.len(), ops[0]);
    }
    if columns.len() != ops.len() {
        return Err(invalid(
            "list lengths for -c and -o must match, or one must contain a single entry",
        ));
    }
    let budget = args.budget.remaining;
    let mut remaining = budget;
    let mut held = args.memory().empty(Class::Active);
    let mut key: Vec<String> = Vec::new();
    let mut values = ops
        .iter()
        .map(|op| Aggregate::new(op))
        .collect::<Result<Vec<_>, _>>()?;
    for (index, line) in rows(args, args.input()?)?.enumerate() {
        let line = line?;
        let row: Vec<_> = line.split('\t').collect();
        if index == 0 && args.has("-inheader") {
            if args.has("-outheader") {
                let headings = groups
                    .iter()
                    .map(|&column| take_field(&row, column))
                    .collect::<Result<Vec<_>, _>>()?;
                write!(out, "{}", headings.join("\t"))?;
                for (&column, op) in columns.iter().zip(&ops) {
                    write!(out, "\t{op}({})", take_field(&row, column)?)?;
                }
                writeln!(out)?;
            }
            continue;
        }
        if index == 0 && args.has("-outheader") {
            for (id, group) in groups.iter().enumerate() {
                if id != 0 {
                    write!(out, "\t")?;
                }
                write!(out, "col_{}", group + 1)?;
            }
            for (&column, op) in columns.iter().zip(&ops) {
                write!(out, "\t{op}(col_{})", column + 1)?;
            }
            writeln!(out)?;
        }
        let current = groups
            .iter()
            .map(|&column| take_field(&row, column))
            .collect::<Result<Vec<_>, _>>()?;
        if key != current {
            if !key.is_empty() {
                flush_group(&key, &mut values, &ops, out)?;
            }
            key = current.into_iter().map(str::to_owned).collect();
            remaining = budget
                .checked_sub(key.iter().map(|s| s.len() + size_of::<String>()).sum())
                .ok_or_else(|| invalid("group key exceeds --memory-limit"))?;
        }
        for (&column, values) in columns.iter().zip(&mut values) {
            let field = take_field(&row, column)?;
            values.push(field, &mut remaining)?;
        }
        held.resize(budget - remaining)?;
    }
    if !key.is_empty() {
        flush_group(&key, &mut values, &ops, out)?;
    }
    Ok(())
}

fn expand(args: &Args, out: Output<'_>) -> Result<(), Error> {
    args.require("-c")?;
    let columns = fields(args, "-c", "")?;
    if columns.iter().collect::<BTreeSet<_>>().len() != columns.len() {
        return Err(invalid("duplicate expansion column"));
    }
    for row in rows(args, args.input()?)? {
        let row = row?;
        let mut fields: Vec<_> = row.split('\t').collect();
        let mut lists = columns
            .iter()
            .map(|&column| take_field(&fields, column).map(|text| text.split(',')))
            .collect::<Result<Vec<_>, _>>()?;
        let count = lists[0].clone().count();
        if lists.iter().any(|list| list.clone().count() != count) {
            return Err(invalid(
                "expanded columns must have equal numbers of values",
            ));
        }
        for _ in 0..count {
            for (&column, list) in columns.iter().zip(&mut lists) {
                fields[column] = list.next().unwrap();
            }
            writeln!(out, "{}", fields.join("\t"))?;
        }
    }
    Ok(())
}

use kira_intervals::persistent::{BatchEvent, BatchOperation, BatchRequest};

pub(super) fn batch_rows(
    args: &Args,
) -> Result<impl Iterator<Item = Result<String, Error>>, Error> {
    let mut input = rows(args, args.require("--manifest")?)?;
    if input.next().transpose()?.as_deref() != Some("kira-intervals-batch\t1") {
        return Err(invalid(
            "expected manifest header kira-intervals-batch<TAB>1",
        ));
    }
    Ok(input)
}

pub(super) fn batch_request(row: &str) -> Result<Option<BatchRequest<'_>>, Error> {
    if row.is_empty() || row.starts_with('#') {
        return Ok(None);
    }
    let mut fields = row.split('\t');
    let (Some(id), Some(operation), Some(region), None) =
        (fields.next(), fields.next(), fields.next(), fields.next())
    else {
        return Err(invalid(
            "batch rows must have three fields: ID, operation, region",
        ));
    };
    if id.is_empty() {
        return Err(invalid("batch operation ID is empty"));
    }
    let (contig, interval) = parse_region(region)?;
    let operation = match operation {
        "count" => BatchOperation::Count,
        "exists" => BatchOperation::Exists,
        "query" => BatchOperation::Query,
        _ => {
            return Err(invalid(format!(
                "unsupported batch operation {operation:?}"
            )));
        }
    };
    Ok(Some(BatchRequest {
        id,
        operation,
        contig,
        interval,
    }))
}

pub(super) fn batch_event(
    out: Output<'_>,
    id: &str,
    event: BatchEvent<'_>,
    framed: bool,
) -> Result<(), Error> {
    if framed {
        match event {
            BatchEvent::Count(n) => writeln!(out, "{id}\tcount\t{n}")?,
            BatchEvent::Exists(found) => writeln!(out, "{id}\texists\t{}", u8::from(found))?,
            BatchEvent::Hit(hit) => writeln!(out, "{id}\thit\t{}", hit.payload)?,
            BatchEvent::Complete => writeln!(out, "{id}\tcomplete")?,
        }
    } else {
        match event {
            BatchEvent::Count(n) => writeln!(out, "{id}\t{n}")?,
            BatchEvent::Exists(found) => writeln!(out, "{id}\t{}", u8::from(found))?,
            BatchEvent::Hit(hit) => writeln!(out, "{id}\t{}", hit.payload)?,
            BatchEvent::Complete => {}
        }
    }
    Ok(())
}

fn batch(args: &Args, out: Output<'_>) -> Result<(), Error> {
    if args.has("--sectioned") {
        return super::sectioned::batch(args, out);
    }
    let start = std::time::Instant::now();
    let index = PersistentIndex::open_with_limit(args.require("--index")?, args.budget.remaining)?;
    let open = start.elapsed();
    let _index = args.index_memory(&index)?;
    let mut manifest_args = args.clone();
    manifest_args.budget = args
        .budget
        .after_index(&index, args.references.has_aliases())?;
    let _aliases = args.memory().reserve(
        Class::Index,
        if args.references.has_aliases() {
            index.contig_count().saturating_mul(80)
        } else {
            0
        },
    )?;
    let keys = IndexKeys::new(args, &index)?;
    let rows = batch_rows(&manifest_args)?;
    let query = std::time::Instant::now();
    parallel::ordered(
        args,
        manifest_args.budget.remaining,
        4096,
        rows,
        |row| (row.capacity(), 0),
        |row, out, _| {
            let Some(mut request) = batch_request(&row)? else {
                return Ok(());
            };
            request.contig = keys.lookup(args.references.canonical(request.contig));
            index.batch([request], |id, event| {
                batch_event(out, id, event, args.has("--framed"))
            })
        },
        out,
    )?;
    let _ = args.batch_times.set((
        open.as_secs_f64() * 1000.,
        query.elapsed().as_secs_f64() * 1000.,
    ));
    Ok(())
}

pub(super) fn run(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    match command {
        "batch" => batch(args, out),
        "groupby" => groupby(args, out),
        "expand" => expand(args, out),
        _ => unreachable!(),
    }
}

pub(super) fn bedpe(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    if args.has("-split") || args.get("--to").is_some_and(|format| format != "bed") {
        return Err(invalid("BEDPE conversion supports only unsplit BED output"));
    }
    let ends = args.get("--ends").unwrap_or("both");
    if !matches!(ends, "first" | "second" | "both") {
        return Err(invalid("--ends must be first, second, or both"));
    }
    let mut count = 0u128;
    let mut bases = 0u128;
    for row in rows(args, args.input()?)? {
        let row = row?;
        if row.is_empty()
            || row.starts_with('#')
            || row.starts_with("track ")
            || row.starts_with("browser ")
        {
            continue;
        }
        let pair = kira_intervals::formats::parse_bedpe(&row)?;
        count += 1;
        for (orientation, data) in [("first", pair.first), ("second", pair.second)] {
            if let Some(end) = data {
                if args.has("-g") {
                    args.references
                        .check_bounds(end.contig, end.interval, true)?;
                }
                bases += u128::from(end.interval.len());
                if command == "convert" && (ends == "both" || ends == orientation) {
                    let contig = args.references.canonical(end.contig);
                    bed(out, contig, end.interval)?;
                }
            }
        }
    }
    if command == "stats" {
        writeln!(out, "records\t{count}\nspan_bases\t{bases}")?;
    }
    Ok(())
}

// Hash the original bytes before decompression, from the same open stream used
// to build the index. A separate pass could fingerprint a replacement file.
struct TrackedSource {
    input: Box<dyn Read>,
    bytes: u64,
    checksum: crc32fast::Hasher,
}

impl Read for TrackedSource {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.input.read(buf)?;
        self.bytes = self
            .bytes
            .checked_add(n as u64)
            .ok_or_else(|| std::io::Error::other("source length overflow"))?;
        self.checksum.update(&buf[..n]);
        Ok(n)
    }
}

pub(super) fn index_input(
    args: &Args,
    path: &str,
) -> Result<
    (
        Vec<Record>,
        Format,
        kira_intervals::persistent::SourceFingerprint,
    ),
    Error,
> {
    let input: Box<dyn Read> = if matches!(path, "-" | "stdin") {
        Box::new(std::io::stdin().lock())
    } else {
        Box::new(std::fs::File::open(path)?)
    };
    let mut tracked = TrackedSource {
        input,
        bytes: 0,
        checksum: crc32fast::Hasher::new(),
    };
    let format = args
        .get("--format")
        .map_or_else(|| Format::infer(path), str::parse)?;
    let mut decoded = kira_intervals::formats::decode_text(&mut tracked, args.buffer()?)?;
    let mut memory = args.budget.remaining;
    let mut rows = Vec::new();
    let mut retained = args.memory().empty(Class::Index);
    for entry in args
        .configured_reader(&mut decoded, format)?
        .with_reference_bounds(true)
    {
        if let Entry::Record(row) = entry? {
            charge(&mut memory, &row)?;
            retained.resize(args.budget.remaining - memory)?;
            rows.push(row);
        }
    }
    // GFF3 interval iteration stops at ##FASTA. Include the remaining source.
    std::io::copy(&mut decoded, &mut std::io::sink())?;
    drop(decoded);
    let fingerprint = kira_intervals::persistent::SourceFingerprint {
        bytes: tracked.bytes,
        crc32: tracked.checksum.finalize(),
    };
    Ok((rows, format, fingerprint))
}

pub(super) fn bounded_index(
    args: &Args,
    input: &str,
    output: &str,
    page_bytes: Option<usize>,
    numeric: Option<usize>,
) -> Result<(), Error> {
    use kira_intervals::persistent::StagedIndex;
    use std::io::{self, BufWriter};
    let external = match args.get("--algorithm") {
        None if args.has("-sorted") => false,
        Some("external") if !args.has("-sorted") => true,
        _ => return Err(invalid("use either -sorted or --algorithm external")),
    };
    let input_stream = || -> Result<Box<dyn Read>, Error> {
        if matches!(input, "-" | "stdin") {
            Ok(Box::new(std::io::stdin().lock()))
        } else {
            Ok(Box::new(std::fs::File::open(input)?))
        }
    };
    let dir = args.get("--tmp-dir").map(Path::new);
    let temporary = || match dir {
        Some(path) => tempfile::NamedTempFile::new_in(path),
        None => tempfile::NamedTempFile::new(),
    };
    let format = args
        .get("--format")
        .map_or_else(|| Format::infer(input), str::parse)?;
    let budget = args.memory().available();
    let split = args.has("-split");
    let projection_scratch = if split || numeric.is_some() {
        8 * 1024
    } else {
        0
    };
    let minimum = 64 * 1024 + projection_scratch;
    if budget < minimum {
        return Err(invalid(format!(
            "bounded index construction requires at least {} KiB of managed memory",
            minimum / 1024
        )));
    }
    let _staging = args
        .memory()
        .reserve(Class::Scratch, budget / 8 + 48 * 1024 + projection_scratch)?;
    let mut stages = StagedIndex::new(
        dir,
        format,
        args.has("--sectioned"),
        !args.has("--compact"),
        budget / 8,
    )?
    .with_geometry(split, numeric)?;
    if let Some(page_bytes) = page_bytes {
        stages = stages.with_page_bytes(page_bytes)?;
    }
    let mut ingest = args.clone();
    ingest.budget.remaining = budget / 4;
    let mut read = |source: &mut dyn Read| -> Result<(), Error> {
        let mut decoded = kira_intervals::formats::decode_text(source, ingest.buffer()?.min(4096))?;
        for entry in ingest
            .configured_reader(&mut decoded, format)?
            .with_reference_bounds(true)
        {
            if let Entry::Record(row) = entry? {
                stages.push(&row)?;
            }
        }
        // Provenance covers original input bytes beyond the annotation's EOF.
        io::copy(&mut decoded, &mut io::sink())?;
        Ok(())
    };

    let fingerprint = if external {
        // Snapshot and hash the same stream before sorting, including stdin.
        let mut raw = temporary()?;
        let mut tracked = TrackedSource {
            input: input_stream()?,
            bytes: 0,
            checksum: crc32fast::Hasher::new(),
        };
        io::copy(&mut tracked, raw.as_file_mut())?;
        let fingerprint = kira_intervals::persistent::SourceFingerprint {
            bytes: tracked.bytes,
            crc32: tracked.checksum.finalize(),
        };
        let mut sort = args.clone();
        sort.budget.remaining = args.memory().available();
        sort.switches.insert("-header".into());
        sort.values.remove("--input");
        sort.values.insert(
            "-i".into(),
            vec![
                raw.path()
                    .to_str()
                    .ok_or_else(|| invalid("temporary path is not UTF-8"))?
                    .to_owned(),
            ],
        );
        // The temporary snapshot has no filename extension.
        let kind = match format {
            Format::Bed => "bed",
            Format::BedGraph => "bedgraph",
            Format::Gff => "gff",
            Format::Gtf => "gtf",
            Format::Vcf => "vcf",
            Format::Sam => "sam",
            Format::Tsv => "tsv",
        };
        sort.values.insert("--format".into(), vec![kind.into()]);
        // Feed the final merge directly to the staged writer through a
        // kernel-buffered pipe. Earlier run files and provenance are unchanged.
        let (mut pipe_in, pipe_out) = io::pipe()?;
        std::thread::scope(|scope| {
            let sorting = scope.spawn(move || {
                let mut output = BufWriter::with_capacity(4096, pipe_out);
                super::sort::run(&sort, &mut output)?;
                output.flush()?;
                Ok(())
            });
            let writing = read(&mut pipe_in);
            drop(pipe_in);
            let sorted = sorting
                .join()
                .map_err(|_| invalid("index sort worker panicked"))?;
            if matches!(&sorted, Err(Error::Io(e)) if e.kind() == io::ErrorKind::BrokenPipe) {
                writing?;
                sorted
            } else {
                sorted?;
                writing
            }
        })?;
        fingerprint
    } else {
        let mut tracked = TrackedSource {
            input: input_stream()?,
            bytes: 0,
            checksum: crc32fast::Hasher::new(),
        };
        read(&mut tracked)?;
        kira_intervals::persistent::SourceFingerprint {
            bytes: tracked.bytes,
            crc32: tracked.checksum.finalize(),
        }
    };

    let mut builder = IndexBuilder::new()
        .with_source(input)
        .with_geometry(split, numeric)
        .with_format(format)
        .with_fingerprint(fingerprint);
    if !args.has("--compact") {
        builder = builder.with_projection(
            args.get("--variant-overlap").unwrap_or("record").parse()?,
            args.tsv_columns,
            &args.references,
        );
    }
    let assembly = args.references.assembly()?;
    if let Some(assembly) = &assembly {
        builder = builder.with_assembly(assembly);
    }
    stages.finish(&builder, Path::new(output))
}
