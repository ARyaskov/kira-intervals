use super::{
    compact::{Feature, Names},
    schema::RecordSchema,
};
use super::{numeric::Threshold, *};
use kira_intervals::{
    Strand,
    algorithms::{EndpointBuilder, SweepJoin},
    blocks::{BlockedInterval, Blocks, Projected, block_intersections, intersect_ordered_blocks},
    formats::RecordView,
};

#[derive(Clone, Copy)]
pub(super) struct Filter {
    same: bool,
    opposite: bool,
    min_a: Threshold,
    min_b: Threshold,
    either: bool,
    pub(super) split: bool,
}

impl Filter {
    pub(super) fn new(args: &Args) -> Result<Self, Error> {
        args.one_of(&["-s", "-S"])?;
        args.one_of(&["-r", "-F"])?;
        if args.has("-e") && args.has("-r") {
            return Err(invalid("-e and -r cannot be combined"));
        }
        let fraction = |key| -> Result<Threshold, Error> {
            let Some(value) = args.get(key) else {
                return Ok(Threshold::Zero);
            };
            Threshold::parse(value, false)
                .ok_or_else(|| invalid(format!("{key} must be greater than zero and at most one")))
        };
        let min_a = fraction("-f")?;
        Ok(Self {
            same: args.has("-s"),
            opposite: args.has("-S"),
            min_a,
            min_b: if args.has("-r") {
                min_a
            } else {
                fraction("-F")?
            },
            either: args.has("-e"),
            split: args.has("-split"),
        })
    }

    pub(super) fn strand_matches(self, a: Strand, b: Strand) -> bool {
        if !self.same && !self.opposite {
            return true;
        }
        a != Strand::Unknown && b != Strand::Unknown && (a == b) == self.same
    }

    fn hit_length(
        self,
        a: (&Record, BlockedInterval<'_>),
        b: RecordView<'_>,
        blocks: Option<&Blocks>,
    ) -> Option<u64> {
        if !self.strand_matches(a.0.strand, b.strand) {
            return None;
        }
        let m = a.1.overlap(BlockedInterval::new(&b.interval, blocks));
        (m.shared_bases > 0 && self.fractions(m.shared_bases, m.left_bases, m.right_bases))
            .then_some(m.shared_bases)
    }

    pub(super) fn fractions(self, overlap: u64, a: u64, b: u64) -> bool {
        let passes_a = self.min_a.accepts(overlap, a);
        let passes_b = self.min_b.accepts(overlap, b);
        if self.either {
            passes_a || passes_b
        } else {
            passes_a && passes_b
        }
    }
}

use kira_intervals::execution::{JoinRequest, Plan};

fn plan(args: &Args) -> Result<Plan, Error> {
    let sorted = args.has("-sorted");
    if args.has("-g") && !sorted && args.get("--algorithm") != Some("external") {
        return Err(invalid(
            "intersect -g requires -sorted or --algorithm external",
        ));
    }
    JoinRequest {
        sorted,
        persistent: args.has("--index"),
        summary_only: ["-c", "-C", "-u", "-v"].iter().any(|key| args.has(key)),
        filtered: ["-s", "-S", "-split", "-f", "-F", "-r", "-e"]
            .iter()
            .any(|key| args.has(key)),
    }
    .plan(args.get("--algorithm").unwrap_or("auto"))
}

type Sweep = SweepJoin<Box<dyn Iterator<Item = Result<Projected, Error>>>>;

struct DatabaseMeta {
    label: String,
    schema: Option<RecordSchema>,
}

#[derive(Clone, Copy)]
enum Shape {
    Envelope,
    Blocks,
    Bed12,
}

#[derive(Clone, Copy)]
struct Mode {
    shape: Shape,
    clip: ClipOutput,
    wa: bool,
    wb: bool,
    overlap: bool,
    misses: bool,
    presence: bool,
    absence: bool,
    total: bool,
    per_file: bool,
}

impl Mode {
    fn new(args: &Args) -> Result<Self, Error> {
        args.one_of(&["-wo", "-wao", "-loj", "-u", "-v", "-c", "-C"])?;
        if ["-wo", "-wao", "-loj", "-u", "-v", "-c", "-C"]
            .iter()
            .any(|flag| args.has(flag))
            && (args.has("-wa") || args.has("-wb"))
        {
            return Err(invalid("-wa and -wb apply only to ordinary overlap output"));
        }
        let shape = match args.get("--intersection-output") {
            None => Shape::Envelope,
            Some(_)
                if !args.has("-split")
                    || ["-wa", "-wb", "-wo", "-wao", "-loj", "-c", "-C", "-u", "-v"]
                        .iter()
                        .any(|key| args.has(key)) =>
            {
                return Err(invalid(
                    "--intersection-output requires ordinary -split output",
                ));
            }
            Some("envelope") => Shape::Envelope,
            Some("blocks") => Shape::Blocks,
            Some("bed12") => Shape::Bed12,
            Some(_) => {
                return Err(invalid(
                    "expected --intersection-output envelope, blocks or bed12",
                ));
            }
        };
        let clip = ClipOutput::new(args)?;
        if args.has("--clip-output")
            && [
                "--intersection-output",
                "-wa",
                "-wo",
                "-wao",
                "-loj",
                "-c",
                "-C",
                "-u",
                "-v",
            ]
            .iter()
            .any(|flag| args.has(flag))
        {
            return Err(invalid("--clip-output requires clipped overlap output"));
        }
        Ok(Self {
            shape,
            clip,
            wa: args.has("-wa"),
            wb: args.has("-wb") || args.has("-wo") || args.has("-wao") || args.has("-loj"),
            overlap: args.has("-wo") || args.has("-wao"),
            misses: args.has("-wao") || args.has("-loj"),
            presence: args.has("-u"),
            absence: args.has("-v"),
            total: args.has("-c"),
            per_file: args.has("-C"),
        })
    }

    fn hit<I: Iterator<Item = Interval>>(
        self,
        out: Output<'_>,
        a: RecordView<'_>,
        a_format: Format,
        b: (Interval, &str, impl Fn() -> I),
        length: u64,
        database: Option<&DatabaseMeta>,
    ) -> Result<(), Error> {
        if self.presence || self.absence || self.total || self.per_file {
            return Ok(());
        }
        if !matches!(self.shape, Shape::Envelope) {
            let spans = b.2;
            if matches!(self.shape, Shape::Blocks) {
                for span in spans() {
                    bed(out, a.contig, span)?;
                }
                return Ok(());
            }
            let mut parts = spans();
            let first = parts
                .next()
                .ok_or_else(|| invalid("missing split intersection"))?;
            let start = first.start();
            let mut end = first.end();
            let mut n = 1usize;
            for part in parts {
                n += 1;
                end = part.end();
            }
            let name = if a_format == Format::Bed {
                a.payload
                    .split('\t')
                    .nth(3)
                    .filter(|s| !s.is_empty())
                    .unwrap_or(".")
            } else {
                "."
            };
            let strand = match a.strand {
                Strand::Plus => "+",
                Strand::Minus => "-",
                Strand::Unknown => ".",
            };
            write!(
                out,
                "{}\t{start}\t{end}\t{name}\t0\t{strand}\t{start}\t{start}\t0\t{n}\t",
                a.contig
            )?;
            for (i, part) in spans().enumerate() {
                if i != 0 {
                    write!(out, ",")?;
                }
                write!(out, "{}", part.len())?;
            }
            write!(out, "\t")?;
            for (i, part) in spans().enumerate() {
                if i != 0 {
                    write!(out, ",")?;
                }
                write!(out, "{}", part.start() - start)?;
            }
            writeln!(out)?;
            return Ok(());
        }
        if self.wa || self.overlap || self.misses {
            write!(out, "{}", a.payload)?;
        } else {
            let overlap = a
                .interval
                .intersection(b.0)
                .ok_or_else(|| invalid("inconsistent overlap"))?;
            if !write_clipped(out, a, a_format, overlap, self.clip)? {
                return Ok(());
            }
        }
        if self.wb {
            if let Some(database) = database {
                write!(out, "\t{}", database.label)?;
            }
            write!(out, "\t{}", b.1)?;
        }
        if self.overlap {
            write!(out, "\t{length}")?;
        }
        writeln!(out)?;
        Ok(())
    }

    fn finish(
        self,
        out: Output<'_>,
        payload: &str,
        counts: &[usize],
        metadata: &[DatabaseMeta],
    ) -> Result<(), Error> {
        let total: usize = counts.iter().sum();
        if self.total || (self.per_file && counts.len() == 1) {
            writeln!(out, "{}\t{total}", payload)?;
        } else if self.per_file {
            for (count, database) in counts.iter().zip(metadata) {
                writeln!(out, "{}\t{}\t{count}", payload, database.label)?;
            }
        } else if (self.presence && total != 0) || (self.absence && total == 0) {
            writeln!(out, "{}", payload)?;
        } else if self.misses && total == 0 {
            write!(out, "{}", payload)?;
            if metadata.len() > 1 {
                write!(out, "\t.")?;
            }
            metadata[0]
                .schema
                .expect("outer join schema")
                .write_null(out)?;
            if self.overlap {
                write!(out, "\t0")?;
            }
            writeln!(out)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(super) enum ClipOutput {
    Legacy,
    Bed3,
    Bed6,
    Bed12,
    Original,
}

impl ClipOutput {
    pub(super) fn new(args: &Args) -> Result<Self, Error> {
        match args.get("--clip-output") {
            None | Some("legacy") => Ok(Self::Legacy),
            Some("bed3") => Ok(Self::Bed3),
            Some("bed6") => Ok(Self::Bed6),
            Some("bed12") => Ok(Self::Bed12),
            Some("original") => Ok(Self::Original),
            Some(_) => Err(invalid(
                "expected --clip-output legacy, bed3, bed6, bed12, or original",
            )),
        }
    }
}

fn write_clipped_bed12(
    out: Output<'_>,
    record: RecordView<'_>,
    format: Format,
    span: Interval,
    (name, score, strand): (&str, &str, &str),
) -> Result<bool, Error> {
    let mut fields = record.payload.split('\t').skip(6);
    let (thick_start, thick_end, color) = if format == Format::Bed {
        let first = fields
            .next()
            .and_then(|value| value.parse().ok())
            .unwrap_or(record.interval.start());
        let last = fields
            .next()
            .and_then(|value| value.parse().ok())
            .unwrap_or(first);
        (first, last, fields.next().unwrap_or("0"))
    } else {
        (record.interval.start(), record.interval.start(), "0")
    };
    let blocks = if format == Format::Bed && fields.count() >= 3 {
        Some(kira_intervals::formats::split_geometry(
            record.interval,
            record.payload,
            format,
        )?)
    } else {
        None
    };
    let parts = || {
        blocks
            .as_deref()
            .unwrap_or(std::slice::from_ref(&record.interval))
            .iter()
            .filter_map(move |block| block.intersection(span))
    };
    let mut count = 0;
    let mut outer = None::<Interval>;
    let mut coding = None::<Interval>;
    let thick = Interval::new(thick_start, thick_end)?;
    for part in parts() {
        count += 1;
        outer = Some(Interval::new(
            outer.map_or(part.start(), |span| span.start()),
            part.end(),
        )?);
        if let Some(part) = part.intersection(thick) {
            coding = Some(Interval::new(
                coding.map_or(part.start(), |span| span.start()),
                part.end(),
            )?);
        }
    }
    let Some(outer) = outer else {
        return Ok(false);
    };
    let coding = coding.unwrap_or(Interval::new(outer.start(), outer.start())?);
    write!(
        out,
        "{}\t{}\t{}\t{name}\t{score}\t{strand}\t{}\t{}\t{color}\t{count}\t",
        record.contig,
        outer.start(),
        outer.end(),
        coding.start(),
        coding.end()
    )?;
    for part in parts() {
        write!(out, "{},", part.len())?;
    }
    write!(out, "\t")?;
    for part in parts() {
        write!(out, "{},", part.start() - outer.start())?;
    }
    Ok(true)
}

pub(super) fn write_clipped(
    out: Output<'_>,
    record: RecordView<'_>,
    format: Format,
    span: Interval,
    output: ClipOutput,
) -> Result<bool, Error> {
    if matches!(output, ClipOutput::Original) {
        write!(out, "{}\t{}\t{}", record.payload, span.start(), span.end())?;
        return Ok(true);
    }
    let mut attributes = record.payload.split('\t').skip(3);
    let (name, score) = if format == Format::Bed {
        (
            attributes.next().unwrap_or("."),
            attributes.next().unwrap_or("0"),
        )
    } else {
        (".", "0")
    };
    let strand = match record.strand {
        Strand::Plus => "+",
        Strand::Minus => "-",
        Strand::Unknown => ".",
    };
    if matches!(output, ClipOutput::Bed12) {
        return write_clipped_bed12(out, record, format, span, (name, score, strand));
    }
    write!(out, "{}\t{}\t{}", record.contig, span.start(), span.end())?;
    if matches!(output, ClipOutput::Bed6) {
        write!(out, "\t{name}\t{score}\t{strand}")?;
    }
    if matches!(output, ClipOutput::Legacy) && matches!(format, Format::Bed | Format::BedGraph) {
        // BED7+ fields describe the unmodified feature geometry. Keep the
        // independent name, score, and strand, whose meanings survive clipping.
        let tail = record.payload.split('\t').skip(3);
        let limit = if span == record.interval {
            usize::MAX
        } else {
            3
        };
        for field in tail.take(limit) {
            write!(out, "\t{field}")?;
        }
    }
    Ok(true)
}

pub(super) fn run(
    args: &Args,
    backend: Backend,
    explain: bool,
    out: Output<'_>,
) -> Result<(), Error> {
    args.one_of(&["-b", "--index"])?;
    args.one_of(&["-names", "-filenames"])?;
    let a_path = args.require("-a")?;
    let paths = args.list("-b");
    if paths.is_empty() && !args.has("--index") {
        return Err(invalid("intersect requires -b or --index"));
    }
    if args.has("-names") && args.list("-names").len() != paths.len() {
        return Err(invalid("-names must contain one label for each B input"));
    }
    if args.has("--index")
        && ["-sorted", "-filenames", "-names", "-sortout"]
            .iter()
            .any(|flag| args.has(flag))
    {
        return Err(invalid("this option is unsupported with --index"));
    }
    check_stdin(
        std::iter::once(a_path)
            .chain(paths.iter().map(String::as_str))
            .chain(args.get("-g")),
    )?;
    let filter = Filter::new(args)?;
    let mode = Mode::new(args)?;
    let declared = RecordSchema::explicit_width(args)?;
    if declared.is_some() && !mode.misses {
        return Err(invalid("--b-fields requires -wao or -loj"));
    }

    let plan = plan(args)?;
    let bin_order = args.has("--bedtools-order");
    if bin_order && (plan != Plan::Indexed || !mode.wb || args.has("-sortout")) {
        return Err(invalid(
            "--bedtools-order requires indexed text B output without -sortout",
        ));
    }
    if args.has("-sortout") && matches!(plan, Plan::Sweep | Plan::External) {
        return Err(invalid("-sortout requires indexed text inputs"));
    }
    if args.has("--tmp-dir") && plan != Plan::External {
        return Err(invalid("intersect --tmp-dir requires --algorithm external"));
    }
    if explain {
        let selected = match plan {
            Plan::Indexed => "indexed",
            Plan::Endpoint => "endpoint",
            Plan::Sweep => "sweep",
            Plan::Persistent => "persistent",
            Plan::External => "external",
        };
        let bytes = |path: &str| {
            std::fs::metadata(path)
                .ok()
                .map_or("unknown".to_owned(), |file| file.len().to_string())
        };
        writeln!(
            out,
            "algorithm\t{selected}\nsimd\t{backend}\nthreads\t{}\nmemory_budget_bytes\t{}\na_file_bytes\t{}\nb_databases\t{}\npersistent_index\t{}\nsorted_input_required\t{}",
            args.threads,
            args.budget.remaining,
            bytes(a_path),
            paths.len(),
            args.get("--index").unwrap_or("none"),
            plan == Plan::Sweep
        )?;
        for path in paths {
            writeln!(out, "b_file_bytes\t{}\t{path}", bytes(path))?;
        }
        return Ok(());
    }

    if plan == Plan::External {
        return external_join(args, backend, out);
    }
    let mut budget = args.budget;
    let contig_order = if args.has("-g") {
        let genome = super::operations::genome(args)?;
        budget = budget.after_genome(&genome)?;
        Some(std::sync::Arc::new(
            genome
                .into_iter()
                .enumerate()
                .map(|(index, (name, _))| (name, index))
                .collect(),
        ))
    } else {
        None
    };
    budget.reserve(
        paths.len().max(1).saturating_mul(size_of::<usize>()),
        "count arrays",
    )?;
    let mut memory = budget.remaining;
    let mut metadata: Vec<DatabaseMeta> = Vec::new();
    let mut stored = Vec::new();
    let mut geometry = Vec::new();
    let mut endpoint = Vec::new();
    let mut sweeps: Vec<Sweep> = Vec::new();
    for (id, path) in paths.iter().enumerate() {
        let (reader, format) =
            super::alignment_join::Reader::open(args, path, "--b-format", mode.wb || mode.misses)?;
        let label = args.list("-names").get(id).cloned().unwrap_or_else(|| {
            if args.has("-filenames") {
                path.to_owned()
            } else {
                (id + 1).to_string()
            }
        });
        if plan == Plan::Endpoint {
            let mut builder = EndpointBuilder::default();
            reader.visit_views(|entry| {
                if let EntryView::Record(row) = entry
                    && !row.interval.is_empty()
                {
                    memory = memory
                        .checked_sub(40 + row.contig.len())
                        .ok_or_else(|| invalid("endpoint arrays exceed --memory-limit"))?;
                    builder.insert(row.contig, row.interval);
                }
                Ok(())
            })?;
            endpoint.push(builder.finish_with_threads(args.threads));
            metadata.push(DatabaseMeta {
                label,
                schema: None,
            });
            continue;
        }
        let mut projected = reader.projected(filter.split);
        if bin_order && format != Format::Bed {
            return Err(invalid("--bedtools-order expects BED databases"));
        }
        let (first, schema) = if mode.misses || bin_order {
            let first = projected.next().transpose()?;
            let schema = RecordSchema::from_text(
                format,
                args.tsv_columns,
                first.as_ref().map(|(row, _)| row.payload.as_str()),
                declared.or_else(|| (bin_order && first.is_none()).then_some(3)),
            )?;
            if let Some(previous) = metadata.first().and_then(|entry| entry.schema) {
                previous.require_compatible(schema)?;
            }
            (first, Some(schema))
        } else {
            (None, None)
        };
        metadata.push(DatabaseMeta { label, schema });
        let rows = first.into_iter().map(Ok).chain(projected).map(move |row| {
            let (record, blocks) = row?;
            if bin_order && (record.interval.is_empty() || record.interval.end() > 1 << 35) {
                return Err(invalid(
                    "--bedtools-order requires nonempty BED intervals within 32 Gi bases",
                ));
            }
            if let Some(schema) = schema {
                schema.check(&record.payload)?;
            }
            Ok((record, blocks))
        });
        match plan {
            Plan::Endpoint => unreachable!(),
            Plan::Indexed => {
                let mut data = Vec::new();
                let mut names = Names::default();
                let mut parts = Vec::new();
                for record in rows {
                    let (record, blocks) = record?;
                    if filter.split {
                        memory = memory
                            .checked_sub(
                                size_of::<Option<Blocks>>()
                                    + blocks.as_ref().map_or(0, Blocks::heap_bytes),
                            )
                            .ok_or_else(|| invalid("blocks exceed --memory-limit"))?;
                        parts.push(blocks);
                    }
                    let text: Box<str> = if mode.wb {
                        record.payload.as_str().into()
                    } else {
                        "".into()
                    };
                    let len = text.len();
                    data.push(names.feature(&mut memory, (&record).into(), text, len)?);
                }
                stored.push(data);
                geometry.push(parts);
            }
            Plan::Sweep => {
                let stream: Box<dyn Iterator<Item = Result<Projected, Error>>> = Box::new(rows);
                let mut sweep =
                    SweepJoin::from_projected(stream).with_active_limit(memory / paths.len());
                if let Some(order) = &contig_order {
                    sweep = sweep.with_contig_order(std::sync::Arc::clone(order));
                }
                sweeps.push(sweep);
            }
            Plan::Persistent | Plan::External => unreachable!(),
        }
    }
    let persistent = args
        .get("--index")
        .map(|path| PersistentIndex::open_with_limit(path, memory))
        .transpose()?;
    let _data = args.retained(memory)?;
    let _index = persistent
        .as_ref()
        .map(|index| args.index_memory(index))
        .transpose()?;
    if let Some(index) = &persistent {
        memory = MemoryBudget { remaining: memory }
            .after_index(index, args.references.has_aliases())?
            .remaining;
    }
    let _aliases = args.memory().reserve(
        Class::Index,
        persistent
            .as_ref()
            .filter(|_| args.references.has_aliases())
            .map_or(0, |index| index.contig_count().saturating_mul(80)),
    )?;
    let keys = persistent
        .as_ref()
        .map(|index| IndexKeys::new(args, index))
        .transpose()?;
    let (mut a_reader, a_format) =
        super::alignment_join::Reader::open(args, a_path, "--a-format", true)?;
    if let Some(index) = &persistent {
        a_reader = a_reader.inherit_projection(index, a_format);
        let schema = mode
            .misses
            .then(|| RecordSchema::from_index(index, declared))
            .transpose()?;
        metadata.push(DatabaseMeta {
            label: "1".into(),
            schema,
        });
    }
    let indices: Vec<_> = stored
        .iter()
        .map(|rows| Feature::index(rows, args.threads))
        .collect();
    let mut counts = vec![0; metadata.len()];
    if matches!(plan, Plan::Endpoint | Plan::Persistent) {
        let split_format = if filter.split {
            Some(
                persistent
                    .as_ref()
                    .and_then(|index| index.schema())
                    .ok_or_else(|| invalid("split join requires an index with a format"))?
                    .0,
            )
        } else {
            None
        };
        let unfiltered = !filter.split
            && !filter.same
            && !filter.opposite
            && filter.min_a.is_zero()
            && filter.min_b.is_zero();
        let render = |entry: EntryView<'_>,
                      out: Output<'_>,
                      counts: &mut [usize]|
         -> Result<(), Error> {
            match entry {
                EntryView::Header(line) => {
                    if args.has("-header") {
                        writeln!(out, "{line}")?;
                    }
                }
                EntryView::Record(a) => {
                    if let Some(index) = &persistent {
                        let key = keys.as_ref().unwrap().lookup(a.contig);
                        if unfiltered && (mode.total || mode.per_file) {
                            counts[0] = index.count(key, a.interval);
                        } else if unfiltered && (mode.presence || mode.absence) {
                            counts[0] = usize::from(index.exists(key, a.interval));
                        } else {
                            counts[0] = 0;
                            let a_parts = if filter.split {
                                Some(kira_intervals::formats::split_geometry(
                                    a.interval, a.payload, a_format,
                                )?)
                            } else {
                                None
                            };
                            let _a_charge = args.memory().reserve(
                                Class::Scratch,
                                a_parts
                                    .as_ref()
                                    .map_or(0, |v| v.capacity() * size_of::<Interval>()),
                            )?;
                            let left = a_parts.as_deref().map_or_else(
                                || BlockedInterval::new(&a.interval, None),
                                BlockedInterval::from_parts,
                            );
                            for hit in index.overlapping(key, a.interval) {
                                if !filter.strand_matches(a.strand, hit.strand()) {
                                    continue;
                                }
                                let stored = split_format.and_then(|_| hit.block_view());
                                let mut decoded = Vec::new();
                                let mut scratch = args.memory().empty(Class::Scratch);
                                if let Some(format) = split_format
                                    && stored.is_none()
                                {
                                    kira_intervals::formats::visit_split_geometry(
                                        hit.interval,
                                        hit.payload(),
                                        format,
                                        |part| {
                                            if decoded.len() == decoded.capacity() {
                                                let capacity =
                                                    decoded.capacity().saturating_mul(2).max(4);
                                                scratch.resize(
                                                    capacity.saturating_mul(size_of::<Interval>()),
                                                )?;
                                                decoded
                                                    .try_reserve_exact(capacity - decoded.len())
                                                    .map_err(|_| {
                                                        invalid("could not allocate split geometry")
                                                    })?;
                                            }
                                            decoded.push(part);
                                            Ok(())
                                        },
                                    )?;
                                }
                                let fallback = if split_format.is_some() {
                                    BlockedInterval::from_parts(&decoded)
                                } else {
                                    BlockedInterval::new(&hit.interval, None)
                                };
                                let right_length =
                                    stored.map_or(fallback.length, |view| view.length());
                                let overlaps = || {
                                    let min_end = left.parts.first().map_or(0, |part| part.start());
                                    let fallback_start = fallback
                                        .parts
                                        .partition_point(|part| part.end() <= min_end);
                                    let right = (fallback_start..).map_while({
                                        let mut stored = stored.map(|view| view.iter_from(min_end));
                                        move |i| match &mut stored {
                                            Some(iter) => iter.next(),
                                            None => fallback.parts.get(i).copied(),
                                        }
                                    });
                                    intersect_ordered_blocks(left.parts.iter().copied(), right)
                                };
                                let length: u64 = overlaps().map(Interval::len).sum();
                                if length == 0
                                    || !filter.fractions(length, left.length, right_length)
                                {
                                    continue;
                                }
                                counts[0] += 1;
                                if mode.presence || mode.absence {
                                    break;
                                }
                                if !mode.total && !mode.per_file {
                                    let payload = if mode.wb { hit.payload() } else { "" };
                                    mode.hit(
                                        out,
                                        a,
                                        a_format,
                                        (hit.interval, payload, overlaps),
                                        length,
                                        None,
                                    )?;
                                }
                            }
                        }
                    } else {
                        for (n, index) in counts.iter_mut().zip(&endpoint) {
                            *n = index.count(a.contig, a.interval);
                        }
                    }
                    mode.finish(out, a.payload, counts, &metadata)?;
                }
            }
            Ok(())
        };
        if args.threads == 1 {
            return a_reader.visit_views(|entry| render(entry, out, &mut counts));
        }
        return parallel::ordered_views(
            args,
            (memory, 4096),
            |visit| a_reader.visit_views(visit),
            metadata.len() * size_of::<usize>(),
            || vec![0; metadata.len()],
            |counts, entry, out| render(entry, out, counts),
            out,
        );
    }
    if plan == Plan::Sweep
        && (mode.total || mode.per_file || mode.presence || mode.absence)
        && !filter.split
        && !filter.same
        && !filter.opposite
        && filter.min_a.is_zero()
        && filter.min_b.is_zero()
    {
        let mut counters = sweeps
            .into_iter()
            .map(|s| kira_intervals::algorithms::CountSweep::new(s, args.memory()))
            .collect::<Result<Vec<_>, _>>()?;
        for entry in a_reader {
            match entry? {
                Entry::Header(line) if args.has("-header") => writeln!(out, "{line}")?,
                Entry::Header(_) => (),
                Entry::Record(row) => {
                    for (counter, count) in counters.iter_mut().zip(&mut counts) {
                        *count = counter.count(&row)?;
                    }
                    mode.finish(out, &row.payload, &counts, &metadata)?;
                }
            }
        }
        for sweep in counters {
            sweep.finish()?;
        }
        return Ok(());
    }
    for entry in a_reader.with_blocks(filter.split) {
        let (entry, parts) = entry?;
        let a = match entry {
            Entry::Record(record) => record,
            Entry::Header(header) => {
                if args.has("-header") {
                    writeln!(out, "{header}")?;
                }
                continue;
            }
        };
        counts.fill(0);
        let a_blocks = BlockedInterval::new(&a.interval, parts.as_ref());
        let cached = |id: usize, pos: usize| geometry[id].get(pos).and_then(Option::as_ref);
        if bin_order || (args.has("-sortout") && plan == Plan::Indexed && mode.wb) {
            let mut ordered = Vec::new();
            let mut scratch = MemoryBudget { remaining: memory };
            let mut status = Ok(());
            for (database_id, index) in indices.iter().enumerate() {
                index.visit(&a.contig, a.interval, |record_id, row| {
                    if status.is_ok() {
                        status = scratch.reserve(
                            2 * size_of::<(Interval, usize, usize, &Feature<Box<str>>)>(),
                            "sorted hits",
                        );
                        if status.is_ok() {
                            ordered.push((row.interval, database_id, record_id, row));
                        }
                    }
                });
            }
            status?;
            let _hits = args
                .memory()
                .reserve(Class::Scratch, memory - scratch.remaining)?;
            if bin_order {
                ordered.sort_unstable_by_key(|&(interval, database_id, record_id, _)| {
                    (bedtools_bin(interval), database_id, record_id)
                });
            } else {
                ordered.sort_unstable_by_key(|&(interval, database_id, record_id, _)| {
                    (interval, database_id, record_id)
                });
            }
            for (_, id, pos, row) in ordered {
                let database = &metadata[id];
                if let Some(length) = filter.hit_length((&a, a_blocks), row.view(), cached(id, pos))
                {
                    counts[id] += 1;
                    mode.hit(
                        out,
                        (&a).into(),
                        a_format,
                        (row.interval, &row.payload, || {
                            let right = BlockedInterval::new(&row.interval, cached(id, pos));
                            block_intersections(a_blocks.parts, right.parts)
                        }),
                        length,
                        (metadata.len() > 1).then_some(database),
                    )?;
                }
            }
            mode.finish(out, &a.payload, &counts, &metadata)?;
            continue;
        }
        for (id, database) in metadata.iter().enumerate() {
            if plan == Plan::Indexed && (mode.presence || mode.absence) {
                if indices[id].any(&a.contig, a.interval, |pos, b| {
                    filter
                        .hit_length((&a, a_blocks), b.view(), cached(id, pos))
                        .is_some()
                }) {
                    counts[id] = 1;
                    break;
                }
                continue;
            }
            let mut visit = |b: RecordView<'_>, blocks: Option<&Blocks>| -> Result<(), Error> {
                if let Some(length) = filter.hit_length((&a, a_blocks), b, blocks) {
                    counts[id] += 1;
                    mode.hit(
                        out,
                        (&a).into(),
                        a_format,
                        (b.interval, b.payload, || {
                            let right = BlockedInterval::new(&b.interval, blocks);
                            block_intersections(a_blocks.parts, right.parts)
                        }),
                        length,
                        (metadata.len() > 1).then_some(database),
                    )?;
                }
                Ok(())
            };
            match plan {
                Plan::Endpoint => unreachable!(),
                Plan::Sweep => sweeps[id].visit_projected(&a, |b, parts| visit(b.into(), parts))?,
                Plan::Indexed => {
                    let mut result = Ok(());
                    indices[id].visit(&a.contig, a.interval, |pos, b| {
                        if result.is_ok() {
                            result = visit(b.view(), cached(id, pos));
                        }
                    });
                    result?;
                }
                Plan::External => unreachable!(),
                Plan::Persistent => unreachable!(),
            }
        }
        mode.finish(out, &a.payload, &counts, &metadata)?;
    }
    for sweep in sweeps {
        sweep.finish()?;
    }
    Ok(())
}

fn external_join(args: &Args, backend: Backend, out: Output<'_>) -> Result<(), Error> {
    if args
        .get("-g")
        .is_some_and(|path| matches!(path, "-" | "stdin"))
    {
        return Err(invalid(
            "external intersection requires a reusable file for -g",
        ));
    }
    let mut temporary = tempfile::Builder::new();
    temporary.prefix("kira-intersect-");
    let directory = match args.get("--tmp-dir") {
        Some(path) => temporary.tempdir_in(path)?,
        None => temporary.tempdir()?,
    };
    let mut sorted = args.clone();
    sorted.values.remove("--tmp-dir");
    sorted.values.remove("--a-format");
    sorted.values.remove("--b-format");
    sorted.values.remove("--format");
    sorted
        .values
        .insert("--algorithm".into(), vec!["sweep".into()]);
    sorted.switches.insert("-sorted".into());
    let paths = args.list("-b");
    if sorted.switches.remove("-filenames") {
        sorted.values.insert("-names".into(), paths.to_vec());
    }

    let spool = |side, path, number, header| -> Result<String, Error> {
        let explicit = args.get(side).or_else(|| args.get("--format"));
        let kind = tracks_io::kind(path, explicit);
        let converted = tracks_io::decoded_format(&kind);
        let format = match converted {
            Some(format) => format,
            None => explicit.map_or_else(|| Format::infer(path), str::parse)?,
        };
        let extension = match format {
            Format::Bed => "bed",
            Format::BedGraph => "bedgraph",
            Format::Gff => "gff",
            Format::Gtf => "gtf",
            Format::Vcf => "vcf",
            Format::Sam => "sam",
            Format::Tsv => "tsv",
        };
        let file = directory.path().join(format!("{number}.{extension}"));
        let mut sink = std::io::BufWriter::new(std::fs::File::create(&file)?);
        let mut options = Args {
            spill_bytes: args.spill_bytes.clone(),
            resolved_seed: Arc::default(),
            batch_times: Arc::default(),
            threads: args.threads,
            budget: args.budget,
            switches: BTreeSet::new(),
            values: BTreeMap::from([
                ("-i".into(), vec![path.to_owned()]),
                (
                    "--format".into(),
                    vec![if converted.is_some() {
                        kind
                    } else {
                        extension.into()
                    }],
                ),
                ("--algorithm".into(), vec!["external".into()]),
            ]),
            references: args.references.clone(),
            tsv_columns: args.tsv_columns,
        };
        for key in [
            "-g",
            "--tmp-dir",
            "--memory-limit",
            "--buffer-size",
            "--variant-overlap",
            "--reference",
        ] {
            if let Some(value) = args.get(key) {
                options.values.insert(key.into(), vec![value.to_owned()]);
            }
        }
        // Preserve the VCF version for the second parsing pass on either side.
        if header || format == Format::Vcf {
            options.switches.insert("-header".into());
        }
        super::sort::run(&options, &mut sink)?;
        sink.flush()?;
        file.into_os_string()
            .into_string()
            .map_err(|_| invalid("temporary directory path must be valid UTF-8"))
    };

    sorted.values.insert(
        "-a".into(),
        vec![spool(
            "--a-format",
            args.require("-a")?,
            0,
            args.has("-header"),
        )?],
    );
    let inputs = paths
        .iter()
        .enumerate()
        .map(|(index, path)| spool("--b-format", path.as_str(), index + 1, false))
        .collect::<Result<Vec<_>, _>>()?;
    sorted.values.insert("-b".into(), inputs);
    run(&sorted, backend, false, out)
}

// BEDTools visits fine bins before coarser bins, then source ordinals
// inside a bin. Compute the smallest enclosing bin from the highest bit
// at which the two inclusive endpoints differ.
fn bedtools_bin(span: Interval) -> (u32, u64) {
    let differing = span.start() ^ (span.end() - 1);
    let bits = u64::BITS - differing.leading_zeros();
    let level = bits.saturating_sub(14).div_ceil(3);
    (level, span.start() >> (14 + 3 * level))
}
