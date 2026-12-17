mod aggregate;
#[cfg(feature = "alignment")]
mod alignment;
mod alignment_join;
use aggregate::Aggregate;
mod compact;
mod counting;
mod features;
mod intersect;
mod native;
mod numeric;
mod operations;
mod parallel;
mod reference;
#[cfg(feature = "bigwig")]
mod signal;
mod tracks_io;
use kira_intervals::reference::ReferenceDictionary;
use reference::IndexKeys;
mod schema;
mod sectioned;
mod sequence;
mod sort;
mod table;
mod transforms;
mod variants_validate;

use kira_intervals::{
    Backend, Error, Interval, Record,
    formats::{
        DEFAULT_BUFFER_SIZE, Entry, EntryView, Format, IntervalReader, TsvColumns, open_text,
    },
    memory::{Class, Pool, Reservation},
    persistent::{IndexBuilder, PersistentIndex},
};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    io::{BufRead, Read, Write},
    path::Path,
    sync::Arc,
};

type Output<'a> = &'a mut dyn Write;
type Reader = IntervalReader<Box<dyn BufRead>>;

const HELP: &str = "kira-intervals: genomic interval processing\n\
Usage: kira-intervals COMMAND [OPTIONS]\n\
Commands: intersect, merge, subtract, complement, closest, window, coverage,\n\
          genomecov, sort, cluster, multiinter, unionbedg, map, jaccard, slop,\n\
          flank, shift, makewindows, random, shuffle, sample, groupby, expand,\n\
          getfasta, maskfasta, nuc, bamtobed, bedtobam, multicov, index, query, validate, convert, stats,\n\
          inspect, batch, explain, fetch, pairtopair, transcripts, signal, table\n\
Use kira-intervals COMMAND --help for accepted options.\n";

struct Schema {
    values: &'static str,
    switches: &'static str,
    lists: &'static str,
}

fn schema(command: &str) -> Option<Schema> {
    let (values, switches, lists) = match command {
        "fetch" => (
            "-i --region --regions --coordinates --reference --fetch-backend --variant-index --build-variant-index",
            "-header --project",
            "",
        ),
        "table" => ("-i --from --to --coordinates --schema", "", ""),
        "signal" => ("-a -b --a-format", "-split --sorted --moments", ""),
        "pairtopair" => ("-a -b -type -f", "-s -S -c -u -v", ""),
        "transcripts" => (
            "-i --annotation-format --model --missing-parent --annotation-profile",
            "",
            "",
        ),
        "intersect" | "explain" => (
            "-a -f -F -g --index --algorithm --alignment-backend --tmp-dir --a-format --b-format --reference --b-fields --intersection-output --clip-output",
            "-wa -wb -wo -wao -loj -u -v -c -C -r -e -s -S -split -sorted -header -filenames -sortout --bedtools-order --explain",
            "-b -names",
        ),
        "sort" => ("-i -g --tmp-dir --algorithm", "-header", ""),
        "merge" | "cluster" => ("-i -d -g", "-s", ""),
        "subtract" => (
            "-a -b -f -F --a-format --b-format --clip-output",
            "-A -s -S -r -e -split",
            "",
        ),
        "complement" => ("-i -g", "-L", ""),
        "closest" => (
            "-a -D -k -t -mdb --min-distance --max-distance --a-format --b-format --b-fields",
            "-d -io -iu -id -fu -fd -s -S -header -filenames",
            "-b -names",
        ),
        "window" => (
            "-a -b -w -l -r --a-format --b-format",
            "-sw -sm -Sm -c -u -v",
            "",
        ),
        "coverage" => (
            "-a -b --a-format --b-format --reference -q --missing-mapq --unit --denominator -g --fragment-order --tmp-dir",
            "--high-precision -counts -mean -d -hist -sorted -s -S -split -p --primary-only --exclude-secondary --exclude-supplementary --exclude-duplicates --exclude-qcfail",
            "",
        ),
        "genomecov" => (
            "-i -g -ibam --reference --unit --fragment-order --tmp-dir",
            "--high-precision -bg -bga -d -dz -split -ignoreD -sorted",
            "",
        ),
        "multiinter" | "unionbedg" => ("-g -filler", "-header -empty", "-i -names"),
        "map" => (
            "-a -b -c -o -null --a-format --b-format --index",
            "-s -S",
            "",
        ),
        "jaccard" => ("-a -b --a-format --b-format", "--high-precision", ""),
        "slop" | "flank" => ("-i -g -b -l -r --annotation-output", "-s -pct -header", ""),
        "shift" => ("-i -g -s -p -m --annotation-output", "-pct -header", ""),
        "makewindows" => ("-b -g -w -s -n -i", "-reverse", ""),
        "sample" => ("-i -n -seed --seed --replicate", "-header", ""),
        "random" => ("-g -l -n -seed --seed --replicate", "", ""),
        "shuffle" => (
            "-i -g -excl -seed --seed --replicate --annotation-output",
            "-chrom -chromFirst -header",
            "",
        ),
        "groupby" => ("-i -g -c -o", "-inheader -outheader", ""),
        "expand" => ("-i -c", "", ""),
        "batch" => ("--index --manifest", "--sectioned --framed", ""),
        "getfasta" => (
            "-fi -bed -fo --verify-reference",
            "-s -name -name+ -nameOnly -split -tab -bedOut -fullHeader -rna",
            "",
        ),
        "maskfasta" => ("-fi -bed -fo -mc", "-soft -fullHeader", ""),
        "nuc" => (
            "-fi -bed -pattern --verify-reference",
            "-s -seq -C -fullHeader",
            "",
        ),
        "bamtobed" => ("-i --reference", "-split -splitD -bed12 -cigar", ""),
        "bedtobam" => ("-i -g -mapq", "-bed12 -ubam", ""),
        "multicov" => (
            "-bed -q -f --assignment --fragment-scope --discordant --multimapping --missing-nh --reference --unit --missing-mapq --fragment-order --tmp-dir",
            "--assignment-summary -split -s -S -r -D -F -p --bedtools --primary-only --exclude-secondary --exclude-supplementary",
            "-bams",
        ),
        "index" => (
            "-i --input --output --assembly --algorithm --tmp-dir --numeric-column --section-page-bytes",
            "--compact --sectioned -sorted -split",
            "",
        ),
        "query" => ("--index --region", "--bed --sectioned", ""),
        "inspect" => ("--index --verify-source", "--sectioned", ""),
        "validate" => (
            "-i --input -g --check-ref --breakends --verify-reference",
            "--strict --identity-report",
            "",
        ),
        "stats" => ("-i --input", "", ""),
        "convert" => ("-i --input --to --ends", "-split", ""),
        _ => return None,
    };
    Some(Schema {
        values,
        switches,
        lists,
    })
}

/// Remaining managed bytes at an execution boundary. A child stage may
/// reuse its parent's remainder only after the previous stage has drained.
#[derive(Clone, Copy, Default)]
struct MemoryBudget {
    remaining: usize,
}

impl MemoryBudget {
    fn reserve(&mut self, bytes: usize, what: &str) -> Result<(), Error> {
        self.remaining = self
            .remaining
            .checked_sub(bytes)
            .ok_or_else(|| invalid(format!("{what} exceed --memory-limit")))?;
        Ok(())
    }

    fn after_genome(mut self, genome: &[(String, u64)]) -> Result<Self, Error> {
        for (name, _) in genome {
            self.reserve(128 + name.len() * 2, "genome dictionary entries")?;
        }
        Ok(self)
    }

    fn after_index(mut self, index: &PersistentIndex, aliases: bool) -> Result<Self, Error> {
        self.reserve(index.storage_bytes(), "index bytes")?;
        for (name, _) in index.reference_lengths() {
            self.reserve(128 + name.len(), "index reference lengths")?;
        }
        if aliases {
            self.reserve(index.contig_count().saturating_mul(80), "index aliases")?;
        }
        Ok(self)
    }
}

#[derive(Clone)]
struct Args {
    spill_bytes: Arc<std::sync::atomic::AtomicU64>,
    resolved_seed: Arc<std::sync::OnceLock<u64>>,
    batch_times: Arc<std::sync::OnceLock<(f64, f64)>>,
    threads: usize,
    budget: MemoryBudget,
    switches: BTreeSet<String>,
    values: BTreeMap<String, Vec<String>>,
    references: Arc<ReferenceDictionary>,
    tsv_columns: TsvColumns,
}

impl Args {
    fn memory(&self) -> &Pool {
        self.references.memory()
    }
    fn retained(&self, remaining: usize) -> Result<Reservation, Error> {
        self.memory()
            .reserve(Class::Index, self.budget.remaining - remaining)
    }
    fn index_memory(&self, index: &PersistentIndex) -> Result<Reservation, Error> {
        let index_bytes = self.memory().reserve(Class::Index, index.storage_bytes())?;
        self.memory()
            .reserve(Class::Scratch, index.validation_scratch_bytes())?;
        Ok(index_bytes)
    }
    fn record_spill(&self, bytes: u64) {
        self.spill_bytes
            .fetch_add(bytes, std::sync::atomic::Ordering::Relaxed);
    }

    fn parse(schema: &Schema, raw: Vec<String>) -> Result<Self, Error> {
        let shared = "--format --variant-overlap --memory-limit --buffer-size --threads --columns --aliases --assembly --stats-file";
        let mut args = Self {
            spill_bytes: Arc::default(),
            resolved_seed: Arc::default(),
            batch_times: Arc::default(),
            threads: 1,
            budget: MemoryBudget::default(),
            switches: BTreeSet::new(),
            values: BTreeMap::new(),
            references: Arc::default(),
            tsv_columns: TsvColumns::default(),
        };
        let mut raw = raw.into_iter().peekable();
        while let Some(flag) = raw.next() {
            if args.switches.contains(&flag) || args.values.contains_key(&flag) {
                return Err(invalid(format!("duplicate option {flag}")));
            }
            if schema
                .switches
                .split_whitespace()
                .chain([
                    "--quiet",
                    "--verbose",
                    "--stats",
                    "--stats-json",
                    "--gzip",
                    "--bgzf",
                ])
                .any(|item| item == flag)
            {
                args.switches.insert(flag);
            } else if schema
                .values
                .split_whitespace()
                .chain(shared.split_whitespace())
                .any(|item| item == flag)
            {
                let value = raw
                    .next()
                    .filter(|value| !looks_like_flag(value))
                    .ok_or_else(|| invalid(format!("{flag} requires a value")))?;
                args.values.insert(flag, vec![value]);
            } else if schema.lists.split_whitespace().any(|item| item == flag) {
                let mut values = Vec::new();
                while raw.peek().is_some_and(|value| !looks_like_flag(value)) {
                    values.push(raw.next().unwrap());
                }
                if values.is_empty() {
                    return Err(invalid(format!("{flag} requires at least one value")));
                }
                args.values.insert(flag, values);
            } else {
                return Err(invalid(format!("unsupported option {flag:?}")));
            }
        }
        args.threads = args.number("--threads", 1)?;
        if !(1..=256).contains(&args.threads) {
            return Err(invalid("--threads must be between 1 and 256"));
        }
        args.budget.remaining = args
            .get("--memory-limit")
            .map_or_else(default_memory, |value| size(value, "--memory-limit"))?;
        let buffer = args.buffer()?;
        if let Some(columns) = args.get("--columns") {
            let columns = columns
                .split(',')
                .map(|value| {
                    value
                        .parse::<usize>()
                        .ok()
                        .and_then(|value| value.checked_sub(1))
                        .ok_or_else(|| {
                            invalid("--columns expects positive one-based column numbers")
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;
            args.tsv_columns = match columns.as_slice() {
                [contig, start, end] | [contig, start, end, _] => TsvColumns {
                    contig: *contig,
                    start: *start,
                    end: *end,
                    strand: columns.get(3).copied(),
                },
                _ => return Err(invalid("--columns expects CONTIG,START,END[,STRAND]")),
            };
        }
        let limit = args.budget.remaining;
        if let Some(path) = args.get("--aliases").map(str::to_owned) {
            args.references = Arc::new(ReferenceDictionary::new(Arc::new(read_aliases(
                &path,
                buffer,
                &mut args.budget,
            )?))?);
        }
        let aliases = Arc::try_unwrap(args.references).expect("new private dictionary");
        args.references =
            Arc::new(aliases.with_memory_limit(limit, limit - args.budget.remaining)?);
        if args.get("--assembly") == Some("") {
            return Err(invalid("empty assembly label"));
        }
        if args.has("--fragment-order") && args.get("--unit") != Some("fragment") {
            return Err(invalid("--fragment-order requires --unit fragment"));
        }
        args.references.declare("", None, args.get("--assembly"))?;
        Ok(args)
    }

    fn has(&self, name: &str) -> bool {
        self.switches.contains(name) || self.values.contains_key(name)
    }

    fn get(&self, name: &str) -> Option<&str> {
        self.values.get(name).map(|values| values[0].as_str())
    }

    fn list(&self, name: &str) -> &[String] {
        self.values.get(name).map_or(&[], Vec::as_slice)
    }

    fn require(&self, name: &str) -> Result<&str, Error> {
        self.get(name)
            .ok_or_else(|| invalid(format!("missing {name}")))
    }

    fn one_of(&self, names: &[&str]) -> Result<(), Error> {
        if names.iter().filter(|name| self.has(name)).count() > 1 {
            return Err(invalid(format!(
                "options are mutually exclusive: {}",
                names.join(", ")
            )));
        }
        Ok(())
    }

    fn input(&self) -> Result<&str, Error> {
        self.one_of(&["-i", "--input"])?;
        Ok(self
            .get("-i")
            .or_else(|| self.get("--input"))
            .unwrap_or("-"))
    }

    fn number<T: std::str::FromStr>(&self, name: &str, default: T) -> Result<T, Error> {
        self.get(name).map_or(Ok(default), |value| {
            value
                .parse()
                .map_err(|_| invalid(format!("invalid value for {name}: {value:?}")))
        })
    }

    fn buffer(&self) -> Result<usize, Error> {
        let bytes = self
            .get("--buffer-size")
            .map_or(Ok(DEFAULT_BUFFER_SIZE), |value| {
                size(value, "--buffer-size")
            })?;
        if !(2..=16 * 1024 * 1024).contains(&bytes) {
            return Err(invalid("--buffer-size must be between 2 bytes and 16 MiB"));
        }
        Ok(bytes)
    }

    fn reader(&self, path: &str, format_option: &str) -> Result<(Reader, Format), Error> {
        let explicit = self.get(format_option).or_else(|| self.get("--format"));
        if let Some((source, format)) = tracks_io::converted(path, explicit, self)? {
            return Ok((self.configured_reader(source, format)?, format));
        }
        let format = explicit.map_or_else(|| Format::infer(path), str::parse)?;
        Ok((
            self.configured_reader(open_text(path, self.buffer()?)?, format)?,
            format,
        ))
    }

    fn configured_reader<R: BufRead>(
        &self,
        source: R,
        format: Format,
    ) -> Result<IntervalReader<R>, Error> {
        let reader = IntervalReader::new(source, format)?
            .with_variant_overlap(self.get("--variant-overlap").unwrap_or("record").parse()?)
            .with_tsv_columns(self.tsv_columns)
            .with_max_line(
                self.budget
                    .remaining
                    .min(kira_intervals::formats::DEFAULT_MAX_LINE),
            );
        Ok(reader.with_references(Arc::clone(&self.references)))
    }

    fn load(
        &self,
        path: &str,
        format_option: &str,
        remaining: &mut usize,
    ) -> Result<(Vec<Record>, Format), Error> {
        let (reader, format) = self.reader(path, format_option)?;
        let mut loaded = Vec::new();
        for record in records(reader) {
            let record = record?;
            charge(remaining, &record)?;
            loaded.push(record);
        }
        Ok((loaded, format))
    }
}

fn read_aliases(
    path: &str,
    buffer: usize,
    budget: &mut MemoryBudget,
) -> Result<HashMap<String, String>, Error> {
    if matches!(path, "-" | "stdin") {
        return Err(invalid("--aliases requires a separate file"));
    }
    let mut reader = open_text(path, buffer)?;
    let mut aliases = HashMap::new();
    let mut line = String::new();
    loop {
        line.clear();
        let bound = budget
            .remaining
            .min(kira_intervals::formats::DEFAULT_MAX_LINE);
        let bytes = (&mut reader).take(bound as u64 + 1).read_line(&mut line)?;
        if bytes == 0 {
            break;
        }
        if bytes > bound {
            return Err(invalid(
                "aliases exceed --memory-limit or maximum line size",
            ));
        }
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (source, canonical) = line
            .split_once('\t')
            .ok_or_else(|| invalid("alias rows require two tab-separated contig names"))?;
        if [source, canonical].iter().any(|name| {
            name.is_empty()
                || name
                    .bytes()
                    .any(|byte| byte.is_ascii_whitespace() || byte == 0)
        }) {
            return Err(invalid(
                "alias contigs must be nonempty and free of ASCII whitespace",
            ));
        }
        budget.reserve(bytes + 96, "aliases")?;
        if aliases
            .insert(source.to_owned(), canonical.to_owned())
            .is_some()
        {
            return Err(invalid(format!("duplicate alias {source:?}")));
        }
    }
    Ok(aliases)
}

fn looks_like_flag(value: &str) -> bool {
    value
        .strip_prefix('-')
        .and_then(|rest| rest.as_bytes().first())
        .is_some_and(|byte| byte.is_ascii_alphabetic() || *byte == b'-')
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn size(value: &str, option: &str) -> Result<usize, Error> {
    let (digits, scale) = match value.as_bytes().last() {
        Some(b'k' | b'K') => (&value[..value.len() - 1], 1024usize),
        Some(b'm' | b'M') => (&value[..value.len() - 1], 1024usize.pow(2)),
        Some(b'g' | b'G') => (&value[..value.len() - 1], 1024usize.pow(3)),
        _ => (value, 1),
    };
    digits
        .parse::<usize>()
        .ok()
        .and_then(|n| n.checked_mul(scale))
        .filter(|&n| n > 0)
        .ok_or_else(|| invalid(format!("invalid byte size for {option}: {value:?}")))
}

fn default_memory() -> Result<usize, Error> {
    const GIB: u64 = 1024u64.pow(3);
    #[cfg(target_os = "linux")]
    if let Ok(meminfo) = std::fs::read_to_string("/proc/meminfo") {
        let field = |name: &str| {
            meminfo
                .lines()
                .find_map(|line| line.strip_prefix(name))?
                .split_whitespace()
                .next()?
                .parse::<u64>()
                .ok()?
                .checked_mul(1024)
        };
        if let (Some(total), Some(available)) = (field("MemTotal:"), field("MemAvailable:")) {
            let nominal = match total / GIB {
                0..=5 => GIB,
                6..=11 => 3 * GIB,
                12..=23 => 7 * GIB,
                _ => (total / 2).min(64 * GIB),
            };
            let cgroup = cgroup_memory_available();
            return Ok(nominal.min(available / 2).min(cgroup / 2).max(1) as usize);
        }
    }
    Ok(GIB as usize)
}

#[cfg(target_os = "linux")]
fn cgroup_memory_available() -> u64 {
    let root = Path::new("/sys/fs/cgroup");
    let mut current = std::fs::read_to_string("/proc/self/cgroup")
        .ok()
        .and_then(|groups| {
            groups.lines().find_map(|line| {
                line.strip_prefix("0::/")
                    .filter(|path| {
                        Path::new(path)
                            .components()
                            .all(|part| matches!(part, std::path::Component::Normal(_)))
                    })
                    .map(|path| root.join(path))
            })
        })
        .unwrap_or_else(|| root.to_path_buf());
    let read = |path: &Path, name: &str| -> Option<u64> {
        std::fs::read_to_string(path.join(name))
            .ok()?
            .trim()
            .parse()
            .ok()
    };
    let mut remaining = u64::MAX;
    loop {
        if let Some((cap, used)) =
            read(&current, "memory.max").zip(read(&current, "memory.current"))
        {
            remaining = remaining.min(cap.saturating_sub(used));
        }
        if current == root || !current.pop() {
            break;
        }
    }
    remaining
}

fn charge(remaining: &mut usize, record: &Record) -> Result<(), Error> {
    // Account approximately for the owned payload, index metadata, and vector slack.
    let estimate = 2 * std::mem::size_of::<Record>()
        + 96
        + record.payload.capacity()
        + record.contig.capacity();
    *remaining = remaining.checked_sub(estimate).ok_or_else(|| {
        invalid("input exceeds managed memory budget; use sorted input or raise --memory-limit")
    })?;
    Ok(())
}

fn records(reader: Reader) -> impl Iterator<Item = Result<Record, Error>> {
    reader.filter_map(|entry| match entry {
        Ok(Entry::Record(record)) => Some(Ok(record)),
        Ok(Entry::Header(_)) => None,
        Err(error) => Some(Err(error)),
    })
}

fn check_stdin<'a>(paths: impl IntoIterator<Item = &'a str>) -> Result<(), Error> {
    if paths
        .into_iter()
        .filter(|path| matches!(*path, "-" | "stdin"))
        .count()
        > 1
    {
        return Err(invalid("stdin can be used for only one input"));
    }
    Ok(())
}

fn bed(out: Output<'_>, contig: &str, interval: Interval) -> Result<(), Error> {
    writeln!(out, "{contig}\t{}\t{}", interval.start(), interval.end())?;
    Ok(())
}

fn parse_region(value: &str) -> Result<(&str, Interval), Error> {
    let (contig, coordinates) = value
        .rsplit_once(':')
        .ok_or_else(|| invalid("region must be CONTIG:START-END"))?;
    let (start, end) = coordinates
        .split_once('-')
        .ok_or_else(|| invalid("region must be CONTIG:START-END"))?;
    if contig.is_empty() {
        return Err(invalid("empty region contig"));
    }
    Ok((
        contig,
        Interval::new(
            start.parse().map_err(|_| invalid("invalid region start"))?,
            end.parse().map_err(|_| invalid("invalid region end"))?,
        )?,
    ))
}

fn json_string(value: &str) -> String {
    use std::fmt::Write;
    let mut text = String::from("\"");
    for c in value.chars() {
        match c {
            '"' => text.push_str("\\\""),
            '\\' => text.push_str("\\\\"),
            '\0'..='\x1f' => write!(text, "\\u{:04x}", c as u32).unwrap(),
            _ => text.push(c),
        }
    }
    text.push('"');
    text
}

pub fn run(
    mut raw: impl Iterator<Item = String>,
    backend: Backend,
    out: Output<'_>,
) -> Result<(), Error> {
    let Some(command) = raw.next() else {
        write!(out, "{HELP}")?;
        return Ok(());
    };
    match command.as_str() {
        "--version" | "-V" => {
            if raw.next().is_some() {
                return Err(invalid("--version accepts no arguments"));
            }
            writeln!(out, "kira-intervals {}", env!("CARGO_PKG_VERSION"))?;
            return Ok(());
        }
        "--help" | "-h" => {
            write!(out, "{HELP}")?;
            return Ok(());
        }
        _ => {}
    }
    let schema = schema(&command).ok_or_else(|| invalid(format!("unknown command {command:?}")))?;
    let raw: Vec<_> = raw.collect();
    if raw.as_slice() == ["--help"] || raw.as_slice() == ["-h"] {
        writeln!(
            out,
            "Usage: kira-intervals {command} [OPTIONS]\nValue options: {} {}\nSwitches: {}\nShared: --format --variant-overlap --columns --aliases --assembly --memory-limit --buffer-size --threads --stats --stats-json --stats-file --quiet --verbose --gzip --bgzf",
            schema.values, schema.lists, schema.switches
        )?;
        return Ok(());
    }
    let args = Args::parse(&schema, raw)?;
    let start = std::time::Instant::now();
    args.one_of(&["--stats-json", "--stats"])?;
    let diagnostics = !args.has("--quiet")
        && (args.has("--stats")
            || args.has("--stats-json")
            || args.has("--verbose")
            || std::env::var("KIRA_STATS").is_ok_and(|value| value == "1"));
    let stats_path = args.get("--stats-file").map(Path::new);
    if let Some(path) = stats_path
        && (path.try_exists()?
            || ["--output", "-fo"]
                .iter()
                .filter_map(|key| args.get(key))
                .any(|p| Path::new(p) == path))
    {
        return Err(invalid(
            "--stats-file requires a new path separate from command output",
        ));
    }
    let result = (|| -> Result<(), Error> {
        if matches!(command.as_str(), "coverage" | "genomecov" | "multicov")
            && args.has("--tmp-dir")
            && !matches!(
                args.get("--fragment-order"),
                Some("external" | "coordinate")
            )
        {
            return Err(invalid(
                "--tmp-dir requires external or coordinate fragment grouping",
            ));
        }
        args.one_of(&["--gzip", "--bgzf"])?;
        if args.has("--bgzf") {
            #[cfg(feature = "compression")]
            {
                if args.has("-fo") || matches!(command.as_str(), "index" | "bedtobam") {
                    return Err(invalid("--bgzf is for text stdout only"));
                }
                let mut encoder = tracks_io::Bgzf::new(&mut *out);
                execute(&command, &args, backend, &mut encoder)?;
                encoder.finish()?;
            }
            #[cfg(not(feature = "compression"))]
            return Err(invalid("--bgzf requires compression support"));
        } else if args.has("--gzip") {
            #[cfg(feature = "compression")]
            {
                if args.has("-fo") || command == "index" || command == "bedtobam" {
                    return Err(invalid(
                        "--gzip applies only to text output written to stdout",
                    ));
                }
                let mut encoder =
                    flate2::write::GzEncoder::new(&mut *out, flate2::Compression::default());
                execute(&command, &args, backend, &mut encoder)?;
                encoder.finish()?;
            }
            #[cfg(not(feature = "compression"))]
            return Err(invalid("--gzip requires the compression feature"));
        } else {
            execute(&command, &args, backend, out)?
        };
        out.flush()?;
        Ok(())
    })();
    if diagnostics || stats_path.is_some() {
        let usage = args.memory().usage();
        let [index, active, scratch] = usage.peaks;
        let elapsed = start.elapsed().as_secs_f64() * 1000.;
        let spill = args.spill_bytes.load(std::sync::atomic::Ordering::Relaxed);
        let workers = parallel::workers_created();
        let limit = usage.limit;
        let peak = usage.peak;
        if args.has("--stats-json") || stats_path.is_some() {
            let seed = args
                .resolved_seed
                .get()
                .map_or("null".to_string(), u64::to_string);
            let error = result
                .as_ref()
                .err()
                .map_or("null".to_string(), |e| json_string(&e.to_string()));
            let policies = [
                "--assignment",
                "--unit",
                "--multimapping",
                "--variant-overlap",
                "--fragment-scope",
                "--algorithm",
                "--alignment-backend",
                "--annotation-profile",
            ]
            .iter()
            .filter_map(|key| {
                args.get(key)
                    .map(|v| format!(r#""{}":{}"#, &key[2..], json_string(v)))
            })
            .collect::<Vec<_>>()
            .join(",");

            let times = args
                .batch_times
                .get()
                .map_or_else(String::new, |(open, query)| {
                    format!(r#","index_open_ms":{open:.6},"batch_query_ms":{query:.6}"#)
                });
            let json = format!(
                r#"{{"schema_version":1,"version":"{}","command":"{command}","success":{},"simd":"{backend}","threads":{},"workers_created":{workers},"elapsed_ms":{elapsed:.6},"memory_limit_bytes":{limit},"memory_peak_reserved_bytes":{peak},"memory_index_bytes":{index},"memory_active_bytes":{active},"memory_scratch_bytes":{scratch},"spill_bytes":{spill},"seed":{seed},"error":{error},"requested_policies":{{{policies}}}{times}}}"#,
                env!("CARGO_PKG_VERSION"),
                result.is_ok(),
                args.threads
            );
            if diagnostics && args.has("--stats-json") {
                eprintln!("{json}");
            }
            if let Some(path) = stats_path {
                let parent = path
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .unwrap_or_else(|| Path::new("."));
                let mut file = tempfile::NamedTempFile::new_in(parent)?;
                writeln!(file, "{json}")?;
                file.persist_noclobber(path).map_err(|e| e.error)?;
            }
        }
        if diagnostics && !args.has("--stats-json") {
            let times = args
                .batch_times
                .get()
                .map_or_else(String::new, |(open, query)| {
                    format!(" index_open_ms={open:.6} batch_query_ms={query:.6}")
                });
            eprintln!(
                "command={command} simd={backend} elapsed_ms={elapsed:.3} memory_limit_bytes={limit} memory_peak_reserved_bytes={peak} memory_index_bytes={index} memory_active_bytes={active} memory_scratch_bytes={scratch} spill_bytes={spill} workers_created={workers}{times}"
            );
        }
    }
    result
}

fn execute(command: &str, args: &Args, backend: Backend, out: Output<'_>) -> Result<(), Error> {
    match command {
        "table" => table::run(args, out),
        "fetch" => tracks_io::fetch(args, out),
        #[cfg(feature = "bigwig")]
        "signal" => signal::run(args, out),
        #[cfg(not(feature = "bigwig"))]
        "signal" => Err(invalid("signal requires the bigwig feature")),
        "pairtopair" => features::pairs(args, out),
        "transcripts" => features::transcripts(args, out),
        "intersect" | "explain" => intersect::run(
            args,
            backend,
            command == "explain" || args.has("--explain"),
            out,
        ),
        "slop" | "flank" | "shift" | "makewindows" | "random" | "shuffle" | "sample" => {
            transforms::run(command, args, out)
        }
        "batch" | "groupby" | "expand" => native::run(command, args, out),
        "getfasta" | "maskfasta" | "nuc" => sequence::run(command, args, out),
        #[cfg(feature = "alignment")]
        "bamtobed" => alignment::bamtobed(args, out),
        #[cfg(feature = "alignment")]
        "multicov" => alignment::multicov(args, out),
        #[cfg(feature = "alignment")]
        "bedtobam" => alignment::bedtobam(args, out),
        #[cfg(not(feature = "alignment"))]
        "bamtobed" | "bedtobam" | "multicov" => {
            Err(invalid(format!("{command} requires the alignment feature")))
        }
        "sort" => sort::run(args, out),
        "index" => {
            args.one_of(&["--compact", "--sectioned"])?;
            let input = args.input()?;
            let output = args.require("--output")?;
            if Path::new(input) == Path::new(output)
                || std::fs::canonicalize(input)
                    .ok()
                    .zip(std::fs::canonicalize(output).ok())
                    .is_some_and(|(a, b)| a == b)
            {
                return Err(invalid("index output must differ from input"));
            }
            let page_bytes = args
                .get("--section-page-bytes")
                .map(|text| {
                    if !args.has("--sectioned") {
                        return Err(invalid("--section-page-bytes requires --sectioned"));
                    }
                    text.parse::<usize>()
                        .ok()
                        .filter(|&n| n > 0)
                        .ok_or_else(|| {
                            invalid("--section-page-bytes requires a positive byte count")
                        })
                })
                .transpose()?;
            let numeric = args
                .get("--numeric-column")
                .map(|s| {
                    s.parse::<usize>()
                        .ok()
                        .and_then(|n| n.checked_sub(1))
                        .ok_or_else(|| invalid("--numeric-column requires a positive column"))
                })
                .transpose()?;
            if (args.has("-split") || numeric.is_some())
                && (args.has("--compact") || args.has("--sectioned"))
            {
                return Err(invalid(
                    "cached projections require a non-compact KINT build",
                ));
            }
            if args.has("-sorted") || args.has("--algorithm") || args.has("--tmp-dir") {
                return native::bounded_index(args, input, output, page_bytes, numeric);
            }
            let (records, format, fingerprint) = native::index_input(args, input)?;
            let mut builder = IndexBuilder::new()
                .with_source(input)
                .with_geometry(args.has("-split"), numeric)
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
            if let Some(bytes) = page_bytes {
                builder.build_paged(output, &records, bytes)
            } else if args.has("--sectioned") {
                builder.build_sectioned(output, &records)
            } else {
                builder.build(output, &records)
            }
        }
        "query" | "inspect" => {
            if args.has("--sectioned") {
                return sectioned::read(command, args, out);
            }
            let index =
                PersistentIndex::open_with_limit(args.require("--index")?, args.budget.remaining)?;
            let _index = args.index_memory(&index)?;
            args.budget
                .after_index(&index, args.references.has_aliases())?;
            if command == "inspect" {
                reference::check_index(args, &index, true)?;
                if let Some(source) = args.get("--verify-source") {
                    index.verify_source(std::fs::File::open(source)?)?;
                }
                reference::describe(&index, out)?;
                schema::describe(&index, out)?;
                if let Some(fp) = index.source_fingerprint() {
                    writeln!(
                        out,
                        "source_bytes\t{}\nsource_crc32\t{:08x}",
                        fp.bytes, fp.crc32
                    )?;
                }
                writeln!(
                    out,
                    "records\t{}\nassembly\t{}\nsource\t{}",
                    index.record_count(),
                    index.assembly(),
                    index.source()
                )?;
            } else {
                let _aliases = args.memory().reserve(
                    Class::Index,
                    if args.references.has_aliases() {
                        index.contig_count().saturating_mul(80)
                    } else {
                        0
                    },
                )?;
                let keys = IndexKeys::new(args, &index)?;
                let (contig, region) = parse_region(args.require("--region")?)?;
                for hit in index.query(keys.lookup(args.references.canonical(contig)), region) {
                    if args.has("--bed") {
                        bed(out, args.references.canonical(hit.contig), hit.interval)?;
                    } else {
                        writeln!(out, "{}", hit.payload)?;
                    }
                }
            }
            Ok(())
        }
        "validate" | "stats" | "convert" => {
            if (args.has("--verify-reference") || args.has("--identity-report"))
                && !args.has("--check-ref")
            {
                return Err(invalid(
                    "--verify-reference and --identity-report require --check-ref",
                ));
            }

            let input = args.input()?;
            let bedpe = args.get("--format").map_or_else(
                || {
                    let path = input.to_ascii_lowercase();
                    [".bedpe", ".bedpe.gz", ".bedpe.bgz", ".bedpe.bgzf"]
                        .iter()
                        .any(|suffix| path.ends_with(suffix))
                },
                |format| format == "bedpe",
            );
            check_stdin(
                std::iter::once(input)
                    .chain(args.get("-g"))
                    .chain(args.get("--check-ref")),
            )?;
            let sizes = args
                .get("-g")
                .map(|path| transforms::genome(args, path))
                .transpose()?;
            let remaining = args
                .budget
                .after_genome(sizes.as_deref().unwrap_or_default())?
                .remaining;
            let _sizes = args.retained(remaining)?;
            let known = sizes.map(|sizes| {
                sizes
                    .into_iter()
                    .map(|(name, _)| name)
                    .collect::<BTreeSet<_>>()
            });
            if bedpe && args.has("--check-ref") {
                return Err(invalid("--check-ref requires VCF input"));
            }
            if bedpe && args.has("--breakends") {
                return Err(invalid("--breakends requires VCF input"));
            }
            if bedpe && args.has("--strict") {
                return Err(invalid("--strict requires VCF input"));
            }
            if bedpe {
                return native::bedpe(command, args, out);
            }
            if args.has("--ends") {
                return Err(invalid("--ends is for BEDPE input"));
            }
            let (reader, format) = args.reader(input, "--format")?;
            if args.has("--strict") && format != Format::Vcf {
                return Err(invalid("--strict requires VCF input"));
            }
            let reader = reader
                .with_strict_vcf(args.has("--strict"))
                .with_reference_bounds(command == "validate");
            let mut reference = args
                .get("--check-ref")
                .map(|path| {
                    if format != Format::Vcf {
                        return Err(invalid("--check-ref requires VCF input"));
                    }
                    sequence::VariantReference::open(args, path)
                })
                .transpose()?;
            let mut breakends = args
                .get("--breakends")
                .map(|mode| variants_validate::Breakends::new(mode, format, known.as_ref(), args))
                .transpose()?;
            let to = args.get("--to").unwrap_or("bed");
            if command == "convert" && to != "bed" {
                return Err(invalid("convert supports only --to bed"));
            }
            let mut count = 0u128;
            let mut bases = 0u128;
            reader.visit_views(|entry| {
                if let Some(validation) = &mut breakends {
                    validation.visit(&entry)?;
                }
                let EntryView::Record(record) = entry else {
                    return Ok(());
                };
                if command == "validate" {
                    if known
                        .as_ref()
                        .is_some_and(|names| !names.contains(record.contig))
                    {
                        return Err(invalid(format!(
                            "unknown genome contig {:?}",
                            record.contig
                        )));
                    }
                    // The reader checks full and projected bounds, including circular GFF3.
                    if let Some(reference) = &mut reference {
                        reference.check(record)?;
                    }
                }
                if command == "convert" {
                    if args.has("-split") {
                        for part in kira_intervals::formats::split_geometry(
                            record.interval,
                            record.payload,
                            format,
                        )? {
                            bed(out, record.contig, part)?;
                        }
                    } else {
                        bed(out, record.contig, record.interval)?;
                    }
                }
                count += 1;
                bases += u128::from(record.interval.len());
                Ok(())
            })?;
            if let Some(validation) = breakends {
                validation.finish()?;
            }
            if args.has("--identity-report") {
                let manifest = if args.has("--verify-reference") {
                    "verified"
                } else {
                    "unchecked"
                };
                writeln!(
                    out,
                    "reference_manifest_crc32\t{manifest}\nref_records_matched\t{count}\nreference_bases_checked\tREF-only"
                )?;
            }
            if command == "stats" {
                writeln!(out, "records\t{count}\nspan_bases\t{bases}")?;
            }
            Ok(())
        }
        _ => operations::run(command, args, out),
    }
}
