//! Indexed track queries and adapters for HTS and UCSC command-line readers.
//! No shell interpretation. A failed reader must never look like an empty track.
use super::*;
use std::{
    io::{self, BufReader},
    process::{Child, ChildStdout, Command, Stdio},
};

#[cfg(feature = "alignment")]
mod indexed;

struct Pipe {
    process: Child,
    stream: ChildStdout,
    tool: &'static str,
    done: bool,
}

impl Read for Pipe {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if self.done || dst.is_empty() {
            return Ok(0);
        }
        let n = self.stream.read(dst)?;
        if n == 0 {
            let status = self.process.wait()?;
            self.done = true;
            if !status.success() {
                return Err(io::Error::other(format!(
                    "{} exited with {status}",
                    self.tool
                )));
            }
        }
        Ok(n)
    }
}
impl Drop for Pipe {
    fn drop(&mut self) {
        if !self.done {
            let _ = self.process.kill();
            let _ = self.process.wait();
        }
    }
}

fn spawn(tool: &'static str, options: &[String], buffer: usize) -> Result<Box<dyn BufRead>, Error> {
    let mut process = Command::new(tool)
        .args(options)
        .stdout(Stdio::piped())
        .spawn()
        .map_err(|e| invalid(format!("cannot start {tool}: {e}")))?;
    let stream = process.stdout.take().expect("piped stdout");
    Ok(Box::new(BufReader::with_capacity(
        buffer,
        Pipe {
            process,
            stream,
            tool,
            done: false,
        },
    )))
}

pub(super) fn kind(path: &str, explicit: Option<&str>) -> String {
    explicit
        .unwrap_or_else(|| path.rsplit('.').next().unwrap_or(""))
        .to_ascii_lowercase()
}

pub(super) fn decoded_format(kind: &str) -> Option<Format> {
    match kind {
        "bam" | "cram" => Some(Format::Sam),
        "bcf" => Some(Format::Vcf),
        "bw" | "bigwig" => Some(Format::BedGraph),
        "bb" | "bigbed" => Some(Format::Bed),
        _ => None,
    }
}

type Converted = (Box<dyn BufRead>, Format);

pub(super) fn converted(
    path: &str,
    explicit: Option<&str>,
    args: &Args,
) -> Result<Option<Converted>, Error> {
    let extension = kind(path, explicit);
    if decoded_format(&extension).is_none() {
        return Ok(None);
    }
    reader(path, &extension, args, None, true).map(Some)
}

fn reader(
    path: &str,
    kind: &str,
    args: &Args,
    region: Option<(&str, u64, u64)>,
    header: bool,
) -> Result<Converted, Error> {
    let path = if matches!(path, "-" | "stdin") {
        if region.is_some() {
            return Err(invalid("indexed access requires a local file"));
        }
        "-".to_owned()
    } else {
        Path::new(path)
            .canonicalize()?
            .into_os_string()
            .into_string()
            .map_err(|_| invalid("invalid track path"))?
    };
    let mut opts = Vec::<String>::new();
    let location = region.map(|(name, start, end)| format!("{name}:{}-{end}", start + 1));
    let (tool, format) = match kind {
        "bam" | "cram" => {
            opts.extend(["view".into(), "--no-PG".into()]);
            if header {
                opts.push("-h".into());
            }
            if let Some(reference) = args.get("--reference") {
                opts.extend(["-T".into(), reference.into()]);
            }
            opts.push(path);
            opts.extend(location);
            ("samtools", Format::Sam)
        }
        "bcf" => {
            opts.extend(["view".into(), "--no-version".into(), "-Ov".into()]);
            if !header {
                opts.push("-H".into());
            }
            if let Some(r) = location {
                opts.extend(["-r".into(), r]);
            }
            opts.push(path);
            ("bcftools", Format::Vcf)
        }
        "bb" | "bigbed" | "bw" | "bigwig" => {
            if let Some((name, start, end)) = region {
                opts.extend([
                    format!("-chrom={name}"),
                    format!("-start={start}"),
                    format!("-end={end}"),
                ]);
            }
            opts.extend([path, "stdout".into()]);
            if matches!(kind, "bb" | "bigbed") {
                ("bigBedToBed", Format::Bed)
            } else {
                ("bigWigToBedGraph", Format::BedGraph)
            }
        }
        _ => {
            if header {
                opts.push("-h".into());
            }
            opts.extend([
                path,
                location.ok_or_else(|| invalid("Tabix needs a region"))?,
            ]);
            ("tabix", Format::Tsv)
        }
    };
    Ok((spawn(tool, &opts, args.buffer()?)?, format))
}

type Regions = BTreeMap<String, Vec<Interval>>;

fn validate_region(name: &str, start: u64, end: u64) -> Result<Interval, Error> {
    if name.is_empty()
        || name.starts_with('-')
        || name.contains([',', '{', '}', ':'])
        || name.chars().any(char::is_whitespace)
    {
        return Err(invalid("ambiguous indexed region name"));
    }
    if start >= end || end > i64::MAX as u64 {
        return Err(invalid("expected a nonempty bounded region"));
    }
    Interval::new(start, end)
}

fn read_regions(args: &Args) -> Result<Regions, Error> {
    args.one_of(&["--region", "--regions"])?;
    let coordinates = args.require("--coordinates")?;
    let mut grouped = Regions::new();
    if let Some(path) = args.get("--regions") {
        if coordinates != "bed" {
            return Err(invalid("--regions requires --coordinates bed"));
        }
        check_stdin([args.require("-i")?, path])?;
        let mut capacity = args.budget.remaining;
        let input = IntervalReader::new(open_text(path, args.buffer()?)?, Format::Bed)?
            .with_max_line(
                args.budget
                    .remaining
                    .min(kira_intervals::formats::DEFAULT_MAX_LINE),
            );
        for row in records(input) {
            let row = row?;
            let span = validate_region(&row.contig, row.interval.start(), row.interval.end())?;
            capacity = capacity
                .checked_sub(size_of::<Interval>() * 2 + row.contig.len() + 96)
                .ok_or_else(|| invalid("region list exceeds --memory-limit"))?;
            grouped.entry(row.contig).or_default().push(span);
        }
        for spans in grouped.values_mut() {
            let mut count = 0;
            spans.sort_unstable();
            for index in 0..spans.len() {
                let current = spans[index];
                if count != 0 && current.start() <= spans[count - 1].end() {
                    let last = spans[count - 1];
                    spans[count - 1] = Interval::new(last.start(), last.end().max(current.end()))?;
                } else {
                    spans[count] = current;
                    count += 1;
                }
            }
            spans.truncate(count);
        }
    } else {
        let (name, span) = parse_region(args.require("--region")?)?;
        let start = match coordinates {
            "bed" => span.start(),
            "hts" => span
                .start()
                .checked_sub(1)
                .ok_or_else(|| invalid("HTS positions start at one"))?,
            _ => return Err(invalid("--coordinates must be bed or hts")),
        };
        grouped.insert(
            name.to_owned(),
            vec![validate_region(name, start, span.end())?],
        );
    }
    if grouped.is_empty() {
        return Err(invalid("region list contains no nonempty intervals"));
    }
    Ok(grouped)
}

pub(super) fn fetch(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let path = args.require("-i")?;
    if matches!(path, "-" | "stdin") {
        return Err(invalid("indexed access requires a local file"));
    }
    let backend = args.get("--fetch-backend").unwrap_or("auto");
    if !matches!(backend, "auto" | "native" | "external") {
        return Err(invalid(
            "expected --fetch-backend auto, native, or external",
        ));
    }
    let inferred_vcf = Format::infer(path).is_ok_and(|format| format == Format::Vcf);
    let mut kind = kind(path, args.get("--format"));
    if args.get("--format").is_none() && inferred_vcf {
        kind = "vcf".into();
    }
    let variant = matches!(kind.as_str(), "vcf" | "bcf");
    let alignment = matches!(kind.as_str(), "bam" | "cram");
    if args.has("--reference") && !alignment {
        return Err(invalid("--reference requires alignment input"));
    }
    if args.has("--project") && !variant {
        return Err(invalid("--project requires indexed VCF or BCF input"));
    }
    if args.has("--project") && args.has("-header") {
        return Err(invalid("--project and -header cannot be combined"));
    }
    let regions = read_regions(args)?;
    let batch = args.has("--regions");
    let explicit_native = backend == "native";
    if explicit_native || (backend == "auto" && (batch || args.has("--project"))) {
        #[cfg(feature = "alignment")]
        if alignment || variant {
            return indexed::fetch(args, path, &kind, &regions, out);
        }
        if explicit_native {
            return Err(invalid(
                "native indexed fetch requires BAM, CRAM, VCF, or BCF and the alignment feature",
            ));
        }
    }
    if batch || args.has("--project") {
        return external_regions(args, path, &kind, &regions, out);
    }
    let (name, spans) = regions
        .first_key_value()
        .expect("validated nonempty regions");
    let span = spans[0];
    let (mut source, _) = reader(
        path,
        &kind,
        args,
        Some((name, span.start(), span.end())),
        args.has("-header"),
    )?;
    io::copy(&mut source, out)?;
    Ok(())
}

fn external_regions(
    args: &Args,
    path: &str,
    kind: &str,
    regions: &Regions,
    out: Output<'_>,
) -> Result<(), Error> {
    let path = Path::new(path).canonicalize()?;
    let path = path
        .to_str()
        .ok_or_else(|| invalid("invalid track path"))?
        .to_owned();
    let mut list = tempfile::Builder::new().suffix(".bed").tempfile()?;
    for (name, spans) in regions {
        for span in spans {
            bed(list.as_file_mut(), name, *span)?;
        }
    }
    list.as_file_mut().flush()?;
    let list_path = list
        .path()
        .to_str()
        .ok_or_else(|| invalid("invalid temporary region path"))?
        .to_owned();
    let header = args.has("-header");
    let project = args.has("--project");
    let mut options = Vec::<String>::new();
    let tool = match kind {
        "bam" | "cram" => {
            options.extend([
                "view".into(),
                "--no-PG".into(),
                "-M".into(),
                "-L".into(),
                list_path,
            ]);
            if let Some(reference) = args.get("--reference") {
                options.extend(["-T".into(), reference.into()]);
            }
            if header {
                options.push("-h".into());
            }
            options.push(path);
            "samtools"
        }
        "vcf" | "bcf" => {
            options.extend([
                "view".into(),
                "--no-version".into(),
                "-Ov".into(),
                "-R".into(),
                list_path,
                path,
            ]);
            if !header && !project {
                options.push("-H".into());
            }
            "bcftools"
        }
        "bb" | "bigbed" | "bw" | "bigwig" => {
            return Err(invalid("batch fetch requires an indexed HTS track"));
        }
        _ => {
            options.extend(["-R".into(), list_path, path]);
            if header {
                options.push("-h".into());
            }
            "tabix"
        }
    };
    let mut source = spawn(tool, &options, args.buffer()?)?;
    if project {
        args.configured_reader(source, Format::Vcf)?
            .visit_views(|entry| match entry {
                EntryView::Record(row) => bed(out, row.contig, row.interval),
                EntryView::Header(_) => Ok(()),
            })
    } else {
        io::copy(&mut source, out)?;
        Ok(())
    }
}

#[cfg(feature = "compression")]
pub(super) struct Bgzf<'a> {
    dest: Output<'a>,
    raw: Vec<u8>,
}

#[cfg(feature = "compression")]
impl<'a> Bgzf<'a> {
    const CHUNK: usize = 60 * 1024;
    pub(super) fn new(dest: Output<'a>) -> Self {
        Self {
            dest,
            raw: Vec::with_capacity(Self::CHUNK),
        }
    }
    fn block(&mut self) -> io::Result<()> {
        if self.raw.is_empty() {
            return Ok(());
        }
        let mut zip =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
        zip.write_all(&self.raw)?;
        let compressed = zip.finish()?;
        let size = u16::try_from(25 + compressed.len())
            .map_err(|_| io::Error::other("BGZF member too large"))?;
        self.dest
            .write_all(&[31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0])?;
        self.dest.write_all(&size.to_le_bytes())?;
        self.dest.write_all(&compressed)?;
        self.dest
            .write_all(&crc32fast::hash(&self.raw).to_le_bytes())?;
        self.dest
            .write_all(&(self.raw.len() as u32).to_le_bytes())?;
        self.raw.clear();
        Ok(())
    }
    pub(super) fn finish(mut self) -> io::Result<()> {
        self.block()?;
        self.dest.write_all(&[
            31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0,
            0, 0,
        ])
    }
}
#[cfg(feature = "compression")]
impl Write for Bgzf<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.raw.len() == Self::CHUNK {
            self.block()?;
        }
        let n = buf.len().min(Self::CHUNK - self.raw.len());
        self.raw.extend_from_slice(&buf[..n]);
        Ok(n)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.block()?;
        self.dest.flush()
    }
}
