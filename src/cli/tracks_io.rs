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

use kira_intervals::formats::VariantOverlap;

fn variant_requires_scan(version: &str) -> bool {
    version
        .strip_prefix("VCFv4.")
        .and_then(|minor| minor.parse::<u32>().ok())
        .is_some_and(|minor| minor >= 5)
}

fn overlap_any(spans: &[Interval], extent: Interval) -> bool {
    spans
        .get(spans.partition_point(|span| span.end() <= extent.start()))
        .is_some_and(|span| span.intersection(extent).is_some())
}

fn write_projected_variant(
    out: Output<'_>,
    names: &kira_intervals::reference::ReferenceDictionary,
    line: &str,
    mode: VariantOverlap,
    version: Option<&str>,
) -> Result<(), Error> {
    let row = kira_intervals::formats::project_vcf(line, mode, version)?;
    bed(out, names.canonical(row.contig), row.interval)
}

type Regions = BTreeMap<String, Vec<Interval>>;

fn resolve_regions<'a>(
    args: &Args,
    regions: &Regions,
    source_names: impl IntoIterator<Item = (&'a str, Option<u64>)>,
) -> Result<(Regions, Reservation), Error> {
    let mut names = HashMap::new();
    let mut metadata = args.memory().empty(Class::Index);
    for (name, length) in source_names {
        let key = args.references.canonical(name);
        metadata.grow(96)?;
        if names.insert(key, (name, length)).is_some() {
            return Err(invalid(format!("ambiguous indexed reference {key:?}")));
        }
    }
    let mut resolved = Regions::new();
    let mut held = args.memory().empty(Class::Active);
    for (name, spans) in regions {
        let key = args.references.canonical(name);
        let (source, length) = if names.is_empty() {
            (name.as_str(), None)
        } else {
            names
                .get(key)
                .copied()
                .ok_or_else(|| invalid(format!("unknown indexed reference {name:?}")))?
        };
        if !resolved.contains_key(source) {
            held.grow(704 + source.len())?;
        }
        held.grow(spans.len().saturating_mul(2 * size_of::<Interval>()))?;
        let target = resolved.entry(source.to_owned()).or_default();
        for &span in spans {
            validate_region(source, span.start(), span.end())?;
            if length.is_some_and(|limit| span.end() > limit) {
                return Err(invalid(format!(
                    "indexed region exceeds reference length for {source:?}"
                )));
            }
            target.push(span);
        }
    }
    merge_regions(&mut resolved);
    Ok((resolved, held))
}

fn merge_regions(regions: &mut Regions) {
    for spans in regions.values_mut() {
        let mut count = 0;
        spans.sort_unstable();
        for index in 0..spans.len() {
            let current = spans[index];
            if count != 0 && current.start() <= spans[count - 1].end() {
                let last = spans[count - 1];
                spans[count - 1] = Interval::new(last.start(), last.end().max(current.end()))
                    .expect("merged valid regions");
            } else {
                spans[count] = current;
                count += 1;
            }
        }
        spans.truncate(count);
    }
}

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

fn read_regions(args: &Args) -> Result<(Regions, Reservation), Error> {
    args.one_of(&["--region", "--regions"])?;
    let coordinates = args.require("--coordinates")?;
    let mut grouped = Regions::new();
    let mut held = args.memory().empty(Class::Active);
    if let Some(path) = args.get("--regions") {
        if coordinates != "bed" {
            return Err(invalid("--regions requires --coordinates bed"));
        }
        check_stdin([args.require("-i")?, path])?;
        let input = IntervalReader::new(open_text(path, args.buffer()?)?, Format::Bed)?
            .with_max_line(
                args.budget
                    .remaining
                    .min(kira_intervals::formats::DEFAULT_MAX_LINE),
            );
        for row in records(input) {
            let row = row?;
            let span = validate_region(&row.contig, row.interval.start(), row.interval.end())?;
            if !grouped.contains_key(&row.contig) {
                held.grow(704 + row.contig.len())?;
            }
            held.grow(size_of::<Interval>() * 2)?;
            grouped.entry(row.contig).or_default().push(span);
        }
        merge_regions(&mut grouped);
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
        held.grow(704 + name.len() + size_of::<Interval>())?;
        grouped.insert(
            name.to_owned(),
            vec![validate_region(name, start, span.end())?],
        );
    }
    if grouped.is_empty() {
        return Err(invalid("region list contains no nonempty intervals"));
    }
    Ok((grouped, held))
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
    args.one_of(&["--variant-index", "--build-variant-index"])?;
    let variant_index = args.has("--variant-index") || args.has("--build-variant-index");
    if variant_index && (!variant || backend == "external") {
        return Err(invalid(
            "variant extent indexes require the native VCF or BCF backend",
        ));
    }
    #[cfg(not(feature = "alignment"))]
    if variant_index {
        return Err(invalid(
            "variant extent indexes require the alignment feature",
        ));
    }
    #[cfg(feature = "alignment")]
    if let Some(target) = args.get("--build-variant-index") {
        if [
            "--region",
            "--regions",
            "--coordinates",
            "--project",
            "-header",
        ]
        .iter()
        .any(|key| args.has(key))
        {
            return Err(invalid(
                "building a variant extent index does not take query or output options",
            ));
        }
        return indexed::build_variant_index(args, path, &kind, target);
    }
    let (regions, _held) = read_regions(args)?;
    let batch = args.has("--regions");
    let explicit_native = backend == "native";
    if explicit_native || (backend == "auto" && (batch || args.has("--project") || variant_index)) {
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
    let ((regions, _resolved), scan) = if variant || alignment {
        external_metadata(args, path, &kind, &regions)?
    } else {
        if args.references.has_aliases() || args.has("--assembly") {
            return Err(invalid(
                "indexed reference validation requires an HTS source dictionary",
            ));
        }
        ((regions, args.memory().empty(Class::Active)), false)
    };
    if scan {
        return scan_external_variants(args, path, &kind, &regions, out);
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

fn external_vcf_text(args: &Args, path: &str) -> Result<Box<dyn BufRead>, Error> {
    #[cfg(not(feature = "compression"))]
    if [".gz", ".bgz", ".bgzf"]
        .iter()
        .any(|suffix| path.ends_with(suffix))
    {
        let path = Path::new(path).canonicalize()?;
        let path = path
            .to_str()
            .ok_or_else(|| invalid("invalid indexed track path"))?;
        let options = ["-d", "-c", path].map(str::to_owned);
        return spawn("bgzip", &options, args.buffer()?);
    }
    open_text(path, args.buffer()?)
}

fn external_metadata(
    args: &Args,
    path: &str,
    kind: &str,
    regions: &Regions,
) -> Result<((Regions, Reservation), bool), Error> {
    let mut source = if kind == "vcf" {
        external_vcf_text(args, path)?
    } else {
        let path = Path::new(path).canonicalize()?;
        let path = path
            .to_str()
            .ok_or_else(|| invalid("invalid indexed track path"))?;
        if kind == "bcf" {
            let options = ["view", "--no-version", "-h", path].map(str::to_owned);
            spawn("bcftools", &options, args.buffer()?)?
        } else {
            let mut options = ["view", "--no-PG", "-H"].map(str::to_owned).to_vec();
            if let Some(reference) = args.get("--reference") {
                options.extend(["-T".into(), reference.into()]);
            }
            options.push(path.into());
            spawn("samtools", &options, args.buffer()?)?
        }
    };
    let limit = args
        .budget
        .remaining
        .min(kira_intervals::formats::DEFAULT_MAX_LINE);
    let format = decoded_format(kind).unwrap_or(Format::Vcf);
    let mut line = String::new();
    let mut names = Vec::new();
    let mut memory = args.memory().empty(Class::Index);
    let mut scan = false;
    loop {
        use std::io::Read as _;
        line.clear();
        let size = (&mut *source).take(limit as u64 + 1).read_line(&mut line)?;
        if size > limit {
            return Err(invalid("indexed header line exceeds maximum line size"));
        }
        if size == 0 {
            break;
        }
        let line = line.trim_end_matches(['\r', '\n']);
        let contig;
        let fields = if format == Format::Sam {
            line.strip_prefix("@SQ\t").map(|text| {
                let value = |key| text.split('\t').find_map(|field| field.strip_prefix(key));
                (value("SN:"), value("LN:"))
            })
        } else {
            scan |= line
                .strip_prefix("##fileformat=")
                .is_some_and(variant_requires_scan)
                || kira_intervals::reference::vcf_header_fields(line, "INFO")?
                    .is_some_and(|fields| fields.get("ID") == Some(&"SVLEN"));
            contig = kira_intervals::reference::vcf_header_fields(line, "contig")?;
            contig
                .as_ref()
                .map(|fields| (fields.get("ID").copied(), fields.get("length").copied()))
        };
        if let Some((name, length)) = fields {
            let name = name.ok_or_else(|| invalid("indexed header requires a reference name"))?;
            let length = length
                .map(str::parse::<u64>)
                .transpose()
                .map_err(|_| invalid("invalid indexed reference length"))?;
            let mut header_line = line.as_bytes().chain(&b"\n"[..]);
            args.configured_reader(&mut header_line, format)?
                .visit_views(|_| Ok(()))?;
            memory.grow(144 + name.len())?;
            names.push((name.to_owned(), length));
        }
        if kind == "vcf" && line.starts_with("#CHROM") {
            break;
        }
    }
    if kind == "vcf" && names.is_empty() && args.references.has_aliases() {
        let path = Path::new(path).canonicalize()?;
        let path = path
            .to_str()
            .ok_or_else(|| invalid("invalid indexed track path"))?;
        let options = ["-l", path].map(str::to_owned);
        let mut reader = spawn("tabix", &options, args.buffer()?)?;
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                break;
            }
            let name = line.trim_end_matches(['\r', '\n']);
            memory.grow(144 + name.len())?;
            names.push((name.to_owned(), None));
        }
    }
    Ok((
        resolve_regions(
            args,
            regions,
            names.iter().map(|(name, length)| (name.as_str(), *length)),
        )?,
        scan,
    ))
}

fn scan_external_variants(
    args: &Args,
    path: &str,
    kind: &str,
    regions: &Regions,
    out: Output<'_>,
) -> Result<(), Error> {
    let source = if kind == "vcf" {
        external_vcf_text(args, path)?
    } else {
        reader(path, kind, args, None, true)?.0
    };
    let mode = args
        .has("--project")
        .then(|| args.get("--variant-overlap").unwrap_or("record").parse())
        .transpose()?;
    let mut version = None;
    args.configured_reader(source, Format::Vcf)?
        .with_variant_overlap(VariantOverlap::RecordSpan)
        .visit_views(|entry| {
            match entry {
                EntryView::Header(line) => {
                    if let Some(v) = line.strip_prefix("##fileformat=") {
                        version = Some(v.to_owned());
                    }
                    if args.has("-header") {
                        writeln!(out, "{line}")?;
                    }
                }
                EntryView::Record(row) => {
                    let raw_name = row.payload.split('\t').next().unwrap_or_default();
                    if regions
                        .get(raw_name)
                        .is_some_and(|spans| overlap_any(spans, row.interval))
                    {
                        if let Some(mode) = mode {
                            write_projected_variant(
                                out,
                                &args.references,
                                row.payload,
                                mode,
                                version.as_deref(),
                            )?;
                        } else {
                            writeln!(out, "{}", row.payload)?;
                        }
                    }
                }
            }
            Ok(())
        })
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
