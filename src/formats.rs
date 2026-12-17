//! Streaming readers for text interval formats.

pub(crate) mod sam_tags;
mod variant;
#[cfg(feature = "alignment")]
pub use variant::project_variant_record;
pub use variant::{RemoteBreakend, VariantOverlap, vcf_remote_breakend};

use crate::blocks::{Blocks, Projected};
use crate::{Error, Hardware, Interval, Record, Strand};
use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufRead, BufReader},
    path::Path,
    str::FromStr,
    sync::Arc,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Format {
    Bed,
    BedGraph,
    Gff,
    Gtf,
    Vcf,
    Sam,
    Tsv,
}

impl FromStr for Format {
    type Err = Error;
    fn from_str(value: &str) -> Result<Self, Error> {
        match value {
            "bed" => Ok(Self::Bed),
            "bedgraph" => Ok(Self::BedGraph),
            "gff" | "gff3" => Ok(Self::Gff),
            "gtf" => Ok(Self::Gtf),
            "vcf" => Ok(Self::Vcf),
            "sam" => Ok(Self::Sam),
            "tsv" => Ok(Self::Tsv),
            _ => Err(invalid(format!("unsupported interval format {value:?}"))),
        }
    }
}

impl Format {
    pub fn infer(path: &str) -> Result<Self, Error> {
        let lower = path.to_ascii_lowercase();
        let base = [".gz", ".bgz", ".bgzf"]
            .into_iter()
            .find_map(|suffix| lower.strip_suffix(suffix))
            .unwrap_or(&lower);
        match Path::new(base)
            .extension()
            .and_then(|suffix| suffix.to_str())
        {
            Some("bam" | "cram" | "bcf" | "bedpe" | "fasta" | "fa") => Err(invalid(format!(
                "unsupported interval input {path:?}; specify --format for text inputs"
            ))),
            Some("bedgraph" | "bdg") => Ok(Self::BedGraph),
            Some("gtf") => Ok(Self::Gtf),
            Some("gff" | "gff3") => Ok(Self::Gff),
            Some("vcf") => Ok(Self::Vcf),
            Some("sam") => Ok(Self::Sam),
            Some("tsv") => Ok(Self::Tsv),
            _ => Ok(Self::Bed),
        }
    }
}

/// Zero-based source columns for a headerless TSV interval.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct TsvColumns {
    pub contig: usize,
    pub start: usize,
    pub end: usize,
    pub strand: Option<usize>,
}

impl Default for TsvColumns {
    fn default() -> Self {
        Self {
            contig: 0,
            start: 1,
            end: 2,
            strand: None,
        }
    }
}

pub fn open_text(path: &str, buffer_size: usize) -> Result<Box<dyn BufRead>, Error> {
    let source: Box<dyn io::Read> = if matches!(path, "-" | "stdin") {
        Box::new(io::stdin().lock())
    } else {
        Box::new(
            File::open(path)
                .map_err(|error| io::Error::new(error.kind(), format!("{path}: {error}")))?,
        )
    };
    decode_text(source, buffer_size)
}

/// Decode a raw byte stream, including concatenated gzip members.
pub fn decode_text<'a>(
    source: impl io::Read + 'a,
    buffer_size: usize,
) -> Result<Box<dyn BufRead + 'a>, Error> {
    if buffer_size < 2 {
        return Err(invalid("input buffer must be at least two bytes"));
    }
    let mut buffered = BufReader::with_capacity(buffer_size, source);
    // Read up to two bytes explicitly: a pipe can return a one-byte short read.
    let mut prefix = Vec::with_capacity(2);
    io::Read::read_to_end(&mut io::Read::take(&mut buffered, 2), &mut prefix)?;
    let gzip = prefix == [0x1f, 0x8b];
    let restored = io::Read::chain(io::Cursor::new(prefix), buffered);
    if gzip {
        #[cfg(feature = "compression")]
        return Ok(Box::new(BufReader::with_capacity(
            buffer_size,
            flate2::read::MultiGzDecoder::new(restored),
        )));
        #[cfg(not(feature = "compression"))]
        return Err(invalid("gzip input requires the compression feature"));
    }
    Ok(Box::new(BufReader::with_capacity(buffer_size, restored)))
}

pub const DEFAULT_BUFFER_SIZE: usize = 64 * 1024;
pub const DEFAULT_MAX_LINE: usize = 16 * 1024 * 1024;

#[derive(Debug)]
pub enum Entry {
    Header(String),
    Record(Record),
}

/// Geometry and original payload borrowed from the current input line.
/// Canonical names can also borrow from the reference dictionary.
#[derive(Clone, Copy, Debug)]
pub struct RecordView<'a> {
    pub contig: &'a str,
    pub interval: Interval,
    pub strand: Strand,
    pub payload: &'a str,
}

impl<'a> From<&'a Record> for RecordView<'a> {
    fn from(row: &'a Record) -> Self {
        Self {
            contig: &row.contig,
            interval: row.interval,
            strand: row.strand,
            payload: &row.payload,
        }
    }
}

impl From<RecordView<'_>> for Record {
    fn from(row: RecordView<'_>) -> Self {
        Self {
            contig: row.contig.to_owned(),
            interval: row.interval,
            strand: row.strand,
            payload: row.payload.to_owned(),
        }
    }
}

/// A validated line valid for the duration of a reader callback.
pub enum EntryView<'a> {
    Header(&'a str),
    Record(RecordView<'a>),
}

#[derive(Default)]
struct AnnotationRegion {
    declared: Option<Interval>,
    circular_length: Option<u64>,
}

/// Validated SAM fields borrowing the same line as the interval view.
pub struct SamFields<'a> {
    pub name: &'a str,
    pub reference: &'a str,
    pub flags: u16,
    pub mapq: &'a str,
    pub group: Option<&'a str>,
    pub tags: &'a str,
}

/// Iterates over validated records and original header lines in source order.
pub struct IntervalReader<R> {
    source: R,
    format: Format,
    hardware: Hardware,
    buffer: Vec<u8>,
    line: u64,
    max_line: usize,
    tsv_columns: TsvColumns,
    aliases: Option<Arc<HashMap<String, String>>>,
    references: Option<Arc<crate::reference::ReferenceDictionary>>,
    declared: std::collections::HashSet<String>,
    sam_references: HashMap<String, ReferenceBounds>,
    annotation_regions: HashMap<String, AnnotationRegion>,
    annotation_body_started: bool,
    sam_body_started: bool,
    sam_read_groups: std::collections::HashSet<String>,
    header_memory: Option<crate::memory::Reservation>,
    variant_overlap: VariantOverlap,
    vcf_version: Option<String>,
    strict_vcf: bool,
    reference_bounds: bool,
    finished: bool,
    capture: bool,
    sam_policy: BlockPolicy,
    blocks: Option<Blocks>,
}

impl<R: BufRead> IntervalReader<R> {
    pub fn new(source: R, format: Format) -> Result<Self, Error> {
        Ok(Self {
            source,
            format,
            hardware: Hardware::detect()?,
            buffer: Vec::new(),
            line: 0,
            max_line: DEFAULT_MAX_LINE,
            tsv_columns: TsvColumns::default(),
            aliases: None,
            references: None,
            declared: Default::default(),
            sam_references: HashMap::new(),
            annotation_regions: HashMap::new(),
            annotation_body_started: false,
            sam_body_started: false,
            sam_read_groups: Default::default(),
            header_memory: None,
            variant_overlap: VariantOverlap::default(),
            vcf_version: None,
            strict_vcf: false,
            reference_bounds: false,
            finished: false,
            capture: false,
            sam_policy: BlockPolicy::SPLICED,
            blocks: None,
        })
    }

    /// Retain the geometry produced by validation, including on split SAM input.
    pub fn with_blocks(
        mut self,
        split: bool,
    ) -> impl Iterator<Item = Result<(Entry, Option<Blocks>), Error>> {
        self.capture = split;
        std::iter::from_fn(move || {
            self.next()
                .map(|entry| entry.map(|e| (e, self.blocks.take())))
        })
    }

    pub fn projected(self, split: bool) -> impl Iterator<Item = Result<Projected, Error>> {
        self.with_blocks(split).filter_map(|e| match e {
            Ok((Entry::Header(_), _)) => None,
            Ok((Entry::Record(r), blocks)) => Some(Ok((r, blocks))),
            Err(err) => Some(Err(err)),
        })
    }

    pub fn with_max_line(mut self, max_line: usize) -> Self {
        self.max_line = max_line;
        self
    }

    /// Choose the reference projection for VCF entries only.
    pub fn with_variant_overlap(mut self, mode: VariantOverlap) -> Self {
        self.variant_overlap = mode;
        self
    }

    /// Check known lengths for projected records and the complete original VCF span.
    pub fn with_reference_bounds(mut self, enabled: bool) -> Self {
        self.reference_bounds = enabled;
        self
    }

    /// Check VCF geometry field consistency even for POS-only projection.
    pub fn with_strict_vcf(mut self, strict: bool) -> Self {
        self.strict_vcf = strict;
        self
    }

    pub fn with_tsv_columns(mut self, columns: TsvColumns) -> Self {
        self.tsv_columns = columns;
        self
    }

    /// Remap the match key in one lookup. The original payload is preserved.
    pub fn with_contig_aliases(mut self, aliases: Arc<HashMap<String, String>>) -> Self {
        self.references = None;
        self.aliases = Some(aliases);
        self
    }

    /// Share reference validation across streams while retaining the input payload.
    pub fn with_references(
        mut self,
        dictionary: Arc<crate::reference::ReferenceDictionary>,
    ) -> Self {
        self.header_memory = Some(dictionary.memory().empty(crate::memory::Class::Active));
        self.references = Some(dictionary);
        self.aliases = None;
        self
    }

    fn next_entry<T>(
        &mut self,
        project: impl FnOnce(EntryView<'_>, Option<SamFields<'_>>, Option<&Blocks>) -> T,
    ) -> Result<Option<T>, Error> {
        loop {
            self.buffer.clear();
            loop {
                let bytes = self.source.fill_buf()?;
                if bytes.is_empty() {
                    break;
                }
                let newline = self.hardware.find_byte(bytes, b'\n');
                let length = newline.map_or(bytes.len(), |i| i + 1);
                if length > self.max_line.saturating_sub(self.buffer.len()) {
                    return Err(invalid(format!(
                        "input line exceeds {} bytes",
                        self.max_line
                    )));
                }
                self.buffer.extend_from_slice(&bytes[..length]);
                self.source.consume(length);
                if newline.is_some() {
                    break;
                }
            }
            if self.buffer.is_empty() {
                return Ok(None);
            }
            self.line += 1;
            let line = std::str::from_utf8(&self.buffer)
                .map_err(|_| invalid("input is not valid UTF-8"))?
                .trim_end_matches(['\r', '\n']);
            if line.is_empty() {
                continue;
            }
            if self.format == Format::Gff && line == "##FASTA" {
                return Ok(None);
            }
            if self.format == Format::Gff
                && let Some(rest) = line.strip_prefix("##sequence-region")
                && (rest.is_empty() || rest.starts_with(char::is_whitespace))
            {
                if self.annotation_body_started {
                    return Err(invalid(
                        "GFF3 sequence-region declaration after feature data",
                    ));
                }
                let mut fields = rest.split_whitespace();
                let name = fields
                    .next()
                    .ok_or_else(|| invalid("missing GFF3 sequence-region ID"))?;
                let start = fields
                    .next()
                    .ok_or_else(|| invalid("missing GFF3 sequence-region start"))?;
                let end = fields
                    .next()
                    .ok_or_else(|| invalid("missing GFF3 sequence-region end"))?;
                if fields.next().is_some() {
                    return Err(invalid(
                        "GFF3 sequence-region requires exactly three fields",
                    ));
                }
                let span = Interval::from_inclusive(number(start)?, number(end)?)?;
                let name = if let Some(dictionary) = &self.references {
                    dictionary.canonical(name)
                } else {
                    self.aliases
                        .as_ref()
                        .and_then(|aliases| aliases.get(name))
                        .map_or(name, String::as_str)
                };
                if let Some(dictionary) = &self.references {
                    dictionary.check_bounds(name, span, false)?;
                }
                if let Some(memory) = &mut self.header_memory {
                    memory.grow(112 + name.len())?;
                }
                if self
                    .annotation_regions
                    .insert(
                        name.to_owned(),
                        AnnotationRegion {
                            declared: Some(span),
                            circular_length: None,
                        },
                    )
                    .is_some()
                {
                    return Err(invalid(format!("duplicate GFF3 sequence-region {name:?}")));
                }
            }
            if self.format == Format::Vcf
                && let Some(version) = line.strip_prefix("##fileformat=")
            {
                if self.vcf_version.is_some() || !version.starts_with("VCFv") {
                    return Err(invalid("invalid or duplicate VCF fileformat header"));
                }
                self.vcf_version = Some(version.to_owned());
            }
            if (self.format != Format::Sam && line.starts_with('#'))
                || (matches!(self.format, Format::Bed | Format::BedGraph)
                    && (line.starts_with("track ") || line.starts_with("browser ")))
                || (self.format == Format::Sam
                    && ["@HD", "@SQ", "@RG", "@PG", "@CO"].iter().any(|tag| {
                        line.strip_prefix(tag)
                            .is_some_and(|rest| rest.starts_with('\t'))
                    }))
            {
                if self.format == Format::Sam && line.starts_with("@SQ\t") {
                    if self.sam_body_started {
                        return Err(invalid("SAM @SQ declaration after alignment data"));
                    }
                    let (name, bounds) = sam_reference(line)?;
                    if let Some(memory) = &mut self.header_memory {
                        memory.grow(112 + name.len())?;
                    }
                    if self
                        .sam_references
                        .insert(name.to_owned(), bounds)
                        .is_some()
                    {
                        return Err(invalid(format!("duplicate SAM reference {name:?}")));
                    }
                }
                if self.format == Format::Sam && line.starts_with("@RG\t") {
                    if self.sam_body_started {
                        return Err(invalid("SAM @RG declaration after alignment data"));
                    }
                    let name = sam_tags::header_group(line)?;
                    if let Some(memory) = &mut self.header_memory {
                        memory.grow(96 + name.len())?;
                    }
                    if !self.sam_read_groups.insert(name.to_owned()) {
                        return Err(invalid(format!("duplicate SAM read group {name:?}")));
                    }
                }
                if let Some(dictionary) = &self.references
                    && let Some(name) = dictionary.header(self.format, line)?
                {
                    if let Some(memory) = &mut self.header_memory {
                        memory.grow(96 + name.len())?;
                    }
                    if !self.declared.insert(name.clone()) {
                        return Err(invalid(format!(
                            "duplicate canonical contig {name:?} in header"
                        )));
                    }
                }
                return Ok(Some(project(EntryView::Header(line), None, None)));
            }
            self.sam_body_started |= self.format == Format::Sam;
            self.annotation_body_started |= self.format == Format::Gff;
            let mut sam = None;
            if let Some(mut record) = parse_with_columns(
                line,
                self.format,
                self.tsv_columns,
                variant::Options {
                    mode: self.variant_overlap,
                    version: self.vcf_version.as_deref(),
                    strict: self.strict_vcf,
                },
                self.capture.then_some(&mut self.blocks),
                Some((&self.sam_references, self.sam_policy, &mut sam)),
            )? {
                if let Some(fields) = &mut sam {
                    let group = sam_tags::record_group(fields.tags.split('\t'))?;
                    fields.group = sam_tags::validate_group(group, |name| {
                        self.sam_read_groups.is_empty() || self.sam_read_groups.contains(name)
                    })?;
                }
                if let Some(references) = &self.references {
                    record.contig = references.canonical(record.contig);
                    if self.reference_bounds && self.format != Format::Gff {
                        references.check_bounds(record.contig, record.interval, false)?;
                    }
                    if self.reference_bounds
                        && self.format == Format::Vcf
                        && self.variant_overlap != VariantOverlap::RecordSpan
                        && references.has_length(record.contig)
                    {
                        let full = variant::interval(
                            line,
                            variant::Options {
                                mode: VariantOverlap::RecordSpan,
                                version: self.vcf_version.as_deref(),
                                strict: self.strict_vcf,
                            },
                        )?;
                        references.check_bounds(record.contig, full, true)?;
                    }
                } else if let Some(name) = self
                    .aliases
                    .as_ref()
                    .and_then(|aliases| aliases.get(record.contig))
                {
                    record.contig = name;
                }
                if self.format == Format::Gff {
                    let name = record.contig;
                    let span = record.interval;
                    if line.rsplit_once('\t').is_some_and(|(_, attrs)| {
                        attrs.contains("Is_circular=")
                            && attrs.split(';').any(|attr| attr == "Is_circular=true")
                    }) {
                        if span.start() != 0 {
                            return Err(invalid(
                                "GFF3 circular landmark must start at position one",
                            ));
                        }
                        if !self.annotation_regions.contains_key(name)
                            && let Some(memory) = &mut self.header_memory
                        {
                            memory.grow(112 + name.len())?;
                        }
                        let region = self.annotation_regions.entry(name.to_owned()).or_default();
                        if region.declared.is_some_and(|declared| declared != span)
                            || region
                                .circular_length
                                .replace(span.end())
                                .is_some_and(|prior| prior != span.end())
                        {
                            return Err(invalid(
                                "conflicting GFF3 circular landmark and sequence-region bounds",
                            ));
                        }
                        if let Some(dictionary) = &self.references {
                            dictionary.declare_sequence(
                                name,
                                Some(span.end()),
                                None,
                                None,
                                Some("circular"),
                            )?;
                        }
                    }
                    let region = self.annotation_regions.get(name);
                    if let Some(length) = region.and_then(|region| region.circular_length) {
                        if span.start() >= length || span.len() > length {
                            return Err(invalid(
                                "GFF3 feature exceeds one circular reference traversal",
                            ));
                        }
                    } else {
                        if let Some(bounds) = region.and_then(|region| region.declared)
                            && (span.start() < bounds.start() || span.end() > bounds.end())
                        {
                            return Err(invalid(format!(
                                "GFF3 feature lies outside sequence-region {name:?}"
                            )));
                        }
                        if self.reference_bounds
                            && let Some(dictionary) = &self.references
                        {
                            dictionary.check_bounds(name, span, false)?;
                        }
                    }
                }
                return Ok(Some(project(
                    EntryView::Record(record),
                    sam,
                    self.blocks.as_ref(),
                )));
            }
        }
    }
    /// Project one line without copying its name or payload. A projection
    /// cannot retain references into the reusable line buffer.
    pub fn next_view<T>(
        &mut self,
        project: impl FnOnce(EntryView<'_>) -> T,
    ) -> Option<Result<T, Error>> {
        if self.finished {
            return None;
        }
        match self.next_entry(|entry, _, _| project(entry)) {
            Ok(Some(entry)) => Some(Ok(entry)),
            Ok(None) => {
                self.finished = true;
                None
            }
            Err(error) => {
                self.finished = true;
                let position = if self.buffer.ends_with(b"\n") {
                    self.line
                } else {
                    self.line.max(1)
                };
                Some(Err(match error {
                    Error::Invalid(message) => invalid(format!("near line {position}: {message}")),
                    other => other,
                }))
            }
        }
    }
    /// Visit mapped SAM records without copying the payload or reparsing the CIGAR.
    pub fn visit_sam(
        mut self,
        policy: Option<BlockPolicy>,
        mut visit: impl FnMut(RecordView<'_>, SamFields<'_>, Option<&Blocks>, bool) -> Result<(), Error>,
    ) -> Result<(), Error> {
        if self.format != Format::Sam {
            return Err(invalid("expected SAM input"));
        }
        self.capture = policy.is_some();
        self.sam_policy = policy.unwrap_or(BlockPolicy::SPLICED);
        let mut natural = false;
        while let Some(result) = self.next_entry(|entry, fields, blocks| match entry {
            EntryView::Header(line) => {
                if line.starts_with("@HD\t") {
                    natural = line.split('\t').any(|f| f == "SS:queryname:natural");
                }
                Ok(())
            }
            EntryView::Record(row) => {
                visit(row, fields.expect("mapped SAM fields"), blocks, natural)
            }
        })? {
            result?;
        }
        Ok(())
    }

    /// Consume the remaining input in order, stopping on the first error.
    pub fn visit_views(
        mut self,
        mut visit: impl FnMut(EntryView<'_>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        while let Some(result) = self.next_view(&mut visit) {
            result??;
        }
        Ok(())
    }
}

impl<R: BufRead> Iterator for IntervalReader<R> {
    type Item = Result<Entry, Error>;
    fn next(&mut self) -> Option<Self::Item> {
        self.next_view(|entry| match entry {
            EntryView::Record(row) => Entry::Record(row.into()),
            EntryView::Header(line) => Entry::Header(line.to_owned()),
        })
    }
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

fn number(value: &str) -> Result<u64, Error> {
    if !value.as_bytes().iter().all(u8::is_ascii_digit) {
        return Err(invalid(format!("invalid unsigned integer {value:?}")));
    }
    value
        .parse()
        .map_err(|_| invalid(format!("invalid unsigned integer {value:?}")))
}

fn strand(value: &str) -> Result<Strand, Error> {
    match value {
        "+" => Ok(Strand::Plus),
        "-" => Ok(Strand::Minus),
        "." | "?" => Ok(Strand::Unknown),
        _ => Err(invalid(format!("invalid strand {value:?}"))),
    }
}

fn finite_number(value: &str) -> Result<f64, Error> {
    match value.parse::<f64>() {
        Ok(parsed) if parsed.is_finite() => Ok(parsed),
        _ => Err(invalid(format!("invalid finite value {value:?}"))),
    }
}

/// Parse one data line. Unmapped SAM records have no genomic interval.
pub fn parse_record(line: &str, format: Format) -> Result<Option<Record>, Error> {
    parse_with_columns(
        line,
        format,
        TsvColumns::default(),
        variant::Options::default(),
        None,
        None,
    )
    .map(|r| r.map(Into::into))
}

/// Project a VCF data row with the same geometry rules as the streaming reader.
///
/// The version is the value of the VCF fileformat declaration (for example,
/// `VCFv4.5`), or None if it was absent.
pub fn project_vcf<'a>(
    line: &'a str,
    mode: VariantOverlap,
    version: Option<&str>,
) -> Result<RecordView<'a>, Error> {
    parse_with_columns(
        line,
        Format::Vcf,
        TsvColumns::default(),
        variant::Options {
            mode,
            version,
            strict: false,
        },
        None,
        None,
    )?
    .ok_or_else(|| invalid("missing VCF data row"))
}

type SamContext<'a, 'line> = (
    &'a HashMap<String, ReferenceBounds>,
    BlockPolicy,
    &'a mut Option<SamFields<'line>>,
);

fn parse_with_columns<'a>(
    line: &'a str,
    format: Format,
    tsv_columns: TsvColumns,
    variant: variant::Options<'_>,
    geometry: Option<&mut Option<Blocks>>,
    sam: Option<SamContext<'_, 'a>>,
) -> Result<Option<RecordView<'a>>, Error> {
    if line.bytes().any(|byte| matches!(byte, 0 | b'\n' | b'\r')) {
        return Err(invalid("record contains a forbidden control character"));
    }
    if format == Format::Tsv {
        let requested = [
            Some(tsv_columns.contig),
            Some(tsv_columns.start),
            Some(tsv_columns.end),
            tsv_columns.strand,
        ];
        let mut selected = [None; 4];
        for (index, value) in line.split('\t').enumerate() {
            for (slot, expected) in requested.iter().enumerate() {
                if *expected == Some(index) {
                    selected[slot] = Some(value);
                }
            }
        }
        let [Some(name), Some(start), Some(end), orientation] = selected else {
            return Err(invalid(
                "input lacks one or more requested TSV interval columns",
            ));
        };
        let orientation = match (tsv_columns.strand, orientation) {
            (None, _) => Strand::Unknown,
            (Some(_), Some(value)) => strand(value)?,
            (Some(_), None) => return Err(invalid("input lacks the requested TSV strand column")),
        };
        return make_record(
            line,
            name,
            Interval::new(number(start)?, number(end)?)?,
            orientation,
        )
        .map(Some);
    }
    let mut fields = line.splitn(if format == Format::Sam { 12 } else { 13 }, '\t');
    let mut columns = [""; 12];
    let mut count = 0;
    for field in &mut columns {
        let Some(value) = fields.next() else { break };
        *field = value;
        count += 1;
    }
    let required = match format {
        Format::Bed => 3,
        Format::BedGraph => 4,
        Format::Gff | Format::Gtf => 9,
        Format::Vcf => 8,
        Format::Sam => 11,
        Format::Tsv => unreachable!(),
    };
    if count < required {
        return Err(invalid(format!(
            "expected at least {required} tab-separated fields"
        )));
    }
    let (contig, interval, strand) = match format {
        Format::Bed | Format::BedGraph => {
            let span = Interval::new(number(columns[1])?, number(columns[2])?)?;
            if format == Format::BedGraph {
                finite_number(columns[3])?;
            }
            if format == Format::Bed && count >= 12 {
                let mut parts = Vec::new();
                let capture = geometry.is_some();
                visit_bed_blocks(span, columns[9], columns[10], columns[11], |block| {
                    if capture {
                        parts.push(block);
                    }
                    Ok(())
                })?;
                if let Some(target) = geometry {
                    *target = Some(Blocks::decoded(parts));
                }
            }
            let orientation = if format == Format::Bed && count >= 6 {
                strand(columns[5])?
            } else {
                Strand::Unknown
            };
            (columns[0], span, orientation)
        }
        Format::Gff | Format::Gtf => (
            columns[0],
            Interval::from_inclusive(number(columns[3])?, number(columns[4])?)?,
            strand(columns[6])?,
        ),
        Format::Vcf => (
            columns[0],
            variant::interval(line, variant)?,
            Strand::Unknown,
        ),
        Format::Sam => {
            let flags = u16::try_from(number(columns[1])?)
                .map_err(|_| invalid("SAM FLAG does not fit in u16"))?;
            if flags & 4 != 0 {
                return Ok(None);
            }
            if columns[2] == "*" {
                return Err(invalid("mapped SAM record has no reference name"));
            }
            let start = number(columns[3])?
                .checked_sub(1)
                .ok_or_else(|| invalid("mapped SAM POS must be positive"))?;
            let (sam_references, policy) = if let Some((references, policy, fields)) = sam {
                *fields = Some(SamFields {
                    name: columns[0],
                    reference: columns[2],
                    flags,
                    mapq: columns[4],
                    tags: columns[11],
                    group: None,
                });
                (Some(references), policy)
            } else {
                (None, BlockPolicy::SPLICED)
            };
            let (end, parts) = cigar(columns[5], start, geometry.is_some().then_some(policy))?;
            if let Some(target) = geometry {
                *target = Some(Blocks::decoded(parts));
            }
            let direction = if flags & 16 == 0 {
                Strand::Plus
            } else {
                Strand::Minus
            };
            let bounds = if let Some(references) = sam_references.filter(|map| !map.is_empty()) {
                Some(*references.get(columns[2]).ok_or_else(|| {
                    invalid(format!(
                        "mapped alignment reference {:?} is absent from the SAM @SQ dictionary",
                        columns[2]
                    ))
                })?)
            } else {
                None
            };
            (
                columns[2],
                alignment_interval(start, end, bounds)?,
                direction,
            )
        }
        Format::Tsv => unreachable!(),
    };
    make_record(line, contig, interval, strand).map(Some)
}

fn make_record<'a>(
    line: &'a str,
    contig: &'a str,
    interval: Interval,
    strand: Strand,
) -> Result<RecordView<'a>, Error> {
    if contig.is_empty() || contig.bytes().any(|byte| byte.is_ascii_whitespace()) {
        return Err(invalid(
            "contig must be nonempty and contain no ASCII whitespace",
        ));
    }
    Ok(RecordView {
        contig,
        interval,
        strand,
        payload: line,
    })
}

fn visit_bed_blocks(
    span: Interval,
    declared: &str,
    sizes: &str,
    starts: &str,
    mut visit: impl FnMut(Interval) -> Result<(), Error>,
) -> Result<(), Error> {
    let declared = number(declared)?;
    if declared == 0 {
        return Err(invalid("BED12 block count must be positive"));
    }
    let mut count = 0;
    let mut previous_end = span.start();
    let mut sizes = sizes.strip_suffix(',').unwrap_or(sizes).split(',');
    let mut starts = starts.strip_suffix(',').unwrap_or(starts).split(',');
    loop {
        match (sizes.next(), starts.next()) {
            (None, None) => break,
            (Some(size), Some(relative_start)) => {
                let start = span
                    .start()
                    .checked_add(number(relative_start)?)
                    .ok_or_else(|| invalid("BED12 block start overflows u64"))?;
                let length = number(size)?;
                let end = start
                    .checked_add(length)
                    .ok_or_else(|| invalid("BED12 block end overflows u64"))?;
                if length == 0 || start < previous_end || end > span.end() {
                    return Err(invalid(
                        "BED12 blocks must be nonempty, ordered, disjoint, and within the span",
                    ));
                }
                visit(Interval::new(start, end)?)?;
                count += 1;
                previous_end = end;
            }
            _ => return Err(invalid("BED12 lists have different lengths")),
        }
    }
    if count != declared {
        return Err(invalid("BED12 lists do not match block count"));
    }
    Ok(())
}

// Each decoder resolves the bounds in its own input dictionary before
// applying this shared rule. Cross-stream aliases cannot add header entries.
#[derive(Clone, Copy)]
pub(crate) struct ReferenceBounds {
    length: u64,
    circular: bool,
}

impl ReferenceBounds {
    pub(crate) fn new(length: u64, topology: Option<&[u8]>) -> Result<Self, Error> {
        if length == 0 {
            return Err(invalid("alignment reference length must be positive"));
        }
        let circular = match topology {
            None | Some(b"linear") => false,
            Some(b"circular") => true,
            _ => return Err(invalid("SAM reference topology must be linear or circular")),
        };
        Ok(Self { length, circular })
    }
}

fn sam_reference(line: &str) -> Result<(&str, ReferenceBounds), Error> {
    let mut name = None;
    let mut length = None;
    let mut topology = None;
    for field in line.split('\t').skip(1) {
        let previous = if let Some(value) = field.strip_prefix("SN:") {
            name.replace(value)
        } else if let Some(value) = field.strip_prefix("LN:") {
            length.replace(value)
        } else if let Some(value) = field.strip_prefix("TP:") {
            topology.replace(value)
        } else {
            continue;
        };
        if previous.is_some() {
            return Err(invalid("duplicate SAM @SQ reference field"));
        }
    }
    let name = name
        .filter(|name| !name.is_empty() && !name.bytes().any(|b| !b.is_ascii_graphic()))
        .ok_or_else(|| invalid("SAM @SQ requires a valid SN reference name"))?;
    let length = number(length.ok_or_else(|| invalid("SAM @SQ requires an LN reference length"))?)?;
    Ok((
        name,
        ReferenceBounds::new(length, topology.map(str::as_bytes))?,
    ))
}

pub(crate) fn alignment_interval(
    start: u64,
    end: u64,
    bounds: Option<ReferenceBounds>,
) -> Result<Interval, Error> {
    if end == start {
        return Err(invalid(
            "mapped alignment CIGAR consumes no reference bases",
        ));
    }
    if let Some(bounds) = bounds
        && end > bounds.length
    {
        if bounds.circular && start < bounds.length {
            return Err(invalid(
                "alignment spans the origin of a circular reference, which is unsupported",
            ));
        }
        return Err(invalid(
            "alignment end exceeds the declared reference length",
        ));
    }
    Interval::new(start, end)
}

/// Reference-consuming operations to exclude from projected coverage blocks.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BlockPolicy {
    pub split_skips: bool,
    pub split_deletions: bool,
}

impl BlockPolicy {
    pub const SPLICED: Self = Self {
        split_skips: true,
        split_deletions: false,
    };

    pub(crate) fn separates(self, operation: u8) -> bool {
        (operation == b'N' && self.split_skips) || (operation == b'D' && self.split_deletions)
    }
}

fn cigar(
    text: &str,
    start: u64,
    policy: Option<BlockPolicy>,
) -> Result<(u64, Vec<Interval>), Error> {
    let mut blocks = Vec::new();
    let end = visit_cigar(text, start, policy, |part| {
        blocks.push(part);
        Ok(())
    })?;
    Ok((end, blocks))
}

fn visit_cigar(
    text: &str,
    start: u64,
    policy: Option<BlockPolicy>,
    mut visit: impl FnMut(Interval) -> Result<(), Error>,
) -> Result<u64, Error> {
    let mut position = start;
    let mut block_start = start;
    let mut length = 0u64;
    for byte in text.bytes() {
        if byte.is_ascii_digit() {
            length = length
                .checked_mul(10)
                .and_then(|n| n.checked_add(u64::from(byte - b'0')))
                .ok_or_else(|| invalid("CIGAR length overflows u64"))?;
            continue;
        }
        if length == 0
            || !matches!(
                byte,
                b'M' | b'I' | b'D' | b'N' | b'S' | b'H' | b'P' | b'=' | b'X'
            )
        {
            return Err(invalid(format!("invalid CIGAR {text:?}")));
        }
        let split = policy.is_some_and(|p| p.separates(byte));
        if split && block_start < position {
            visit(Interval::new(block_start, position)?)?;
        }
        if matches!(byte, b'M' | b'D' | b'N' | b'=' | b'X') {
            position = position
                .checked_add(length)
                .ok_or_else(|| invalid("CIGAR span overflows u64"))?;
        }
        if split {
            block_start = position;
        }
        length = 0;
    }
    if text.as_bytes().last().is_none_or(u8::is_ascii_digit) || length != 0 {
        return Err(invalid(format!("invalid CIGAR {text:?}")));
    }
    if policy.is_some() && block_start < position {
        visit(Interval::new(block_start, position)?)?;
    }
    Ok(position)
}

/// Project a text CIGAR using the same policy as decoded alignments.
pub fn sam_blocks(text: &str, start: u64, policy: BlockPolicy) -> Result<Vec<Interval>, Error> {
    Ok(cigar(text, start, Some(policy))?.1)
}

/// Return BED12 blocks or SAM reference blocks separated by CIGAR N operations.
pub fn split_blocks(record: &Record, format: Format) -> Result<Vec<Interval>, Error> {
    split_geometry(record.interval, &record.payload, format)
}

/// Project blocks from borrowed fields.
pub fn split_geometry(
    interval: Interval,
    payload: &str,
    format: Format,
) -> Result<Vec<Interval>, Error> {
    let mut parts = Vec::new();
    visit_split_geometry(interval, payload, format, |part| {
        parts.push(part);
        Ok(())
    })?;
    Ok(parts)
}

/// Visit ordered projected blocks without accumulating a temporary vector.
pub fn visit_split_geometry(
    interval: Interval,
    payload: &str,
    format: Format,
    mut visit: impl FnMut(Interval) -> Result<(), Error>,
) -> Result<(), Error> {
    let mut fields = payload.split('\t');
    if format == Format::Bed
        && let Some(count) = fields.nth(9)
        && let (Some(sizes), Some(starts)) = (fields.next(), fields.next())
    {
        return visit_bed_blocks(interval, count, sizes, starts, visit);
    }
    if format == Format::Sam {
        let text = fields.nth(5).ok_or_else(|| invalid("missing SAM CIGAR"))?;
        visit_cigar(text, interval.start(), Some(BlockPolicy::SPLICED), visit)?;
        return Ok(());
    }
    visit(interval)
}

/// One mapped end of a BEDPE record.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PairedEnd<'a> {
    pub contig: &'a str,
    pub interval: Interval,
    pub strand: Strand,
}

/// Both ends and the unchanged BEDPE payload.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PairedRecord<'a> {
    pub first: Option<PairedEnd<'a>>,
    pub second: Option<PairedEnd<'a>>,
    pub payload: &'a str,
}

/// Parse a BEDPE data row without flattening its endpoints.
///
/// The conventional unmapped sentinel is `.\t-1\t-1`. Strands are optional.
pub fn parse_bedpe(line: &str) -> Result<PairedRecord<'_>, Error> {
    if line.bytes().any(|byte| matches!(byte, 0 | b'\n' | b'\r')) {
        return Err(invalid(
            "BEDPE record contains a forbidden control character",
        ));
    }
    let mut fields = line.split('\t');
    let coordinates: [&str; 6] = std::array::from_fn(|_| fields.next().unwrap_or(""));
    if coordinates.contains(&"") {
        return Err(invalid("BEDPE requires six nonempty coordinate fields"));
    }
    let first_strand = fields.nth(2).map(strand).transpose()?.unwrap_or_default();
    let second_strand = fields.next().map(strand).transpose()?.unwrap_or_default();
    fn endpoint<'a>(
        contig: &'a str,
        start: &str,
        end: &str,
        strand: Strand,
    ) -> Result<Option<PairedEnd<'a>>, Error> {
        if [contig, start, end] == [".", "-1", "-1"] {
            return Ok(None);
        }
        if contig == "." || contig.bytes().any(|byte| byte.is_ascii_whitespace()) {
            return Err(invalid("invalid BEDPE contig"));
        }
        Ok(Some(PairedEnd {
            contig,
            interval: Interval::new(number(start)?, number(end)?)?,
            strand,
        }))
    }
    Ok(PairedRecord {
        first: endpoint(coordinates[0], coordinates[1], coordinates[2], first_strand)?,
        second: endpoint(
            coordinates[3],
            coordinates[4],
            coordinates[5],
            second_strand,
        )?,
        payload: line,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn borrowed_and_owned_readers_share_validation_and_canonical_names() {
        let input = b"#meta\n1\t2\t4\ta\t0\t+\nbad\n";
        let make = || {
            IntervalReader::new(&input[..], Format::Bed)
                .unwrap()
                .with_contig_aliases(Arc::new(HashMap::from([(
                    "1".to_owned(),
                    "chr1".to_owned(),
                )])))
        };
        let mut owned = make();
        let visitor = make();
        let err = visitor
            .visit_views(|line| {
                match (line, owned.next().unwrap()?) {
                    (EntryView::Header(a), Entry::Header(b)) => assert_eq!(a, b),
                    (EntryView::Record(a), Entry::Record(b)) => {
                        assert_eq!(a.contig, "chr1");
                        assert_eq!(a.payload, b.payload);
                        assert_eq!((a.interval, a.strand), (b.interval, b.strand));
                    }
                    _ => panic!("entry kind changed"),
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(
            err.to_string(),
            owned.next().unwrap().unwrap_err().to_string()
        );
    }

    #[test]
    fn coordinate_conversion_and_block_validation() {
        let gff = parse_record(
            "ctg\ts\tgene\t4294967297\t4294967301\t.\t+\t.\tID=g",
            Format::Gff,
        )
        .unwrap()
        .unwrap();
        assert_eq!(gff.interval, Interval::new(4294967296, 4294967301).unwrap());
        let sam = parse_record(
            "r\t16\tctg\t11\t60\t5M10N3M2D2M\t*\t0\t0\t*\t*",
            Format::Sam,
        )
        .unwrap()
        .unwrap();
        assert_eq!(sam.interval, Interval::new(10, 32).unwrap());
        assert_eq!(
            split_blocks(&sam, Format::Sam).unwrap(),
            [
                Interval::new(10, 15).unwrap(),
                Interval::new(25, 32).unwrap()
            ]
        );
        assert!(parse_record("ctg\t0\t15\tn\t0\t+\t0\t15\t0\t2\t5,10\t0,4", Format::Bed).is_err());
        assert!(parse_record("ctg\t0\t18446744073709551616", Format::Bed).is_err());
        assert!(parse_record("ctg\t1\t.\tA\t<DEL>\t.\t.\tEND=0", Format::Vcf).is_err());
    }
}
