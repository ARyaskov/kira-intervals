//! Portable interval indexes with buffered snapshots or borrowed file mappings.

use std::fs::File;
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::Path;

use crc32fast::Hasher;
use memmap2::Mmap;
use tempfile::NamedTempFile;

use crate::{Error, Interval, Record, Strand, formats::Format};

mod bounded;
mod geometry;
mod projection;
use crate::{
    formats::{TsvColumns, VariantOverlap},
    reference::ReferenceDictionary,
};
pub use bounded::StagedIndex;
pub use projection::Projection;
mod sections;
pub use geometry::StoredBlocks;
pub use sections::{PageCursor, SectionedIndex};

const VERSION_WITH_PROJECTION: u16 = 4;
const MAGIC: &[u8; 8] = b"KINT\r\n\x1a\n";
const VERSION_WITHOUT_SCHEMA: u16 = 1;
const VERSION_WITH_SCHEMA: u16 = 2;
const VERSION_WITH_ENDPOINTS: u16 = 3;
const ENDPOINT_WIDTH: usize = 16;
const HEADER_SIZE: usize = 96;
const SCHEMA_HEADER_SIZE: usize = 104;
const DIRECTORY_ROW_SIZE: usize = 32;
const RECORD_ROW_SIZE: usize = 40;
const CHECKSUM_OFFSET: usize = 92;
const FINGERPRINT_FLAG: u8 = 1;

/// Length and IEEE CRC-32 of the original source byte stream.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct SourceFingerprint {
    pub bytes: u64,
    pub crc32: u32,
}

impl SourceFingerprint {
    /// Reads the source to EOF using a fixed-size buffer.
    pub fn read(mut source: impl Read) -> Result<Self, Error> {
        let mut bytes = 0_u64;
        let mut hasher = Hasher::new();
        let mut buffer = [0; 64 * 1024];
        loop {
            let count = match source.read(&mut buffer) {
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                result => result?,
            };
            if count == 0 {
                break;
            }
            bytes = bytes
                .checked_add(count as u64)
                .ok_or_else(|| invalid("source length exceeds u64"))?;
            hasher.update(&buffer[..count]);
        }
        Ok(Self {
            bytes,
            crc32: hasher.finalize(),
        })
    }
}

/// Builds an index from records and optional provenance.
#[derive(Default)]
pub struct IndexBuilder<'a> {
    assembly: &'a str,
    source: &'a str,
    fingerprint: Option<SourceFingerprint>,
    format: Option<Format>,
    endpoints: bool,
    projection: Option<(VariantOverlap, TsvColumns, &'a ReferenceDictionary)>,
    geometry: geometry::Options,
}

impl<'a> IndexBuilder<'a> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_assembly(mut self, assembly: &'a str) -> Self {
        self.assembly = assembly;
        self
    }

    pub fn with_source(mut self, source: &'a str) -> Self {
        self.source = source;
        self
    }

    pub fn with_fingerprint(mut self, fingerprint: SourceFingerprint) -> Self {
        self.fingerprint = Some(fingerprint);
        self
    }

    /// Store the source text format and the common tab-separated payload width.
    /// By itself, this option selects version 2.
    pub fn with_format(mut self, format: Format) -> Self {
        self.format = Some(format);
        self
    }

    /// Store sorted endpoints for logarithmic unfiltered counts and select version 3.
    pub fn with_endpoints(mut self) -> Self {
        self.endpoints = true;
        self
    }

    /// Include the projection policy and known reference lengths in version 4.
    /// Requires with_format. Version 4 always includes endpoints.
    pub fn with_projection(
        mut self,
        mode: VariantOverlap,
        columns: TsvColumns,
        references: &'a ReferenceDictionary,
    ) -> Self {
        self.projection = Some((mode, columns, references));
        self.with_endpoints()
    }

    /// Store the split projection and/or a selected zero-based numeric column.
    /// Geometry requires a declared input format and selects KINT version 5.
    pub fn with_geometry(mut self, split: bool, numeric: Option<usize>) -> Self {
        self.geometry = geometry::Options { split, numeric };
        self
    }

    /// Writes a temporary file alongside the destination and atomically replaces
    /// the destination after a successful write and file sync.
    ///
    /// The parent directory must be trusted. The write uses O(records + contigs)
    /// scratch space and streams the original UTF-8 payloads to disk.
    pub fn build(&self, path: impl AsRef<Path>, records: &[Record]) -> Result<(), Error> {
        atomic_write(path.as_ref(), |writer| {
            self.write_index(writer, records.iter()).map(|_| ())
        })
    }

    fn write_index<'r>(
        &self,
        writer: &mut (impl Write + Seek),
        records: impl ExactSizeIterator<Item = &'r Record>,
    ) -> Result<u32, Error> {
        let base = writer.stream_position()?;
        let mut sorted = Vec::new();
        sorted
            .try_reserve_exact(records.len())
            .map_err(|_| invalid("could not allocate the record sort order"))?;
        sorted.extend(records.enumerate());
        sorted.sort_unstable_by(|(left_id, left), (right_id, right)| {
            (&left.contig, left.interval.start(), left_id).cmp(&(
                &right.contig,
                right.interval.start(),
                right_id,
            ))
        });
        let mut groups = Vec::new();
        let mut first = 0;
        for group in sorted.chunk_by(|(_, left), (_, right)| left.contig == right.contig) {
            let name = group[0].1.contig.as_str();
            if name.is_empty() {
                return Err(invalid("empty contig name"));
            }
            let past_last = first + group.len();
            groups
                .try_reserve(1)
                .map_err(|_| invalid("could not allocate the contig directory"))?;
            groups.push((name, first..past_last));
            first = past_last;
        }

        let mut text_len = add(self.assembly.len(), self.source.len())?;
        for (name, _) in &groups {
            text_len = add(text_len, name.len())?;
        }
        let mut width = None;
        for (_, record) in &sorted {
            u32::try_from(record.payload.len())
                .map_err(|_| invalid("record payload exceeds 4 GiB"))?;
            text_len = add(text_len, record.payload.len())?;
            if self.format.is_some() {
                observe_width(&mut width, &record.payload);
            }
        }
        let mut header = vec![0; SCHEMA_HEADER_SIZE];
        let (mut version, mut header_size) =
            if let Some((mode, columns, references)) = self.projection {
                let format = self
                    .format
                    .ok_or_else(|| invalid("projection requires a format"))?;
                projection::encode(&mut header, format, mode, columns, references)?;
                (VERSION_WITH_PROJECTION, header.len())
            } else if self.endpoints {
                (VERSION_WITH_ENDPOINTS, SCHEMA_HEADER_SIZE)
            } else if self.format.is_some() {
                (VERSION_WITH_SCHEMA, SCHEMA_HEADER_SIZE)
            } else {
                (VERSION_WITHOUT_SCHEMA, HEADER_SIZE)
            };
        let endpoints = self.endpoints || self.geometry.enabled();
        if self.geometry.enabled() {
            if self.format.is_none() {
                return Err(invalid("stored geometry requires an input format"));
            }
            self.geometry.encode(&mut header)?;
            version = geometry::VERSION;
            header_size = header.len();
        }
        let layout = Layout::new(header_size, groups.len(), sorted.len(), text_len, endpoints)?;

        let mut maxima = Vec::new();
        maxima
            .try_reserve_exact(sorted.len())
            .map_err(|_| invalid("could not allocate subtree maxima"))?;
        maxima.resize(sorted.len(), 0);
        for (_, range) in &groups {
            write_maxima(&sorted, &mut maxima, range.clone());
        }

        header[..8].copy_from_slice(MAGIC);
        header[8..10].copy_from_slice(&version.to_le_bytes());
        // Endianness marker, coordinate width, index layout identifier.
        header[10..13].copy_from_slice(&[1, 8, 1]);
        put(&mut header, 16, groups.len());
        put(&mut header, 24, sorted.len());
        put(&mut header, 32, layout.directory);
        put(&mut header, 40, layout.records);
        put(&mut header, 48, layout.text);
        put(&mut header, 56, layout.text_len);
        put(&mut header, 64, self.assembly.len());
        put(&mut header, 72, self.source.len());
        if let Some(fingerprint) = self.fingerprint {
            header[13] = FINGERPRINT_FLAG;
            header[80..88].copy_from_slice(&fingerprint.bytes.to_le_bytes());
            header[88..92].copy_from_slice(&fingerprint.crc32.to_le_bytes());
        }
        if let Some(format) = self.format {
            header[96] = encode_format(format);
            let width = u32::try_from(width.unwrap_or(0))
                .map_err(|_| invalid("record field count exceeds u32"))?;
            header[100..104].copy_from_slice(&width.to_le_bytes());
        }

        writer.write_all(&header[..header_size])?;
        let mut checked = ChecksummedWriter {
            writer,
            hasher: Hasher::new(),
        };
        checked.hasher.update(&header[..CHECKSUM_OFFSET]);
        checked.hasher.update(&header[HEADER_SIZE..header_size]);
        let mut text_offset = self.assembly.len() + self.source.len();
        for (name, range) in &groups {
            let mut row = [0; DIRECTORY_ROW_SIZE];
            put(&mut row, 0, text_offset);
            put(&mut row, 8, name.len());
            put(&mut row, 16, range.start);
            put(&mut row, 24, range.len());
            checked.write(&row)?;
            text_offset += name.len();
        }
        for ((_, record), max_end) in sorted.iter().zip(maxima) {
            let mut row = [0; RECORD_ROW_SIZE];
            row[0..8].copy_from_slice(&record.interval.start().to_le_bytes());
            row[8..16].copy_from_slice(&record.interval.end().to_le_bytes());
            row[16..24].copy_from_slice(&max_end.to_le_bytes());
            put(&mut row, 24, text_offset);
            row[32..36].copy_from_slice(&(record.payload.len() as u32).to_le_bytes());
            row[36] = encode_strand(record.strand);
            checked.write(&row)?;
            text_offset += record.payload.len();
        }
        if endpoints {
            let mut ends = Vec::new();
            for (_, range) in &groups {
                ends.clear();
                ends.try_reserve_exact(range.len())
                    .map_err(|_| invalid("could not allocate sorted ends"))?;
                for (_, record) in &sorted[range.clone()] {
                    if !record.interval.is_empty() {
                        checked.write(&record.interval.start().to_le_bytes())?;
                        ends.push(record.interval.end());
                    }
                }
                let padding = range.len() - ends.len();
                for _ in 0..padding {
                    checked.write(&u64::MAX.to_le_bytes())?;
                }
                ends.sort_unstable();
                for end in &ends {
                    checked.write(&end.to_le_bytes())?;
                }
                for _ in 0..padding {
                    checked.write(&u64::MAX.to_le_bytes())?;
                }
            }
        }
        checked.write(self.assembly.as_bytes())?;
        checked.write(self.source.as_bytes())?;
        for (name, _) in groups {
            checked.write(name.as_bytes())?;
        }
        for (_, record) in &sorted {
            checked.write(record.payload.as_bytes())?;
        }
        if self.geometry.enabled() {
            self.geometry
                .write(&mut checked, self.format.unwrap(), &sorted)?;
        }
        let checksum = checked.hasher.finalize();
        let end = writer.stream_position()?;
        writer.seek(SeekFrom::Start(base + CHECKSUM_OFFSET as u64))?;
        writer.write_all(&checksum.to_le_bytes())?;
        writer.seek(SeekFrom::Start(end))?;
        Ok(checksum)
    }
}

fn atomic_write<T>(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<&mut File>) -> Result<T, Error>,
) -> Result<T, Error> {
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let mut temporary = NamedTempFile::new_in(parent)?;
    let result = {
        let mut writer = BufWriter::new(temporary.as_file_mut());
        let result = write(&mut writer)?;
        writer.flush()?;
        result
    };
    temporary.as_file().sync_all()?;
    temporary.persist(path).map_err(|error| error.error)?;
    Ok(result)
}

struct ChecksummedWriter<'a, W> {
    writer: &'a mut W,
    hasher: Hasher,
}

impl<W: Write> ChecksummedWriter<'_, W> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.writer.write_all(bytes)?;
        self.hasher.update(bytes);
        Ok(())
    }
}

fn write_maxima(records: &[(usize, &Record)], maxima: &mut [u64], range: Range<usize>) -> u64 {
    if range.is_empty() {
        return 0;
    }
    let mid = midpoint(&range);
    let interval = records[mid].1.interval;
    let own = if interval.is_empty() {
        0
    } else {
        interval.end()
    };
    let left = write_maxima(records, maxima, range.start..mid);
    let right = write_maxima(records, maxima, mid + 1..range.end);
    let result = own.max(left).max(right);
    maxima[mid] = result;
    result
}

#[derive(Clone, Copy)]
struct Layout {
    directory: usize,
    records: usize,
    text: usize,
    text_len: usize,
    endpoints: Option<usize>,
    size: usize,
}

impl Layout {
    fn new(
        directory: usize,
        contigs: usize,
        records: usize,
        text_len: usize,
        endpoints: bool,
    ) -> Result<Self, Error> {
        let records_offset = add(directory, multiply(contigs, DIRECTORY_ROW_SIZE)?)?;
        let end_records = add(records_offset, multiply(records, RECORD_ROW_SIZE)?)?;
        let text = if endpoints {
            add(end_records, multiply(records, ENDPOINT_WIDTH)?)?
        } else {
            end_records
        };
        Ok(Self {
            directory,
            records: records_offset,
            text,
            text_len,
            endpoints: endpoints.then_some(end_records),
            size: add(text, text_len)?,
        })
    }
}

fn invalid(message: &str) -> Error {
    Error::Invalid(format!("invalid KINT index: {message}"))
}

fn add(left: usize, right: usize) -> Result<usize, Error> {
    left.checked_add(right)
        .ok_or_else(|| invalid("section length or offset overflow"))
}

fn multiply(left: usize, right: usize) -> Result<usize, Error> {
    left.checked_mul(right)
        .ok_or_else(|| invalid("section length or offset overflow"))
}

fn midpoint(range: &Range<usize>) -> usize {
    range.start + range.len() / 2
}

fn put(bytes: &mut [u8], offset: usize, value: usize) {
    bytes[offset..offset + 8].copy_from_slice(&(value as u64).to_le_bytes());
}

fn read_u64(bytes: &[u8], offset: usize) -> u64 {
    u64::from_le_bytes(bytes[offset..offset + 8].try_into().expect("eight bytes"))
}

fn read_u32(bytes: &[u8], offset: usize) -> u32 {
    u32::from_le_bytes(bytes[offset..offset + 4].try_into().expect("four bytes"))
}

fn read_size(bytes: &[u8], offset: usize) -> Result<usize, Error> {
    read_u64(bytes, offset)
        .try_into()
        .map_err(|_| invalid("section length or offset exceeds platform address space"))
}

const fn encode_strand(strand: Strand) -> u8 {
    match strand {
        Strand::Unknown => 0,
        Strand::Plus => 1,
        Strand::Minus => 2,
    }
}

fn decode_strand(byte: u8) -> Result<Strand, Error> {
    match byte {
        0 => Ok(Strand::Unknown),
        1 => Ok(Strand::Plus),
        2 => Ok(Strand::Minus),
        _ => Err(invalid("unknown strand value")),
    }
}

const fn encode_format(format: Format) -> u8 {
    match format {
        Format::Bed => 1,
        Format::BedGraph => 2,
        Format::Gff => 3,
        Format::Gtf => 4,
        Format::Vcf => 5,
        Format::Sam => 6,
        Format::Tsv => 7,
    }
}

fn decode_format(byte: u8) -> Result<Format, Error> {
    match byte {
        1 => Ok(Format::Bed),
        2 => Ok(Format::BedGraph),
        3 => Ok(Format::Gff),
        4 => Ok(Format::Gtf),
        5 => Ok(Format::Vcf),
        6 => Ok(Format::Sam),
        7 => Ok(Format::Tsv),
        _ => Err(invalid("unknown source format")),
    }
}

fn observe_width(width: &mut Option<usize>, payload: &str) {
    if *width != Some(0) {
        let count = payload.split('\t').count();
        *width = Some(width.map_or(count, |previous| if previous == count { count } else { 0 }));
    }
}

enum Storage {
    Buffered(Vec<u8>),
    Mapped(Mmap),
}

impl AsRef<[u8]> for Storage {
    fn as_ref(&self) -> &[u8] {
        match self {
            Self::Buffered(bytes) => bytes,
            Self::Mapped(bytes) => bytes,
        }
    }
}

/// A validated, shareable immutable interval index.
pub struct PersistentIndex {
    storage: Storage,
    layout: Layout,
    contigs: usize,
    records: usize,
    assembly_len: usize,
    source_len: usize,
    fingerprint: Option<SourceFingerprint>,
    schema: Option<(Format, usize)>,
    projection: Option<Projection>,
    geometry: Option<geometry::Geometry>,
    validation_scratch: usize,
}

/// A record whose strings borrow from a persistent index.
#[derive(Clone, Copy, Debug)]
pub struct IntervalRef<'a> {
    pub contig: &'a str,
    pub interval: Interval,
    pub strand: Strand,
    pub payload: &'a str,
}

/// An overlapping record with lazily accessed payload and contig name.
#[derive(Clone, Copy)]
pub struct IndexHit<'a> {
    index: &'a PersistentIndex,
    contig: &'a [u8],
    row: &'a [u8],
    id: usize,
    pub interval: Interval,
}

impl<'a> IndexHit<'a> {
    pub fn strand(self) -> Strand {
        decode_strand(self.row[36]).expect("strand validated when opening the index")
    }

    pub fn payload(self) -> &'a str {
        self.index.text(
            read_u64(self.row, 24) as usize,
            read_u32(self.row, 32) as usize,
        )
    }

    /// Returns the cached finite value when this index stores a numeric column.
    pub fn numeric(self) -> Option<f64> {
        self.index
            .geometry
            .as_ref()?
            .numeric(self.index.storage.as_ref(), self.id)
    }

    /// Returns the cached split geometry when the index stores blocks.
    pub fn blocks(self) -> Option<crate::blocks::Blocks> {
        let blocks = self.block_view()?;
        Some(crate::blocks::Blocks::stored(
            blocks.iter().collect(),
            blocks.length(),
        ))
    }

    /// Borrow the cached split geometry when the index stores blocks.
    pub fn block_view(self) -> Option<StoredBlocks<'a>> {
        self.index
            .geometry
            .as_ref()?
            .view(self.index.storage.as_ref(), self.id)
    }

    /// Returns the number of reference bases in the stored blocks, if enabled.
    pub fn block_length(self) -> Option<u64> {
        self.index
            .geometry
            .as_ref()?
            .block_length(self.index.storage.as_ref(), self.id)
    }
}

/// Operation for one request against a previously validated snapshot.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum BatchOperation {
    Count,
    Exists,
    Query,
}

/// Input order and IDs are preserved. Names refer to the stored dictionary.
#[derive(Debug, Clone, Copy)]
pub struct BatchRequest<'q> {
    pub id: &'q str,
    pub operation: BatchOperation,
    pub contig: &'q str,
    pub interval: Interval,
}

/// Each successfully consumed request ends with Complete, even for no hits.
pub enum BatchEvent<'a> {
    Count(usize),
    Exists(bool),
    Hit(IntervalRef<'a>),
    Complete,
}

impl PersistentIndex {
    /// Stream ordered results without collecting payloads. The first
    /// consumer error cancels the current request and the rest of the batch.
    pub fn batch<'a, 'q>(
        &'a self,
        requests: impl IntoIterator<Item = BatchRequest<'q>>,
        mut emit: impl FnMut(&'q str, BatchEvent<'a>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        for BatchRequest {
            id,
            operation,
            contig,
            interval,
        } in requests
        {
            if id.is_empty() {
                return Err(Error::Invalid("batch operation ID is empty".into()));
            }
            match operation {
                BatchOperation::Count => emit(id, BatchEvent::Count(self.count(contig, interval)))?,
                BatchOperation::Exists => {
                    emit(id, BatchEvent::Exists(self.exists(contig, interval)))?
                }
                BatchOperation::Query => {
                    for hit in self.query(contig, interval) {
                        emit(id, BatchEvent::Hit(hit))?;
                    }
                }
            }
            emit(id, BatchEvent::Complete)?;
        }
        Ok(())
    }

    /// Opens a validated in-memory snapshot of a regular file.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        Self::open_with_limit(path, isize::MAX as usize)
    }

    /// Validates a complete index already resident in memory.
    pub fn from_bytes(data: Vec<u8>) -> Result<Self, Error> {
        Self::validate(Storage::Buffered(data), usize::MAX)
    }

    /// Opens a buffered snapshot with a caller-defined byte limit.
    pub fn open_with_limit(path: impl AsRef<Path>, max_bytes: usize) -> Result<Self, Error> {
        let mut file = File::open(path)?;
        let size = file_size(&file)?;
        if size > max_bytes {
            return Err(invalid("file exceeds the buffered-open memory limit"));
        }
        let mut data = Vec::new();
        data.try_reserve_exact(size)
            .map_err(|_| invalid("could not allocate a buffered index of the declared size"))?;
        // Limit the read even if somebody appends to the file after metadata().
        (&mut file).take(size as u64).read_to_end(&mut data)?;
        if data.len() != size || file.read(&mut [0])? != 0 {
            return Err(invalid("file size changed during buffered open"));
        }
        Self::validate(Storage::Buffered(data), max_bytes - size)
    }

    /// Opens a validated file mapping without copying index data into the heap.
    ///
    /// # Safety
    ///
    /// The file's underlying object must remain immutable from before this call
    /// until the returned index and every reference to it are dropped. The caller
    /// must prevent writes and truncation, including through other handles and
    /// processes. Replacing the directory entry with a new file is permitted
    /// when the old underlying object remains immutable.
    pub unsafe fn open_mapped(path: impl AsRef<Path>) -> Result<Self, Error> {
        let file = File::open(path)?;
        file_size(&file)?;
        // SAFETY: The caller guarantees the mapped file object remains immutable.
        let mapping = unsafe { Mmap::map(&file)? };
        Self::validate(Storage::Mapped(mapping), usize::MAX)
    }

    /// Bytes in the validated snapshot, including directory and payloads.
    pub fn storage_bytes(&self) -> usize {
        self.storage.as_ref().len()
    }

    /// Maximum temporary endpoint buffer required during full validation.
    pub fn validation_scratch_bytes(&self) -> usize {
        self.validation_scratch
    }

    pub fn record_count(&self) -> usize {
        self.records
    }

    /// Stored keys in directory order for matching an independent dictionary.
    pub fn contig_names(&self) -> impl Iterator<Item = &str> {
        (0..self.contigs).map(|i| self.contig_name(self.directory_row(i)))
    }

    pub fn contig_count(&self) -> usize {
        self.contigs
    }

    pub fn assembly(&self) -> &str {
        self.text(0, self.assembly_len)
    }

    pub fn source(&self) -> &str {
        self.text(self.assembly_len, self.source_len)
    }

    pub fn source_fingerprint(&self) -> Option<SourceFingerprint> {
        self.fingerprint
    }

    /// Return the source format and fixed number of tab-separated fields.
    ///
    /// Version 1 indexes return `None`. Version 2 indexes with mixed payload
    /// widths or no records report zero fields.
    pub fn schema(&self) -> Option<(Format, usize)> {
        self.schema
    }

    pub fn version(&self) -> u16 {
        u16::from_le_bytes(self.storage.as_ref()[8..10].try_into().unwrap())
    }

    /// Reports whether this index stores the split geometry of each record.
    pub fn has_blocks(&self) -> bool {
        self.geometry
            .as_ref()
            .is_some_and(geometry::Geometry::has_blocks)
    }

    /// Returns the zero-based source column of the cached numeric projection.
    pub fn numeric_column(&self) -> Option<usize> {
        self.geometry.as_ref()?.numeric_column()
    }

    /// Versions 1 through 3 did not record how input rows were projected.
    pub fn projection(&self) -> Option<Projection> {
        self.projection
    }

    /// Iterate all declared lengths, including references without records.
    pub fn reference_lengths(&self) -> impl Iterator<Item = (&str, u64)> {
        self.projection.into_iter().flat_map(|policy| {
            projection::lengths(
                &self.storage.as_ref()[..self.layout.directory],
                policy.length_count,
            )
        })
    }

    /// Verifies a supplied source against the optional stored byte fingerprint.
    pub fn verify_source(&self, source: impl Read) -> Result<(), Error> {
        let expected = self
            .fingerprint
            .ok_or_else(|| invalid("source fingerprint is absent"))?;
        if SourceFingerprint::read(source)? != expected {
            return Err(invalid("source fingerprint mismatch"));
        }
        Ok(())
    }

    /// Returns overlapping nonempty records ordered by start, with input order
    /// preserved among records with the same start. An unknown contig or empty
    /// query returns no hits.
    pub fn query<'a>(
        &'a self,
        contig: &str,
        interval: Interval,
    ) -> impl Iterator<Item = IntervalRef<'a>> + use<'a> {
        self.overlapping(contig, interval).map(|hit| IntervalRef {
            contig: hit.index.contig_name(hit.contig),
            interval: hit.interval,
            strand: hit.strand(),
            payload: hit.payload(),
        })
    }

    /// Iterate geometry in query order, borrowing text only on demand.
    pub fn overlapping<'a>(
        &'a self,
        contig: &str,
        interval: Interval,
    ) -> impl Iterator<Item = IndexHit<'a>> + use<'a> {
        let directory = (!interval.is_empty())
            .then(|| self.find_contig(contig))
            .flatten();
        let (contig, current) =
            directory.map_or((&[][..], 0..0), |row| (row, self.contig_records(row)));
        Query {
            index: self,
            contig,
            interval,
            current,
            stack: [(0, 0); usize::BITS as usize],
            depth: 0,
        }
    }

    /// Visit overlapping records in query order. Break to stop visiting early.
    pub fn visit<B>(
        &self,
        contig: &str,
        interval: Interval,
        mut visitor: impl FnMut(IndexHit<'_>) -> std::ops::ControlFlow<B>,
    ) -> std::ops::ControlFlow<B> {
        for hit in self.overlapping(contig, interval) {
            visitor(hit)?;
        }
        std::ops::ControlFlow::Continue(())
    }

    /// Count overlapping nonempty records. Version 3 uses two endpoint searches.
    pub fn count(&self, contig: &str, interval: Interval) -> usize {
        if interval.is_empty() {
            return 0;
        }
        if self.layout.endpoints.is_none() {
            return self.overlapping(contig, interval).count();
        }
        let Some(row) = self.find_contig(contig) else {
            return 0;
        };
        let (starts, ends) = self.endpoint_bytes(self.contig_records(row));
        partition_endpoints(starts, |start| start < interval.end())
            - partition_endpoints(ends, |end| end <= interval.start())
    }

    /// Stop at the first overlapping record without reading its payload.
    pub fn exists(&self, contig: &str, interval: Interval) -> bool {
        self.overlapping(contig, interval).next().is_some()
    }

    fn validate(storage: Storage, scratch_limit: usize) -> Result<Self, Error> {
        let bytes = storage.as_ref();
        if bytes.len() < HEADER_SIZE || &bytes[..8] != MAGIC {
            return Err(invalid("bad magic or truncated header"));
        }
        let version = u16::from_le_bytes(bytes[8..10].try_into().expect("two bytes"));
        let (header_size, schema) = match version {
            VERSION_WITHOUT_SCHEMA => (HEADER_SIZE, None),
            VERSION_WITH_SCHEMA
            | VERSION_WITH_ENDPOINTS
            | VERSION_WITH_PROJECTION
            | geometry::VERSION => {
                if bytes.len() < SCHEMA_HEADER_SIZE || bytes[97..100] != [0; 3] {
                    return Err(invalid("truncated or invalid schema header"));
                }
                if version == VERSION_WITH_ENDPOINTS && bytes[96..104] == [0; 8] {
                    (SCHEMA_HEADER_SIZE, None)
                } else {
                    let format = decode_format(bytes[96])?;
                    (
                        if version >= VERSION_WITH_PROJECTION {
                            read_size(bytes, 32)?
                        } else {
                            SCHEMA_HEADER_SIZE
                        },
                        Some((format, read_u32(bytes, 100) as usize)),
                    )
                }
            }
            _ => return Err(invalid("unsupported format version")),
        };
        if bytes[10..13] != [1, 8, 1]
            || bytes[13] & !FINGERPRINT_FLAG != 0
            || bytes[14..16] != [0, 0]
        {
            return Err(invalid("unknown encoding or reserved header bits"));
        }
        let contigs = read_size(bytes, 16)?;
        let records = read_size(bytes, 24)?;
        let layout = Layout::new(
            header_size,
            contigs,
            records,
            read_size(bytes, 56)?,
            version >= VERSION_WITH_ENDPOINTS,
        )?;
        if read_size(bytes, 32)? != layout.directory
            || read_size(bytes, 40)? != layout.records
            || read_size(bytes, 48)? != layout.text
            || bytes.len() < layout.size
            || (version != geometry::VERSION && bytes.len() != layout.size)
        {
            return Err(invalid(
                "section offsets or file length do not match the header",
            ));
        }
        let assembly_len = read_size(bytes, 64)?;
        let source_len = read_size(bytes, 72)?;
        let fingerprint = if bytes[13] & FINGERPRINT_FLAG != 0 {
            Some(SourceFingerprint {
                bytes: read_u64(bytes, 80),
                crc32: read_u32(bytes, 88),
            })
        } else {
            if bytes[80..92] != [0; 12] {
                return Err(invalid("unexpected source fingerprint"));
            }
            None
        };
        let mut hasher = Hasher::new();
        hasher.update(&bytes[..CHECKSUM_OFFSET]);
        hasher.update(&bytes[HEADER_SIZE..]);
        if hasher.finalize() != read_u32(bytes, CHECKSUM_OFFSET) {
            return Err(invalid("checksum mismatch"));
        }

        let base_header = if version == geometry::VERSION {
            header_size
                .checked_sub(geometry::HEADER_TRAILER)
                .filter(|&length| length >= SCHEMA_HEADER_SIZE)
                .ok_or_else(|| invalid("short geometry header"))?
        } else {
            header_size
        };
        let projection = if version == VERSION_WITH_PROJECTION
            || (version == geometry::VERSION && base_header > SCHEMA_HEADER_SIZE)
        {
            Some(projection::decode(
                &bytes[..base_header],
                schema.unwrap().0,
            )?)
        } else {
            None
        };
        let geometry = if version == geometry::VERSION {
            Some(geometry::Geometry::decode(
                bytes,
                base_header,
                layout,
                records,
            )?)
        } else {
            None
        };
        let mut index = Self {
            validation_scratch: 0,
            projection,
            geometry,
            storage,
            layout,
            contigs,
            records,
            assembly_len,
            source_len,
            fingerprint,
            schema,
        };
        index.validation_scratch = index.validate_content(scratch_limit)?;
        Ok(index)
    }

    fn validate_content(&self, scratch_limit: usize) -> Result<usize, Error> {
        let mut text_offset = 0;
        let mut width = None;
        self.validate_text(&mut text_offset, self.assembly_len)?;
        self.validate_text(&mut text_offset, self.source_len)?;
        let mut previous_name = "";
        let mut next_record = 0;
        for index in 0..self.contigs {
            let row = self.directory_row(index);
            let name_len = read_size(row, 8)?;
            if read_size(row, 0)? != text_offset {
                return Err(invalid("contig name offset is out of sequence"));
            }
            let name = self.validate_text(&mut text_offset, name_len)?;
            if name <= previous_name {
                return Err(invalid("contig names must be nonempty and strictly sorted"));
            }
            previous_name = name;

            let start = read_size(row, 16)?;
            let count = read_size(row, 24)?;
            let end = add(start, count)?;
            if count == 0 || start != next_record || end > self.records {
                return Err(invalid("contig record ranges do not partition the records"));
            }
            next_record = end;
        }
        if next_record != self.records {
            return Err(invalid("contig record ranges do not cover all records"));
        }

        let mut ends = Vec::new();
        let mut next_block = 0;
        for index in 0..self.contigs {
            let row = self.directory_row(index);
            let range = self.contig_records(row);
            let mut previous_start = 0;
            for id in range.clone() {
                let record = self.record_row(id);
                let start = read_u64(record, 0);
                let end = read_u64(record, 8);
                if start < previous_start || end < start {
                    return Err(invalid("invalid or unsorted record coordinates"));
                }
                previous_start = start;
                if read_size(record, 24)? != text_offset {
                    return Err(invalid("record payload offset is out of sequence"));
                }
                let payload =
                    self.validate_text(&mut text_offset, read_u32(record, 32) as usize)?;
                if self.schema.is_some() {
                    observe_width(&mut width, payload);
                }
                if let Some(geometry) = &self.geometry {
                    geometry.validate(
                        self.storage.as_ref(),
                        id,
                        &mut next_block,
                        Interval::new(start, end)?,
                        payload,
                        self.schema.expect("geometry requires a schema").0,
                    )?;
                }
                decode_strand(record[36])?;
                if record[37..40] != [0; 3] {
                    return Err(invalid("nonzero reserved record bytes"));
                }
            }
            if self.layout.endpoints.is_some() {
                self.validate_endpoints(range.clone(), &mut ends, scratch_limit)?;
            }
            self.validate_maxima(range)?;
        }
        if let Some(geometry) = &self.geometry {
            geometry.validate_end(next_block)?;
        }
        if text_offset != self.layout.text_len {
            return Err(invalid("unreferenced data in the text section"));
        }
        if let Some((_, expected)) = self.schema
            && width.unwrap_or(0) != expected
        {
            return Err(invalid("source field count does not match record payloads"));
        }
        Ok(ends.capacity() * 8)
    }

    fn validate_endpoints(
        &self,
        range: Range<usize>,
        scratch: &mut Vec<u64>,
        scratch_limit: usize,
    ) -> Result<(), Error> {
        let (starts_bytes, ends_bytes) = self.endpoint_bytes(range.clone());
        let mut starts = endpoint_values(starts_bytes);
        let mut ends = endpoint_values(ends_bytes);
        // When record ends already agree in order, validate both arrays in
        // one pass without allocating. Otherwise count the real endpoints
        // before reserving exactly the required sort space.
        let mut matches_in_order = true;
        let mut previous_end = 0;
        let mut count = 0;
        for id in range.clone() {
            let record = self.record_row(id);
            let start = read_u64(record, 0);
            let end = read_u64(record, 8);
            if start != end {
                if starts.next() != Some(start) {
                    return Err(invalid("sorted start does not match indexed records"));
                }
                matches_in_order &= ends.next() == Some(end) && previous_end <= end;
                previous_end = end;
                count += 1;
            }
        }
        if starts.any(|start| start != u64::MAX) || ends.any(|end| end != u64::MAX) {
            return Err(invalid("invalid endpoint padding"));
        }
        if matches_in_order {
            return Ok(());
        }
        if multiply(count, 8)? > scratch_limit {
            return Err(invalid(
                "endpoint validation scratch exceeds the buffered-open memory limit",
            ));
        }
        scratch.clear();
        scratch
            .try_reserve_exact(count)
            .map_err(|_| invalid("could not allocate endpoint validation scratch space"))?;
        for id in range {
            let row = self.record_row(id);
            let end = read_u64(row, 8);
            if read_u64(row, 0) != end {
                scratch.push(end);
            }
        }
        scratch.sort_unstable();
        if !endpoint_values(ends_bytes)
            .take(count)
            .eq(scratch.iter().copied())
        {
            return Err(invalid("sorted ends do not match indexed records"));
        }
        Ok(())
    }

    fn endpoint_bytes(&self, range: Range<usize>) -> (&[u8], &[u8]) {
        let base = self.layout.endpoints.expect("version 3 endpoint section");
        self.storage.as_ref()
            [base + range.start * ENDPOINT_WIDTH..base + range.end * ENDPOINT_WIDTH]
            .split_at(range.len() * 8)
    }

    fn validate_maxima(&self, range: Range<usize>) -> Result<u64, Error> {
        if range.is_empty() {
            return Ok(0);
        }
        let mid = midpoint(&range);
        let row = self.record_row(mid);
        let start = read_u64(row, 0);
        let end = read_u64(row, 8);
        let own = if start == end { 0 } else { end };
        let left = self.validate_maxima(range.start..mid)?;
        let right = self.validate_maxima(mid + 1..range.end)?;
        let expected = own.max(left).max(right);
        if read_u64(row, 16) != expected {
            return Err(invalid("incorrect subtree maximum"));
        }
        Ok(expected)
    }

    fn validate_text<'a>(&'a self, offset: &mut usize, length: usize) -> Result<&'a str, Error> {
        let next = add(*offset, length)?;
        let bytes = self.storage.as_ref();
        if next > self.layout.text_len {
            return Err(invalid("string extends outside the text section"));
        }
        let span = self.layout.text + *offset..self.layout.text + next;
        *offset = next;
        std::str::from_utf8(&bytes[span]).map_err(|_| invalid("text is not valid UTF-8"))
    }

    fn directory_row(&self, index: usize) -> &[u8] {
        let offset = self.layout.directory + index * DIRECTORY_ROW_SIZE;
        &self.storage.as_ref()[offset..offset + DIRECTORY_ROW_SIZE]
    }

    fn record_row(&self, index: usize) -> &[u8] {
        let offset = self.layout.records + index * RECORD_ROW_SIZE;
        &self.storage.as_ref()[offset..offset + RECORD_ROW_SIZE]
    }

    fn text(&self, offset: usize, length: usize) -> &str {
        let start = self.layout.text + offset;
        let bytes = &self.storage.as_ref()[start..start + length];
        // SAFETY: Validation checked UTF-8 for this exact directory, metadata, or
        // payload slice. Buffered storage is private and mapped storage requires
        // an immutable underlying file.
        unsafe { std::str::from_utf8_unchecked(bytes) }
    }

    fn contig_name(&self, row: &[u8]) -> &str {
        self.text(read_u64(row, 0) as usize, read_u64(row, 8) as usize)
    }

    fn contig_records(&self, row: &[u8]) -> Range<usize> {
        let first = read_u64(row, 16) as usize;
        first..first + read_u64(row, 24) as usize
    }

    fn find_contig(&self, contig: &str) -> Option<&[u8]> {
        let mut range = 0..self.contigs;
        while !range.is_empty() {
            let mid = midpoint(&range);
            let row = self.directory_row(mid);
            match self.contig_name(row).cmp(contig) {
                std::cmp::Ordering::Equal => return Some(row),
                std::cmp::Ordering::Less => range.start = mid + 1,
                std::cmp::Ordering::Greater => range.end = mid,
            }
        }
        None
    }
}

fn endpoint_values(bytes: &[u8]) -> impl Iterator<Item = u64> {
    bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|chunk| u64::from_le_bytes(*chunk))
}

fn partition_endpoints(bytes: &[u8], predicate: impl Fn(u64) -> bool) -> usize {
    let mut range = 0..bytes.len() / 8;
    while !range.is_empty() {
        let mid = midpoint(&range);
        if predicate(read_u64(bytes, 8 * mid)) {
            range.start = mid + 1;
        } else {
            range.end = mid;
        }
    }
    range.start
}

fn file_size(file: &File) -> Result<usize, Error> {
    let metadata = file.metadata()?;
    if !metadata.is_file() {
        return Err(invalid("expected a regular file"));
    }
    let size = usize::try_from(metadata.len())
        .map_err(|_| invalid("file is too large for the platform address space"))?;
    if !(HEADER_SIZE..=isize::MAX as usize).contains(&size) {
        return Err(invalid("invalid file size"));
    }
    Ok(size)
}

struct Query<'a> {
    index: &'a PersistentIndex,
    contig: &'a [u8],
    interval: Interval,
    current: Range<usize>,
    stack: [(usize, usize); usize::BITS as usize],
    depth: usize,
}

impl<'a> Iterator for Query<'a> {
    type Item = IndexHit<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            while !self.current.is_empty() {
                let mid = midpoint(&self.current);
                let row = self.index.record_row(mid);
                if read_u64(row, 16) <= self.interval.start() {
                    break;
                }
                if read_u64(row, 0) < self.interval.end() {
                    self.stack[self.depth] = (mid, self.current.end);
                    self.depth += 1;
                }
                self.current.end = mid;
            }
            self.depth = self.depth.checked_sub(1)?;
            let (mid, end) = self.stack[self.depth];
            self.current = mid + 1..end;
            let row = self.index.record_row(mid);
            let interval = Interval::new(read_u64(row, 0), read_u64(row, 8))
                .expect("coordinates validated when opening the index");
            if interval.overlaps(self.interval) {
                return Some(IndexHit {
                    index: self.index,
                    contig: self.contig,
                    row,
                    id: mid,
                    interval,
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    // Independent fixture assembled from explicit little-endian fields.
    const GOLDEN: [u8; 182] = [
        0x4b, 0x49, 0x4e, 0x54, 0x0d, 0x0a, 0x1a, 0x0a, 0x01, 0x00, 0x01, 0x08, 0x01, 0x00, 0x00,
        0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x60, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0xa8, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0e, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x26, 0xa3, 0x76, 0x8b, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x04,
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x02, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x07, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x07, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x0a, 0x00, 0x00, 0x00, 0x01,
        0x00, 0x00, 0x00, 0x63, 0x68, 0x72, 0x31, 0x63, 0x68, 0x72, 0x31, 0x09, 0x32, 0x09, 0x37,
        0x09, 0x41,
    ];

    fn span(start: u64, end: u64) -> Interval {
        Interval::new(start, end).unwrap()
    }

    fn record(contig: &str, start: u64, end: u64, strand: Strand, payload: &str) -> Record {
        Record {
            contig: contig.to_owned(),
            interval: span(start, end),
            strand,
            payload: payload.to_owned(),
        }
    }

    #[test]
    fn golden_round_trip_and_budget() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.kint");
        let payload = "chr1\t2\t7\tA";
        let records = [record("chr1", 2, 7, Strand::Plus, payload)];
        IndexBuilder::new().build(&path, &records).unwrap();
        assert_eq!(fs::read(&path).unwrap(), GOLDEN);
        assert!(PersistentIndex::open_with_limit(&path, GOLDEN.len() - 1).is_err());
        let index = PersistentIndex::open_with_limit(&path, GOLDEN.len()).unwrap();
        assert_eq!(index.schema(), None);
        let hits = index.query("chr1", span(3, 8)).collect::<Vec<_>>();
        assert_eq!(index.record_count(), 1);
        assert_eq!(index.contig_count(), 1);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].contig, "chr1");
        assert_eq!(hits[0].payload, payload);
        assert_eq!(hits[0].interval, span(2, 7));
        assert_eq!(hits[0].strand, Strand::Plus);
        assert_eq!(index.query("chr1", span(7, 8)).count(), 0);
    }

    #[test]
    fn validates_schema_and_payload_width_in_version_two() {
        fn refresh_checksum(bytes: &mut [u8]) {
            let mut hasher = Hasher::new();
            hasher.update(&bytes[..92]);
            hasher.update(&bytes[96..]);
            bytes[92..96].copy_from_slice(&hasher.finalize().to_le_bytes());
        }

        // Derive the version 2 fixture from the independent version 1 bytes.
        let mut golden = GOLDEN.to_vec();
        golden[8] = 2;
        golden[32] = 104;
        golden[40] = 136;
        golden[48] = 176;
        golden.splice(96..96, [1, 0, 0, 0, 4, 0, 0, 0]);
        refresh_checksum(&mut golden);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("version2.kint");
        IndexBuilder::new()
            .with_format(Format::Bed)
            .build(
                &path,
                &[record("chr1", 2, 7, Strand::Plus, "chr1\t2\t7\tA")],
            )
            .unwrap();
        assert_eq!(fs::read(path).unwrap(), golden);
        let index = PersistentIndex::from_bytes(golden.clone()).unwrap();
        assert_eq!(index.schema(), Some((Format::Bed, 4)));
        assert_eq!(
            index.query("chr1", span(3, 4)).next().unwrap().payload,
            "chr1\t2\t7\tA"
        );
        for (offset, byte) in [(96, 8), (97, 1), (100, 0), (100, 5)] {
            let mut corrupt = golden.clone();
            corrupt[offset] = byte;
            refresh_checksum(&mut corrupt);
            assert!(
                PersistentIndex::from_bytes(corrupt).is_err(),
                "offset {offset}"
            );
        }
    }

    #[test]
    fn rejects_truncation_checksum_and_forged_structure() {
        for length in 0..GOLDEN.len() {
            assert!(
                PersistentIndex::from_bytes(GOLDEN[..length].to_vec()).is_err(),
                "accepted truncated length {length}"
            );
        }
        let mut corrupt = GOLDEN;
        corrupt[180] ^= 1;
        assert!(PersistentIndex::from_bytes(corrupt.to_vec()).is_err());
        for (offset, byte) in [
            (8, 2),      // version
            (16, 0xff),  // contig count
            (23, 0xff),  // huge declared directory
            (40, 0x81),  // unaligned record section
            (96, 1),     // noncanonical name offset
            (120, 2),    // broken contig partition
            (128, 9),    // reversed interval
            (144, 6),    // understated subtree maximum
            (152, 0xff), // impossible payload offset
            (164, 3),    // strand code
            (165, 1),    // reserved byte
            (168, 0xff), // invalid UTF-8 name
        ] {
            let mut corrupt = GOLDEN;
            corrupt[offset] = byte;
            let mut hasher = Hasher::new();
            hasher.update(&corrupt[..92]);
            hasher.update(&corrupt[96..]);
            corrupt[92..96].copy_from_slice(&hasher.finalize().to_le_bytes());
            assert!(
                PersistentIndex::from_bytes(corrupt.to_vec()).is_err(),
                "accepted bad structure at offset {offset}"
            );
        }
    }

    #[test]
    fn atomic_replace_keeps_buffered_snapshot_and_checks_provenance() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.kint");
        fs::write(&path, GOLDEN).unwrap();
        let original = PersistentIndex::open(&path).unwrap();

        let source = b"test fixture";
        let fingerprint = SourceFingerprint::read(source.as_slice()).unwrap();
        let builder = IndexBuilder::new()
            .with_assembly("test-assembly")
            .with_source("example.bed")
            .with_fingerprint(fingerprint);
        let invalid_records = [record("", 1, 3, Strand::Unknown, "")];
        assert!(builder.build(&path, &invalid_records).is_err());
        assert_eq!(fs::read(&path).unwrap(), GOLDEN);

        builder.build(&path, &[]).unwrap();
        assert_eq!(original.record_count(), 1);
        let index = PersistentIndex::open(&path).unwrap();
        assert_eq!(index.record_count(), 0);
        assert_eq!(index.contig_count(), 0);
        assert_eq!(index.assembly(), "test-assembly");
        assert_eq!(index.source(), "example.bed");
        assert_eq!(index.source_fingerprint(), Some(fingerprint));
        index.verify_source(source.as_slice()).unwrap();
        assert!(index.verify_source(b"test failure".as_slice()).is_err());
        assert_eq!(index.query("chr1", span(1, 10)).count(), 0);
    }

    #[test]
    fn mapped_and_buffered_queries_match_independent_scan() {
        let mut records = vec![
            record("chr1", 0, u64::MAX, Strand::Plus, "outer"),
            record("chr1", 10, 20, Strand::Minus, "first"),
            record("chr1", 10, 20, Strand::Plus, "second"),
            record("chr1", 10, 10, Strand::Unknown, "empty"),
            record("chr1", u64::MAX - 2, u64::MAX, Strand::Unknown, "wide"),
        ];
        let mut state = 1_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            state >> 32
        };
        for id in 0..384 {
            let start = next() % 600;
            records.push(record(
                ["chr3", "chr1", "chr2"][id % 3],
                start,
                start + next() % 100,
                Strand::Unknown,
                &id.to_string(),
            ));
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.kint");
        IndexBuilder::new().build(&path, &records).unwrap();
        let buffered = PersistentIndex::open(&path).unwrap();
        // SAFETY: No file handles or processes modify this private fixture.
        let mapped = unsafe { PersistentIndex::open_mapped(&path).unwrap() };
        let mut queries = vec![(9, 11), (10, 10), (20, 21), (u64::MAX - 1, u64::MAX)];
        for _ in 0..384 {
            let start = next() % 650;
            queries.push((start, start + next() % 75));
        }
        for contig in ["chr1", "chr2", "chr3", "unknown"] {
            for &(start, end) in &queries {
                let mut matches = records
                    .iter()
                    .filter(|row| {
                        row.contig == contig
                            && start < end
                            && row.interval.start() < row.interval.end()
                            && row.interval.start() < end
                            && start < row.interval.end()
                    })
                    .collect::<Vec<_>>();
                matches.sort_by_key(|row| row.interval.start());
                let expected = matches
                    .iter()
                    .map(|row| (&*row.contig, row.interval, row.strand, &*row.payload))
                    .collect::<Vec<_>>();
                for index in [&buffered, &mapped] {
                    let actual = index
                        .query(contig, span(start, end))
                        .map(|row| (row.contig, row.interval, row.strand, row.payload))
                        .collect::<Vec<_>>();
                    assert_eq!(actual, expected, "{contig}:{start}-{end}");
                }
            }
        }
    }
}
