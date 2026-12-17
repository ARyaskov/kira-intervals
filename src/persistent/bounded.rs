//! Disk staging for indexes whose records do not fit in memory.

use super::*;
use std::io::{self, BufReader};

const BUFFER: usize = 4096;
type Sink = BufWriter<NamedTempFile>;

fn scratch(dir: &Path) -> Result<Sink, Error> {
    Ok(BufWriter::with_capacity(
        BUFFER,
        NamedTempFile::new_in(dir)?,
    ))
}

fn reader(file: &mut Sink) -> Result<BufReader<File>, Error> {
    file.flush()?;
    Ok(BufReader::with_capacity(BUFFER, file.get_ref().reopen()?))
}

fn reset(file: &mut Sink) -> Result<(), Error> {
    file.rewind()?;
    file.get_ref().as_file().set_len(0)?;
    Ok(())
}

fn read_end(input: &mut impl Read) -> Result<u64, Error> {
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn transfer(file: &mut Sink, out: &mut impl Write) -> Result<(), Error> {
    io::copy(&mut reader(file)?, out)?;
    Ok(())
}

fn pad(out: &mut impl Write, count: usize) -> Result<(), Error> {
    let page = [255; BUFFER];
    let mut bytes = multiply(count, 8)?;
    while bytes > 0 {
        let n = bytes.min(page.len());
        out.write_all(&page[..n])?;
        bytes -= n;
    }
    Ok(())
}

/// Collect sorted records on disk before publishing their KINT or KSEC file.
/// Temporary storage must accommodate record geometry, payloads and endpoint
/// merge runs. Input records must be ordered by contig and start.
pub struct StagedIndex {
    dir: tempfile::TempDir,
    group: Group,
    layout: DiskIndex,
    sections: Option<(Sink, Sink)>,
    page_bytes: Option<usize>,
    section_count: usize,
    endpoints: bool,
    format: Format,
    endpoint_chunk: usize,
}

struct Group {
    name: String,
    first: usize,
    count: usize,
    nonempty: usize,
    last_start: u64,
    last_end: u64,
    ordered_ends: bool,
    first_start: u64,
    max_end: u64,
    prefix_end: u64,
    page_size: usize,
    starts: Sink,
    ends: Sink,
}

struct DiskIndex {
    names: Sink,
    directory: Sink,
    records: Sink,
    endpoints: Sink,
    text: Sink,
    contigs: usize,
    count: usize,
    names_len: usize,
    text_len: usize,
    width: Option<usize>,
    geometry: Option<DiskGeometry>,
}

struct DiskGeometry {
    options: geometry::Options,
    rows: Sink,
    blocks: Sink,
    count: usize,
}

impl DiskGeometry {
    fn push(&mut self, record: &Record, format: Format) -> Result<(), Error> {
        let first = self.count;
        let mut length = 0;
        if self.options.split && !record.interval.is_empty() {
            crate::formats::visit_split_geometry(
                record.interval,
                &record.payload,
                format,
                |block| {
                    if block.is_empty()
                        || block.start() < record.interval.start()
                        || block.end() > record.interval.end()
                    {
                        return Err(invalid("invalid geometry block coordinates"));
                    }
                    self.blocks.write_all(&block.start().to_le_bytes())?;
                    self.blocks.write_all(&block.end().to_le_bytes())?;
                    self.count = add(self.count, 1)?;
                    length += block.len();
                    Ok(())
                },
            )?;
        }
        let value = geometry::numeric(self.options.numeric, &record.payload)
            .map_or(geometry::MISSING, f64::to_bits);
        for word in [first as u64, (self.count - first) as u64, length, value] {
            self.rows.write_all(&word.to_le_bytes())?;
        }
        Ok(())
    }
}

impl StagedIndex {
    pub fn new(
        directory: Option<&Path>,
        format: Format,
        sectioned: bool,
        endpoints: bool,
        endpoint_bytes: usize,
    ) -> Result<Self, Error> {
        let mut temp = tempfile::Builder::new();
        temp.prefix("kira-index-");
        let dir = match directory {
            Some(path) => temp.tempdir_in(path)?,
            None => temp.tempdir()?,
        };
        let place = dir.path();
        Ok(Self {
            group: Group {
                name: String::new(),
                first: 0,
                count: 0,
                nonempty: 0,
                last_start: 0,
                last_end: 0,
                ordered_ends: true,
                first_start: 0,
                max_end: 0,
                prefix_end: 0,
                page_size: 0,
                starts: scratch(place)?,
                ends: scratch(place)?,
            },
            layout: DiskIndex::new(place)?,
            sections: sectioned
                .then(|| Ok::<_, Error>((scratch(place)?, scratch(place)?)))
                .transpose()?,
            page_bytes: None,
            section_count: 0,
            endpoints,
            format,
            endpoint_chunk: (endpoint_bytes / 8).max(1),
            dir,
        })
    }

    /// Split each reference into independently bounded KSC2 pages.
    pub fn with_page_bytes(mut self, limit: usize) -> Result<Self, Error> {
        if limit < 1024 || self.sections.is_none() || self.layout.count != 0 {
            return Err(invalid(
                "page budget of at least 1 KiB requires an empty sectioned staging writer",
            ));
        }
        self.page_bytes = Some(limit);
        Ok(self)
    }

    /// Stage KINT v5 projections alongside the serialized records.
    pub fn with_geometry(mut self, split: bool, numeric: Option<usize>) -> Result<Self, Error> {
        let options = geometry::Options { split, numeric };
        if options.enabled() {
            if self.sections.is_some() || self.layout.count != 0 || !self.endpoints {
                return Err(invalid(
                    "cached projections require an empty non-compact KINT staging writer",
                ));
            }
            self.layout.geometry = Some(DiskGeometry {
                options,
                rows: scratch(self.dir.path())?,
                blocks: scratch(self.dir.path())?,
                count: 0,
            });
        }
        Ok(self)
    }

    pub fn push(&mut self, record: &Record) -> Result<(), Error> {
        if record.contig.is_empty() {
            return Err(invalid("empty contig name"));
        }
        if self.group.name != record.contig {
            if self.group.name > record.contig {
                return Err(invalid("index input is not sorted by contig and start"));
            }
            self.finish_group()?;
            self.group.name.clone_from(&record.contig);
            self.group.first = self.layout.count;
            self.group.prefix_end = 0;
        }
        let row = record.interval;
        if row.start() < self.group.last_start {
            return Err(invalid("index input is not sorted by contig and start"));
        }
        if let Some(limit) = self.page_bytes {
            let overhead = add(SCHEMA_HEADER_SIZE + DIRECTORY_ROW_SIZE, record.contig.len())?;
            let size = add(RECORD_ROW_SIZE + ENDPOINT_WIDTH + 8, record.payload.len())?;
            if add(overhead, size)? > limit {
                return Err(invalid("single record exceeds the section page budget"));
            }
            if self.group.count != 0 && add(self.group.page_size, size)? > limit {
                self.finish_group()?;
            }
            self.group.page_size = add(self.group.page_size.max(overhead), size)?;
        }
        let group = &mut self.group;
        if group.count == 0 {
            group.first_start = row.start();
        }
        group.last_start = row.start();
        if !row.is_empty() {
            group.max_end = group.max_end.max(row.end());
        }
        if self.endpoints && !row.is_empty() {
            group.starts.write_all(&row.start().to_le_bytes())?;
            group.ends.write_all(&row.end().to_le_bytes())?;
            group.ordered_ends &= row.end() >= group.last_end;
            group.last_end = row.end();
            group.nonempty = add(group.nonempty, 1)?;
        }
        group.count = add(group.count, 1)?;
        if let Some(geometry) = &mut self.layout.geometry {
            geometry.push(record, self.format)?;
        }
        self.layout.push(record)
    }

    fn finish_group(&mut self) -> Result<(), Error> {
        if self.group.count == 0 {
            return Ok(());
        }
        let group = &mut self.group;
        let layout = &mut self.layout;
        let mut row = [0; DIRECTORY_ROW_SIZE];
        put(&mut row, 0, layout.names_len);
        put(&mut row, 8, group.name.len());
        put(&mut row, 16, group.first);
        put(&mut row, 24, group.count);
        layout.directory.write_all(&row)?;
        layout.names.write_all(group.name.as_bytes())?;
        layout.contigs = add(layout.contigs, 1)?;
        layout.names_len = add(layout.names_len, group.name.len())?;

        // Traverse the median tree in order to read every geometry row once.
        // Only maxima that change require a positional update on disk.
        let mut sorted = reader(&mut layout.records)?;
        sorted.seek(SeekFrom::Start(
            multiply(group.first, RECORD_ROW_SIZE)? as u64
        ))?;
        let mut patch = layout.records.get_ref().reopen()?;
        maxima(&mut sorted, &mut patch, group.first..layout.count)?;

        if self.endpoints {
            let padding = group.count - group.nonempty;
            transfer(&mut group.starts, &mut layout.endpoints)?;
            pad(&mut layout.endpoints, padding)?;
            if group.ordered_ends {
                transfer(&mut group.ends, &mut layout.endpoints)?;
            } else {
                sorted_ends(
                    &mut group.ends,
                    &mut layout.endpoints,
                    self.dir.path(),
                    group.nonempty,
                    self.endpoint_chunk,
                )?;
            }
            pad(&mut layout.endpoints, padding)?;
            reset(&mut group.starts)?;
            reset(&mut group.ends)?;
        }

        if let Some((directory, data)) = &mut self.sections {
            let offset = data.stream_position()?;
            let mut builder = IndexBuilder::new().with_format(self.format);
            if self.endpoints {
                builder = builder.with_endpoints();
            }
            let checksum = layout.write(&builder, data)?;
            let size = data.stream_position()? - offset;
            group.prefix_end = group.prefix_end.max(group.max_end);
            let page = self.page_bytes.map(|_| {
                [
                    group.first_start,
                    group.last_start,
                    group.max_end,
                    group.prefix_end,
                ]
            });
            write_section(
                directory,
                &group.name,
                (offset, size, layout.count, checksum),
                page,
            )?;
            self.section_count = add(self.section_count, 1)?;
            layout.reset()?;
        }

        group.count = 0;
        group.nonempty = 0;
        group.last_start = 0;
        group.last_end = 0;
        group.max_end = 0;
        group.page_size = 0;
        group.ordered_ends = true;
        Ok(())
    }

    pub fn finish(mut self, builder: &IndexBuilder<'_>, output: &Path) -> Result<(), Error> {
        let options = self
            .layout
            .geometry
            .as_ref()
            .map_or_else(geometry::Options::default, |g| g.options);
        if builder.geometry != options {
            return Err(invalid("staged geometry options do not match the builder"));
        }
        self.finish_group()?;
        if builder.format != Some(self.format) || builder.endpoints != self.endpoints {
            return Err(invalid("staged index options do not match the builder"));
        }
        let Some((mut directory, mut data)) = self.sections.take() else {
            return atomic_write(output, |writer| {
                self.layout.write(builder, writer).map(|_| ())
            });
        };

        atomic_write(output, |writer| {
            use sections::{PAGED_MAGIC, PAGED_ROW_SIZE, ROW_SIZE, SECTION_HEADER, SECTION_MAGIC};
            writer.write_all(&[0; SECTION_HEADER])?;
            let checksum = self.layout.write(builder, writer)?;
            let metadata_end = writer.stream_position()?;
            transfer(&mut data, writer)?;
            let directory_start = writer.stream_position()?;

            let mut header = [0; SECTION_HEADER];
            let paged = self.page_bytes.is_some();
            header[..8].copy_from_slice(if paged { PAGED_MAGIC } else { SECTION_MAGIC });
            header[8..16].copy_from_slice(&directory_start.to_le_bytes());
            put(&mut header, 16, add(self.section_count, 1)?);
            let mut checked = ChecksummedWriter {
                writer,
                hasher: Hasher::new(),
            };
            checked.hasher.update(&header[..24]);
            let mut metadata = Vec::with_capacity(PAGED_ROW_SIZE);
            write_section(
                &mut metadata,
                "",
                (
                    SECTION_HEADER as u64,
                    metadata_end - SECTION_HEADER as u64,
                    0,
                    checksum,
                ),
                paged.then_some([0; 4]),
            )?;
            checked.write(&metadata)?;

            let mut directory = reader(&mut directory)?;
            let mut row = [0; PAGED_ROW_SIZE];
            let width = if paged { PAGED_ROW_SIZE } else { ROW_SIZE };
            let mut buf = [0; BUFFER];
            for _ in 0..self.section_count {
                let row = &mut row[..width];
                directory.read_exact(row)?;
                let offset = read_u64(row, 0)
                    .checked_add(metadata_end)
                    .ok_or_else(|| invalid("section offset overflow"))?;
                row[..8].copy_from_slice(&offset.to_le_bytes());
                checked.write(row)?;
                let mut len = read_u32(row, 28) as usize;
                while len != 0 {
                    let take = len.min(buf.len());
                    directory.read_exact(&mut buf[..take])?;
                    checked.write(&buf[..take])?;
                    len -= take;
                }
            }
            header[24..28].copy_from_slice(&checked.hasher.finalize().to_le_bytes());
            writer.rewind()?;
            writer.write_all(&header)?;
            Ok(())
        })
    }
}

fn write_section(
    out: &mut impl Write,
    name: &str,
    (offset, size, count, checksum): (u64, u64, usize, u32),
    page: Option<[u64; 4]>,
) -> Result<(), Error> {
    out.write_all(&offset.to_le_bytes())?;
    out.write_all(&size.to_le_bytes())?;
    out.write_all(&(count as u64).to_le_bytes())?;
    out.write_all(&checksum.to_le_bytes())?;
    let len = u32::try_from(name.len()).map_err(|_| invalid("section name exceeds 4 GiB"))?;
    out.write_all(&len.to_le_bytes())?;
    if let Some(words) = page {
        for word in words {
            out.write_all(&word.to_le_bytes())?;
        }
    }
    out.write_all(name.as_bytes())?;
    Ok(())
}

fn maxima(input: &mut impl Read, patch: &mut File, range: Range<usize>) -> Result<u64, Error> {
    if range.is_empty() {
        return Ok(0);
    }
    const CHUNK_ROWS: usize = 64;
    if range.len() <= CHUNK_ROWS {
        let mut block = [0; CHUNK_ROWS * RECORD_ROW_SIZE];
        let bytes = &mut block[..range.len() * RECORD_ROW_SIZE];
        input.read_exact(bytes)?;
        let mut changed = false;
        let max = maxima_slice(bytes, &mut changed);
        if changed {
            patch.seek(SeekFrom::Start(
                multiply(range.start, RECORD_ROW_SIZE)? as u64
            ))?;
            patch.write_all(bytes)?;
        }
        return Ok(max);
    }
    let mid = midpoint(&range);
    let left = maxima(input, patch, range.start..mid)?;
    let mut row = [0; RECORD_ROW_SIZE];
    input.read_exact(&mut row)?;
    let own = read_u64(&row, 16);
    let right = maxima(input, patch, mid + 1..range.end)?;
    let max = own.max(left).max(right);
    if max != own {
        patch.seek(SeekFrom::Start(
            add(multiply(mid, RECORD_ROW_SIZE)?, 16)? as u64
        ))?;
        patch.write_all(&max.to_le_bytes())?;
    }
    Ok(max)
}

fn maxima_slice(rows: &mut [u8], changed: &mut bool) -> u64 {
    if rows.is_empty() {
        return 0;
    }
    let midpoint = (rows.len() / RECORD_ROW_SIZE / 2) * RECORD_ROW_SIZE;
    let (left, rest) = rows.split_at_mut(midpoint);
    let (row, right) = rest.split_at_mut(RECORD_ROW_SIZE);
    let own = read_u64(row, 16);
    let max = own
        .max(maxima_slice(left, changed))
        .max(maxima_slice(right, changed));
    if max != own {
        *changed = true;
        row[16..24].copy_from_slice(&max.to_le_bytes());
    }
    max
}

fn sorted_ends(
    input: &mut Sink,
    output: &mut Sink,
    dir: &Path,
    count: usize,
    chunk: usize,
) -> Result<(), Error> {
    let mut a = scratch(dir)?;
    let mut b = scratch(dir)?;
    let mut values = Vec::new();
    values
        .try_reserve_exact(count.min(chunk))
        .map_err(|_| invalid("could not allocate endpoint sort chunk"))?;
    let mut source = reader(input)?;
    let mut left = count;
    while left > 0 {
        let n = left.min(chunk);
        for _ in 0..n {
            values.push(read_end(&mut source)?);
        }
        values.sort_unstable();
        for x in values.drain(..) {
            a.write_all(&x.to_le_bytes())?;
        }
        left -= n;
    }
    let mut run = chunk;
    while run < count {
        reset(&mut b)?;
        let mut low = reader(&mut a)?;
        let mut high = reader(&mut a)?;
        let mut start = 0;
        while start < count {
            let mid = start.saturating_add(run).min(count);
            let end = mid.saturating_add(run).min(count);
            low.seek(SeekFrom::Start(multiply(start, 8)? as u64))?;
            high.seek(SeekFrom::Start(multiply(mid, 8)? as u64))?;
            let mut lo = values_in(&mut low, mid - start).peekable();
            let mut hi = values_in(&mut high, end - mid).peekable();
            while let (Some(x), Some(y)) = (lo.peek(), hi.peek()) {
                let x = *x
                    .as_ref()
                    .map_err(|_| invalid("incomplete endpoint sort run"))?;
                let y = *y
                    .as_ref()
                    .map_err(|_| invalid("incomplete endpoint sort run"))?;
                let value = if x <= y { lo.next() } else { hi.next() }.unwrap()?;
                b.write_all(&value.to_le_bytes())?;
            }
            for value in lo.chain(hi) {
                b.write_all(&value?.to_le_bytes())?;
            }
            start = end;
        }
        std::mem::swap(&mut a, &mut b);
        run = run.saturating_mul(2);
    }
    transfer(&mut a, output)
}

fn values_in(reader: &mut impl Read, count: usize) -> impl Iterator<Item = Result<u64, Error>> {
    (0..count).map(move |_| read_end(reader))
}

fn copy_checked(
    file: &mut Sink,
    target: &mut ChecksummedWriter<'_, impl Write>,
) -> Result<(), Error> {
    let mut source = reader(file)?;
    let mut buffer = [0; BUFFER];
    loop {
        let n = source.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        target.write(&buffer[..n])?;
    }
    Ok(())
}

impl DiskIndex {
    fn new(dir: &Path) -> Result<Self, Error> {
        Ok(Self {
            names: scratch(dir)?,
            directory: scratch(dir)?,
            records: scratch(dir)?,
            endpoints: scratch(dir)?,
            text: scratch(dir)?,
            contigs: 0,
            count: 0,
            names_len: 0,
            text_len: 0,
            width: None,
            geometry: None,
        })
    }

    fn reset(&mut self) -> Result<(), Error> {
        for file in [
            &mut self.names,
            &mut self.directory,
            &mut self.records,
            &mut self.endpoints,
            &mut self.text,
        ] {
            reset(file)?;
        }
        self.contigs = 0;
        self.count = 0;
        self.names_len = 0;
        self.text_len = 0;
        self.width = None;
        Ok(())
    }

    fn push(&mut self, record: &Record) -> Result<(), Error> {
        let mut row = [0; RECORD_ROW_SIZE];
        row[0..8].copy_from_slice(&record.interval.start().to_le_bytes());
        row[8..16].copy_from_slice(&record.interval.end().to_le_bytes());
        if !record.interval.is_empty() {
            row[16..24].copy_from_slice(&record.interval.end().to_le_bytes());
        }
        put(&mut row, 24, self.text_len);
        let len = u32::try_from(record.payload.len())
            .map_err(|_| invalid("record payload exceeds 4 GiB"))?;
        row[32..36].copy_from_slice(&len.to_le_bytes());
        row[36] = encode_strand(record.strand);
        self.records.write_all(&row)?;
        self.text.write_all(record.payload.as_bytes())?;
        self.text_len = add(self.text_len, record.payload.len())?;
        self.count = add(self.count, 1)?;
        observe_width(&mut self.width, &record.payload);
        Ok(())
    }

    fn write(
        &mut self,
        builder: &IndexBuilder<'_>,
        writer: &mut (impl Write + Seek),
    ) -> Result<u32, Error> {
        let base = writer.stream_position()?;
        let mut header = vec![0; SCHEMA_HEADER_SIZE];
        let (mut version, mut header_size) =
            if let Some((mode, columns, references)) = builder.projection {
                projection::encode(
                    &mut header,
                    builder
                        .format
                        .ok_or_else(|| invalid("projection requires a format"))?,
                    mode,
                    columns,
                    references,
                )?;
                (VERSION_WITH_PROJECTION, header.len())
            } else if builder.endpoints {
                (VERSION_WITH_ENDPOINTS, SCHEMA_HEADER_SIZE)
            } else if builder.format.is_some() {
                (VERSION_WITH_SCHEMA, SCHEMA_HEADER_SIZE)
            } else {
                (VERSION_WITHOUT_SCHEMA, HEADER_SIZE)
            };
        if builder.geometry.enabled() {
            builder.geometry.encode(&mut header)?;
            version = geometry::VERSION;
            header_size = header.len();
        }
        let meta_text = add(builder.assembly.len(), builder.source.len())?;
        let payload_base = add(meta_text, self.names_len)?;
        let layout = Layout::new(
            header_size,
            self.contigs,
            self.count,
            add(payload_base, self.text_len)?,
            builder.endpoints,
        )?;
        header[..8].copy_from_slice(MAGIC);
        header[8..10].copy_from_slice(&version.to_le_bytes());
        header[10..13].copy_from_slice(&[1, 8, 1]);
        put(&mut header, 16, self.contigs);
        put(&mut header, 24, self.count);
        put(&mut header, 32, layout.directory);
        put(&mut header, 40, layout.records);
        put(&mut header, 48, layout.text);
        put(&mut header, 56, layout.text_len);
        put(&mut header, 64, builder.assembly.len());
        put(&mut header, 72, builder.source.len());
        if let Some(fingerprint) = builder.fingerprint {
            header[13] = FINGERPRINT_FLAG;
            header[80..88].copy_from_slice(&fingerprint.bytes.to_le_bytes());
            header[88..92].copy_from_slice(&fingerprint.crc32.to_le_bytes());
        }
        if let Some(format) = builder.format {
            header[96] = encode_format(format);
            let width = u32::try_from(self.width.unwrap_or(0))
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
        let mut directory = reader(&mut self.directory)?;
        for _ in 0..self.contigs {
            let mut row = [0; DIRECTORY_ROW_SIZE];
            directory.read_exact(&mut row)?;
            let offset = add(read_size(&row, 0)?, meta_text)?;
            put(&mut row, 0, offset);
            checked.write(&row)?;
        }
        let mut records = reader(&mut self.records)?;
        for _ in 0..self.count {
            let mut row = [0; RECORD_ROW_SIZE];
            records.read_exact(&mut row)?;
            let offset = add(read_size(&row, 24)?, payload_base)?;
            put(&mut row, 24, offset);
            checked.write(&row)?;
        }
        if builder.endpoints {
            copy_checked(&mut self.endpoints, &mut checked)?;
        }
        checked.write(builder.assembly.as_bytes())?;
        checked.write(builder.source.as_bytes())?;
        copy_checked(&mut self.names, &mut checked)?;
        copy_checked(&mut self.text, &mut checked)?;
        if let Some(geometry) = &mut self.geometry {
            copy_checked(&mut geometry.rows, &mut checked)?;
            copy_checked(&mut geometry.blocks, &mut checked)?;
        }
        let checksum = checked.hasher.finalize();
        let end = writer.stream_position()?;
        writer.seek(SeekFrom::Start(base + CHECKSUM_OFFSET as u64))?;
        writer.write_all(&checksum.to_le_bytes())?;
        writer.seek(SeekFrom::Start(end))?;
        Ok(checksum)
    }
}
