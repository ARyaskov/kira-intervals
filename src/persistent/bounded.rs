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
                starts: scratch(place)?,
                ends: scratch(place)?,
            },
            layout: DiskIndex::new(place)?,
            sections: sectioned
                .then(|| Ok::<_, Error>((scratch(place)?, scratch(place)?)))
                .transpose()?,
            endpoints,
            format,
            endpoint_chunk: (endpoint_bytes / 8).max(1),
            dir,
        })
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
        }
        let group = &mut self.group;
        let row = record.interval;
        if row.start() < group.last_start {
            return Err(invalid("index input is not sorted by contig and start"));
        }
        group.last_start = row.start();
        if self.endpoints && !row.is_empty() {
            group.starts.write_all(&row.start().to_le_bytes())?;
            group.ends.write_all(&row.end().to_le_bytes())?;
            group.ordered_ends &= row.end() >= group.last_end;
            group.last_end = row.end();
            group.nonempty = add(group.nonempty, 1)?;
        }
        group.count = add(group.count, 1)?;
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
            write_section(directory, &group.name, offset, size, layout.count, checksum)?;
            layout.reset()?;
        }

        group.count = 0;
        group.nonempty = 0;
        group.last_start = 0;
        group.last_end = 0;
        group.ordered_ends = true;
        Ok(())
    }

    pub fn finish(mut self, builder: &IndexBuilder<'_>, output: &Path) -> Result<(), Error> {
        if builder.geometry.enabled() {
            return Err(invalid("stored geometry is unavailable for staged builds"));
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
            use sections::{ROW_SIZE, SECTION_HEADER, SECTION_MAGIC};
            writer.write_all(&[0; SECTION_HEADER])?;
            let checksum = self.layout.write(builder, writer)?;
            let metadata_end = writer.stream_position()?;
            transfer(&mut data, writer)?;
            let directory_start = writer.stream_position()?;

            let mut directory = reader(&mut directory)?;
            let mut staged = scratch(self.dir.path())?;
            write_section(
                &mut staged,
                "",
                SECTION_HEADER as u64,
                metadata_end - SECTION_HEADER as u64,
                0,
                checksum,
            )?;
            let mut count = 1;
            let len = directory.get_ref().metadata()?.len();
            while directory.stream_position()? < len {
                let mut row = [0; ROW_SIZE];
                directory.read_exact(&mut row)?;
                let offset = read_u64(&row, 0)
                    .checked_add(metadata_end)
                    .ok_or_else(|| invalid("section offset overflow"))?;
                row[..8].copy_from_slice(&offset.to_le_bytes());
                staged.write_all(&row)?;
                let name_len = u64::from(read_u32(&row, 28));
                if io::copy(&mut (&mut directory).take(name_len), &mut staged)? != name_len {
                    return Err(invalid("incomplete staged section name"));
                }
                count = add(count, 1)?;
            }

            let mut header = [0; SECTION_HEADER];
            header[..8].copy_from_slice(SECTION_MAGIC);
            header[8..16].copy_from_slice(&directory_start.to_le_bytes());
            put(&mut header, 16, count);
            let mut checked = ChecksummedWriter {
                writer,
                hasher: Hasher::new(),
            };
            checked.hasher.update(&header[..24]);
            copy_checked(&mut staged, &mut checked)?;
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
    offset: u64,
    size: u64,
    count: usize,
    checksum: u32,
) -> Result<(), Error> {
    out.write_all(&offset.to_le_bytes())?;
    out.write_all(&size.to_le_bytes())?;
    out.write_all(&(count as u64).to_le_bytes())?;
    out.write_all(&checksum.to_le_bytes())?;
    let len = u32::try_from(name.len()).map_err(|_| invalid("section name exceeds 4 GiB"))?;
    out.write_all(&len.to_le_bytes())?;
    out.write_all(name.as_bytes())?;
    Ok(())
}

fn maxima(input: &mut impl Read, patch: &mut File, range: Range<usize>) -> Result<u64, Error> {
    if range.is_empty() {
        return Ok(0);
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
        let (version, header_size) = if let Some((mode, columns, references)) = builder.projection {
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
        let checksum = checked.hasher.finalize();
        let end = writer.stream_position()?;
        writer.seek(SeekFrom::Start(base + CHECKSUM_OFFSET as u64))?;
        writer.write_all(&checksum.to_le_bytes())?;
        writer.seek(SeekFrom::Start(end))?;
        Ok(checksum)
    }
}
