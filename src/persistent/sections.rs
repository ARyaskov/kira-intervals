//! A directory of independently validated, ordinary KINT blocks.

use super::*;

const SECTION_MAGIC: &[u8; 8] = b"KSEC\r\n\x1a\n";
const SECTION_HEADER: usize = 32;
const ROW_SIZE: usize = 32;

struct Entry {
    offset: u64,
    size: usize,
    count: usize,
    checksum: u32,
    name: Range<usize>,
}

/// A checked directory and shared metadata with on-demand contig snapshots.
///
/// Open reads the directory and metadata. Load validates the selected block
/// before returning any records. Callers can reuse a loaded snapshot for
/// multiple queries. The container must be kept unchanged throughout a session.
pub struct SectionedIndex {
    file: File,
    directory: Vec<u8>,
    entries: Vec<Entry>,
    metadata: PersistentIndex,
    limit: usize,
    resident: usize,
    record_count: usize,
}

impl IndexBuilder<'_> {
    /// Atomically writes a sectioned container with one KINT block per contig.
    pub fn build_sectioned(&self, path: impl AsRef<Path>, records: &[Record]) -> Result<(), Error> {
        let mut sorted = Vec::new();
        sorted
            .try_reserve_exact(records.len())
            .map_err(|_| invalid("could not allocate section order"))?;
        sorted.extend(records);
        // Explicitly preserve input order among records with equal coordinates.
        sorted.sort_by(|a, b| a.contig.cmp(&b.contig));
        let groups = || sorted.chunk_by(|a, b| a.contig == b.contig);
        let count = add(groups().count(), 1)?;
        atomic_write(path.as_ref(), |writer| {
            writer.write_all(&[0; SECTION_HEADER])?;
            let mut directory = Vec::new();
            let mut write_block =
                |builder: &Self, name: &str, rows: &[&Record]| -> Result<(), Error> {
                    let offset = writer.stream_position()?;
                    let checksum = builder.write_index(writer, rows.iter().copied())?;
                    let size = writer.stream_position()? - offset;
                    directory
                        .try_reserve(add(ROW_SIZE, name.len())?)
                        .map_err(|_| invalid("could not allocate section directory"))?;
                    directory.extend_from_slice(&offset.to_le_bytes());
                    directory.extend_from_slice(&size.to_le_bytes());
                    directory.extend_from_slice(&(rows.len() as u64).to_le_bytes());
                    directory.extend_from_slice(&checksum.to_le_bytes());
                    let name_len = u32::try_from(name.len())
                        .map_err(|_| invalid("section name exceeds 4 GiB"))?;
                    directory.extend_from_slice(&name_len.to_le_bytes());
                    directory.extend_from_slice(name.as_bytes());
                    Ok(())
                };
            write_block(self, "", &[])?;
            let mut block = Self::new();
            if self.endpoints {
                block = block.with_endpoints();
            }
            if let Some(format) = self.format {
                block = block.with_format(format);
            }
            for group in groups() {
                write_block(&block, &group[0].contig, group)?;
            }

            let mut header = [0; SECTION_HEADER];
            header[..8].copy_from_slice(SECTION_MAGIC);
            header[8..16].copy_from_slice(&writer.stream_position()?.to_le_bytes());
            put(&mut header, 16, count);
            let mut hash = Hasher::new();
            hash.update(&header[..24]);
            hash.update(&directory);
            header[24..28].copy_from_slice(&hash.finalize().to_le_bytes());
            writer.write_all(&directory)?;
            writer.rewind()?;
            writer.write_all(&header)?;
            Ok(())
        })
    }
}

impl SectionedIndex {
    pub fn open_with_limit(path: impl AsRef<Path>, max_bytes: usize) -> Result<Self, Error> {
        let mut file = File::open(path)?;
        let size = file_size(&file)?;
        let mut header = [0; SECTION_HEADER];
        file.read_exact(&mut header)?;
        if &header[..8] != SECTION_MAGIC || header[28..] != [0; 4] {
            return Err(invalid("invalid sectioned index header"));
        }
        let offset = read_size(&header, 8)?;
        let directory_size = size
            .checked_sub(offset)
            .filter(|_| offset >= SECTION_HEADER)
            .ok_or_else(|| invalid("invalid section directory offset"))?;
        let count = read_size(&header, 16)?;
        if count == 0 || count > directory_size / ROW_SIZE {
            return Err(invalid("invalid section directory count"));
        }
        let directory_bytes = add(
            directory_size,
            multiply(count, std::mem::size_of::<Entry>())?,
        )?;
        let remaining = max_bytes
            .checked_sub(directory_bytes)
            .ok_or_else(|| invalid("section directory exceeds the buffered-open memory limit"))?;
        let directory = read_block(&mut file, offset as u64, directory_size)?;
        let mut hash = Hasher::new();
        hash.update(&header[..24]);
        hash.update(&directory);
        if hash.finalize() != read_u32(&header, 24) {
            return Err(invalid("section directory checksum mismatch"));
        }

        let mut entries = Vec::new();
        entries
            .try_reserve_exact(count)
            .map_err(|_| invalid("could not allocate section directory"))?;
        let mut next = SECTION_HEADER;
        let mut name_end = 0;
        let mut record_count = 0;
        let mut previous = "";
        for id in 0..count {
            let row = directory
                .get(name_end..add(name_end, ROW_SIZE)?)
                .ok_or_else(|| invalid("truncated section directory row"))?;
            let block = read_size(row, 0)?;
            let size = read_size(row, 8)?;
            let records = read_size(row, 16)?;
            let name_start = add(name_end, ROW_SIZE)?;
            name_end = add(name_start, read_u32(row, 28) as usize)?;
            let name = name_start..name_end;
            let text = std::str::from_utf8(
                directory
                    .get(name.clone())
                    .ok_or_else(|| invalid("truncated section name"))?,
            )
            .map_err(|_| invalid("invalid section name encoding"))?;
            if (id == 0 && (!text.is_empty() || records != 0))
                || (id != 0 && (text <= previous || records == 0))
                || block != next
                || size < HEADER_SIZE
            {
                return Err(invalid("invalid section directory entry"));
            }
            previous = text;
            next = add(block, size)?;
            if next > offset {
                return Err(invalid("section extends into the directory"));
            }
            record_count = add(record_count, records)?;
            entries.push(Entry {
                offset: block as u64,
                size,
                count: records,
                checksum: read_u32(row, 24),
                name,
            });
        }
        if next != offset || name_end != directory.len() {
            return Err(invalid("section directory does not cover the container"));
        }
        let metadata = load(&mut file, &entries[0], remaining)?;
        let resident = add(directory_bytes, metadata.storage_bytes())?;
        Ok(Self {
            file,
            directory,
            entries,
            metadata,
            resident,
            record_count,
            limit: max_bytes,
        })
    }

    /// Shared provenance and projection data. This block contains no records.
    pub fn metadata(&self) -> &PersistentIndex {
        &self.metadata
    }

    pub fn record_count(&self) -> usize {
        self.record_count
    }

    pub fn storage_bytes(&self) -> usize {
        self.resident
    }

    pub fn contig_names(&self) -> impl Iterator<Item = &str> {
        self.entries[1..]
            .iter()
            .map(|entry| name(&self.directory, entry))
    }

    /// Load a validated contig snapshot. The budget includes the directory,
    /// metadata, and the selected block plus its validation scratch.
    /// Charge retained snapshots against the caller's own budget.
    pub fn load(&mut self, contig: &str) -> Result<Option<PersistentIndex>, Error> {
        self.load_with_limit(contig, usize::MAX)
    }

    /// Limit the additional memory used for this snapshot and its scratch.
    pub fn load_with_limit(
        &mut self,
        contig: &str,
        bytes: usize,
    ) -> Result<Option<PersistentIndex>, Error> {
        let entries = &self.entries[1..];
        let Ok(i) = entries.binary_search_by(|entry| name(&self.directory, entry).cmp(contig))
        else {
            return Ok(None);
        };
        self.load_entry(i + 1, bytes).map(Some)
    }

    /// Check all sections in bounded memory for an integrity audit.
    pub fn validate_all(&mut self) -> Result<(), Error> {
        self.validate_all_with_limit(usize::MAX)
    }

    /// Limit the additional memory used for each validation pass.
    pub fn validate_all_with_limit(&mut self, bytes: usize) -> Result<(), Error> {
        for i in 1..self.entries.len() {
            self.load_entry(i, bytes)?;
        }
        Ok(())
    }

    fn load_entry(&mut self, i: usize, bytes: usize) -> Result<PersistentIndex, Error> {
        let entry = &self.entries[i];
        let index = load(&mut self.file, entry, bytes.min(self.limit - self.resident))?;
        if index.contig_count() != 1
            || index.contig_names().next() != Some(name(&self.directory, entry))
        {
            return Err(invalid("section contig does not match its directory entry"));
        }
        if index.schema().map(|(format, _)| format)
            != self.metadata.schema().map(|(format, _)| format)
        {
            return Err(invalid("section format does not match the shared metadata"));
        }
        Ok(index)
    }
}

fn name<'a>(directory: &'a [u8], entry: &Entry) -> &'a str {
    std::str::from_utf8(&directory[entry.name.clone()]).expect("verified section name")
}

fn read_block(file: &mut File, offset: u64, size: usize) -> Result<Vec<u8>, Error> {
    let mut data = Vec::new();
    data.try_reserve_exact(size)
        .map_err(|_| invalid("could not allocate section snapshot"))?;
    file.seek(SeekFrom::Start(offset))?;
    file.take(size as u64).read_to_end(&mut data)?;
    if data.len() != size {
        return Err(invalid("section was truncated during open"));
    }
    Ok(data)
}

fn load(file: &mut File, entry: &Entry, limit: usize) -> Result<PersistentIndex, Error> {
    let scratch = limit
        .checked_sub(entry.size)
        .ok_or_else(|| invalid("section exceeds the buffered-open memory limit"))?;
    let data = read_block(file, entry.offset, entry.size)?;
    if read_u32(&data, CHECKSUM_OFFSET) != entry.checksum {
        return Err(invalid("section checksum does not match the directory"));
    }
    let index = PersistentIndex::validate(Storage::Buffered(data), scratch)?;
    if index.record_count() != entry.count {
        return Err(invalid("section record count does not match the directory"));
    }
    Ok(index)
}
