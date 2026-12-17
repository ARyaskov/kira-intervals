//! A directory of independently validated, ordinary KINT blocks.

use super::*;

pub(super) const SECTION_MAGIC: &[u8; 8] = b"KSEC\r\n\x1a\n";
pub(super) const PAGED_MAGIC: &[u8; 8] = b"KSC2\r\n\x1a\n";
pub(super) const PAGED_ROW_SIZE: usize = 64;
pub(super) const SECTION_HEADER: usize = 32;
pub(super) const ROW_SIZE: usize = 32;

struct Entry {
    offset: u64,
    size: usize,
    count: usize,
    checksum: u32,
    name: Range<usize>,
    min_start: u64,
    last_start: u64,
    max_end: u64,
    prefix_end: u64,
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
    max_ends: Vec<u64>,
    metadata: PersistentIndex,
    limit: usize,
    resident: usize,
    record_count: usize,
    paged: bool,
}

/// A cursor over candidate pages in directory order. Call `next_page` on the
/// index that constructed it.
pub struct PageCursor {
    tree: Range<usize>,
    limits: Range<usize>,
    region: Interval,
    examined: usize,
}

impl PageCursor {
    /// Number of directory nodes examined so far.
    pub fn examined(&self) -> usize {
        self.examined
    }
}

fn page_maxima(entries: &[Entry], maxima: &mut [u64]) -> u64 {
    let mid = entries.len() / 2;
    let Some(entry) = entries.get(mid) else {
        return 0;
    };
    let (left, right) = maxima.split_at_mut(mid);
    let (here, right) = right.split_first_mut().expect("matching maxima slice");
    *here = entry
        .max_end
        .max(page_maxima(&entries[..mid], left))
        .max(page_maxima(&entries[mid + 1..], right));
    *here
}

fn find_page(
    entries: &[Entry],
    maxima: &[u64],
    tree: Range<usize>,
    cursor: &mut PageCursor,
) -> Option<usize> {
    if tree.is_empty() || tree.end <= cursor.limits.start || tree.start >= cursor.limits.end {
        return None;
    }
    let mid = midpoint(&tree);
    cursor.examined += 1;
    if maxima[mid] <= cursor.region.start() {
        return None;
    }
    find_page(entries, maxima, tree.start..mid, cursor)
        .or_else(|| {
            (cursor.limits.contains(&mid) && entries[mid].max_end > cursor.region.start())
                .then_some(mid)
        })
        .or_else(|| find_page(entries, maxima, mid + 1..tree.end, cursor))
}

impl IndexBuilder<'_> {
    /// Atomically writes a sectioned container with one KINT block per contig.
    pub fn build_sectioned(&self, path: impl AsRef<Path>, records: &[Record]) -> Result<(), Error> {
        self.build_sections(path.as_ref(), records, None)
    }

    /// Write a container with bounded independently validated pages per contig.
    /// The page budget covers its encoded snapshot and endpoint-validation scratch.
    pub fn build_paged(
        &self,
        path: impl AsRef<Path>,
        records: &[Record],
        bytes: usize,
    ) -> Result<(), Error> {
        if bytes < 1024 {
            return Err(invalid("section page budget must be at least 1 KiB"));
        }
        self.build_sections(path.as_ref(), records, Some(bytes))
    }

    fn build_sections(
        &self,
        path: &Path,
        records: &[Record],
        page_bytes: Option<usize>,
    ) -> Result<(), Error> {
        if self.geometry.enabled() {
            return Err(invalid(
                "stored geometry is unavailable for sectioned builds",
            ));
        }
        let mut sorted = Vec::new();
        sorted
            .try_reserve_exact(records.len())
            .map_err(|_| invalid("could not allocate section order"))?;
        sorted.extend(records);
        // Explicitly preserve input order among records with equal coordinates.
        sorted
            .sort_by(|a, b| (&a.contig, a.interval.start()).cmp(&(&b.contig, b.interval.start())));
        let row_size = if page_bytes.is_some() {
            PAGED_ROW_SIZE
        } else {
            ROW_SIZE
        };
        atomic_write(path, |writer| {
            writer.write_all(&[0; SECTION_HEADER])?;
            let mut directory = Vec::new();
            let mut count = 0usize;
            let mut write_block = |builder: &Self,
                                   name: &str,
                                   rows: &[&Record],
                                   prefix_end: &mut u64|
             -> Result<(), Error> {
                let offset = writer.stream_position()?;
                let checksum = builder.write_index(writer, rows.iter().copied())?;
                let size = writer.stream_position()? - offset;
                directory
                    .try_reserve(add(row_size, name.len())?)
                    .map_err(|_| invalid("could not allocate section directory"))?;
                directory.extend_from_slice(&offset.to_le_bytes());
                directory.extend_from_slice(&size.to_le_bytes());
                directory.extend_from_slice(&(rows.len() as u64).to_le_bytes());
                directory.extend_from_slice(&checksum.to_le_bytes());
                let name_len =
                    u32::try_from(name.len()).map_err(|_| invalid("section name exceeds 4 GiB"))?;
                directory.extend_from_slice(&name_len.to_le_bytes());
                if page_bytes.is_some() {
                    let first = rows.first().map_or(0, |r| r.interval.start());
                    let last = rows.last().map_or(0, |r| r.interval.start());
                    let max = rows
                        .iter()
                        .filter(|r| !r.interval.is_empty())
                        .map(|r| r.interval.end())
                        .max()
                        .unwrap_or(0);
                    *prefix_end = (*prefix_end).max(max);
                    for coordinate in [first, last, max, *prefix_end] {
                        directory.extend_from_slice(&coordinate.to_le_bytes());
                    }
                }
                directory.extend_from_slice(name.as_bytes());
                count = add(count, 1)?;
                Ok(())
            };
            write_block(self, "", &[], &mut 0)?;
            let mut block = Self::new();
            if self.endpoints {
                block = block.with_endpoints();
            }
            if let Some(format) = self.format {
                block = block.with_format(format);
            }
            for group in sorted.chunk_by(|a, b| a.contig == b.contig) {
                let name = group[0].contig.as_str();
                let mut prefix_end = 0;
                if let Some(limit) = page_bytes {
                    let overhead = add(SCHEMA_HEADER_SIZE + DIRECTORY_ROW_SIZE, name.len())?;
                    let mut first = 0;
                    let mut held = overhead;
                    for (i, row) in group.iter().enumerate() {
                        let size = add(RECORD_ROW_SIZE + ENDPOINT_WIDTH + 8, row.payload.len())?;
                        if add(overhead, size)? > limit {
                            return Err(invalid("single record exceeds the section page budget"));
                        }
                        if add(held, size)? > limit {
                            write_block(&block, name, &group[first..i], &mut prefix_end)?;
                            first = i;
                            held = overhead;
                        }
                        held = add(held, size)?;
                    }
                    write_block(&block, name, &group[first..], &mut prefix_end)?;
                } else {
                    write_block(&block, name, group, &mut prefix_end)?;
                }
            }

            let mut header = [0; SECTION_HEADER];
            header[..8].copy_from_slice(if page_bytes.is_some() {
                PAGED_MAGIC
            } else {
                SECTION_MAGIC
            });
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
        let paged = &header[..8] == PAGED_MAGIC;
        let row_size = if paged { PAGED_ROW_SIZE } else { ROW_SIZE };
        if (!paged && &header[..8] != SECTION_MAGIC) || header[28..] != [0; 4] {
            return Err(invalid("invalid sectioned index header"));
        }
        let offset = read_size(&header, 8)?;
        let directory_size = size
            .checked_sub(offset)
            .filter(|_| offset >= SECTION_HEADER)
            .ok_or_else(|| invalid("invalid section directory offset"))?;
        let count = read_size(&header, 16)?;
        if count == 0 || count > directory_size / row_size {
            return Err(invalid("invalid section directory count"));
        }
        let directory_bytes = add(
            directory_size,
            multiply(
                count,
                size_of::<Entry>() + if paged { size_of::<u64>() } else { 0 },
            )?,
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
        let mut previous_last = 0;
        let mut previous_prefix = 0;
        for id in 0..count {
            let row = directory
                .get(name_end..add(name_end, row_size)?)
                .ok_or_else(|| invalid("truncated section directory row"))?;
            let block = read_size(row, 0)?;
            let size = read_size(row, 8)?;
            let records = read_size(row, 16)?;
            let name_start = add(name_end, row_size)?;
            name_end = add(name_start, read_u32(row, 28) as usize)?;
            let name = name_start..name_end;
            let text = std::str::from_utf8(
                directory
                    .get(name.clone())
                    .ok_or_else(|| invalid("truncated section name"))?,
            )
            .map_err(|_| invalid("invalid section name encoding"))?;
            let (min_start, last_start, max_end, prefix_end) = if paged {
                (
                    read_u64(row, 32),
                    read_u64(row, 40),
                    read_u64(row, 48),
                    read_u64(row, 56),
                )
            } else {
                (0, u64::MAX, u64::MAX, u64::MAX)
            };
            if text != previous {
                previous_last = 0;
                previous_prefix = 0;
            }
            if (id == 0 && (!text.is_empty() || records != 0))
                || (id != 0
                    && (text.is_empty()
                        || text < previous
                        || (!paged && text == previous)
                        || records == 0))
                || (paged
                    && (min_start < previous_last
                        || last_start < min_start
                        || prefix_end != max_end.max(previous_prefix)
                        || (id == 0 && (last_start != 0 || max_end != 0))))
                || block != next
                || size < HEADER_SIZE
            {
                return Err(invalid("invalid section directory entry"));
            }
            previous = text;
            previous_last = last_start;
            previous_prefix = prefix_end;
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
                min_start,
                last_start,
                max_end,
                prefix_end,
            });
        }
        if next != offset || name_end != directory.len() {
            return Err(invalid("section directory does not cover the container"));
        }
        let mut max_ends = Vec::new();
        if paged {
            max_ends
                .try_reserve_exact(count)
                .map_err(|_| invalid("could not allocate section page maxima"))?;
            max_ends.resize(count, 0);
            let mut offset = 1;
            for group in entries[1..].chunk_by(|a, b| name(&directory, a) == name(&directory, b)) {
                page_maxima(group, &mut max_ends[offset..offset + group.len()]);
                offset += group.len();
            }
        }
        let metadata = load(&mut file, &entries[0], remaining)?;
        let resident = add(directory_bytes, metadata.storage_bytes())?;
        Ok(Self {
            file,
            directory,
            entries,
            max_ends,
            metadata,
            resident,
            record_count,
            limit: max_bytes,
            paged,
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

    pub fn is_paged(&self) -> bool {
        self.paged
    }

    pub fn contig_names(&self) -> impl Iterator<Item = &str> {
        self.entries[1..]
            .iter()
            .enumerate()
            .filter_map(|(ordinal, entry)| {
                let current = name(&self.directory, entry);
                (ordinal == 0 || name(&self.directory, &self.entries[ordinal]) != current)
                    .then_some(current)
            })
    }

    fn contig_pages(&self, contig: &str) -> Range<usize> {
        let rows = &self.entries[1..];
        let start = rows.partition_point(|entry| name(&self.directory, entry) < contig);
        let count = rows[start..].partition_point(|entry| name(&self.directory, entry) == contig);
        start + 1..start + 1 + count
    }

    /// Ordered bounds of pages that can contain an overlapping record.
    /// Use `page_load_bound` to skip gaps in the returned range.
    pub fn query_pages(&self, contig: &str, region: Interval) -> Range<usize> {
        if region.is_empty() {
            return 0..0;
        }
        let all = self.contig_pages(contig);
        let entries = &self.entries[all.clone()];
        let stop = entries.partition_point(|entry| entry.min_start < region.end());
        let start = entries[..stop].partition_point(|entry| entry.prefix_end <= region.start());
        all.start + start..all.start + stop
    }

    /// Prepare a directory search without borrowing the index while pages load.
    pub fn candidate_pages(&self, contig: &str, region: Interval) -> PageCursor {
        let tree = self.contig_pages(contig);
        let limits = if region.is_empty() {
            0..0
        } else {
            let pages = &self.entries[tree.clone()];
            let stop = pages.partition_point(|entry| entry.min_start < region.end());
            let start = pages[..stop].partition_point(|entry| entry.prefix_end <= region.start());
            tree.start + start..tree.start + stop
        };
        PageCursor {
            tree,
            limits,
            region,
            examined: 0,
        }
    }

    /// Advance a candidate search, skipping subtrees ending before the query.
    pub fn next_page(&self, cursor: &mut PageCursor) -> Option<usize> {
        if cursor.limits.is_empty() || cursor.tree.end > self.entries.len() {
            return None;
        }
        let page = if self.paged {
            if let Some(page) =
                find_page(&self.entries, &self.max_ends, cursor.tree.clone(), cursor)
            {
                page
            } else {
                cursor.limits.start = cursor.limits.end;
                return None;
            }
        } else {
            cursor.examined += 1;
            cursor.limits.start
        };
        cursor.limits.start = page + 1;
        Some(page)
    }

    /// Upper bound for a page snapshot and its validation scratch.
    /// An absent result means this page has no possible overlap.
    pub fn page_load_bound(&self, id: usize, region: Interval) -> Option<usize> {
        let entry = self.entries.get(id).filter(|entry| {
            id != 0
                && !region.is_empty()
                && entry.max_end > region.start()
                && entry.min_start < region.end()
        })?;
        Some(entry.size.saturating_add(entry.count.saturating_mul(8)))
    }

    /// Load and validate one page selected by `query_pages`.
    pub fn load_page_with_limit(
        &mut self,
        id: usize,
        bytes: usize,
    ) -> Result<PersistentIndex, Error> {
        if id == 0 || id >= self.entries.len() {
            return Err(invalid("invalid section page ID"));
        }
        self.load_entry(id, bytes)
    }

    /// Upper bound for a single-block contig and its validation scratch.
    pub fn contig_load_bound(&self, contig: &str) -> Option<usize> {
        let range = self.contig_pages(contig);
        if range.len() != 1 {
            return None;
        }
        let entry = &self.entries[range.start];
        Some(entry.size.saturating_add(entry.count.saturating_mul(8)))
    }

    /// Load a validated single-page contig snapshot.
    /// Use `query_pages` for a paged contig with several snapshots.
    pub fn load(&mut self, contig: &str) -> Result<Option<PersistentIndex>, Error> {
        self.load_with_limit(contig, usize::MAX)
    }

    /// Limit the additional memory used for this snapshot and its scratch.
    pub fn load_with_limit(
        &mut self,
        contig: &str,
        bytes: usize,
    ) -> Result<Option<PersistentIndex>, Error> {
        let range = self.contig_pages(contig);
        match range.len() {
            0 => Ok(None),
            1 => self.load_entry(range.start, bytes).map(Some),
            _ => Err(invalid("contig has multiple pages; use a regional query")),
        }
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
        if self.paged {
            let minimum = read_u64(index.record_row(0), 0);
            let last = read_u64(index.record_row(index.record_count() - 1), 0);
            let root = index.record_count() / 2;
            let maximum = read_u64(index.record_row(root), 16);
            if (minimum, last, maximum) != (entry.min_start, entry.last_start, entry.max_end) {
                return Err(invalid(
                    "section page bounds do not match the record geometry",
                ));
            }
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
