//! Random FASTA access using faidx byte geometry and optional BGZF checkpoints.
use super::*;
use kira_intervals::persistent::SourceFingerprint;
use std::{fs::File, io::BufReader};

pub(super) struct Indexed {
    file: BufReader<File>,
    lines: Vec<Geometry>,
    checkpoints: Vec<(u64, u64)>,
    window: Vec<u8>,
    offset: u64,
}

struct Geometry {
    name: String,
    bases: u64,
    width: u64,
    last: u64,
    checked: bool,
}

struct Fingerprints {
    fasta: SourceFingerprint,
    fai: SourceFingerprint,
    gzi: Option<SourceFingerprint>,
}

impl Fingerprints {
    fn read(path: &str) -> Result<Self, Error> {
        let mut source = BufReader::new(File::open(path)?).take(1025);
        let mut text = String::new();
        source.read_to_string(&mut text)?;
        let mut lines = text.lines();
        if text.len() > 1024 || lines.next() != Some("kira-fasta-fingerprint\t1") {
            return Err(invalid("invalid FASTA fingerprint manifest header"));
        }
        let mut parse = |kind| {
            let mut fields = lines.next()?.split('\t');
            if fields.next()? != kind {
                return None;
            }
            let bytes = fields.next()?.parse().ok()?;
            let hex = fields.next()?;
            if hex.len() != 8 || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
                return None;
            }
            let crc32 = u32::from_str_radix(hex, 16).ok()?;
            fields
                .next()
                .is_none()
                .then_some(SourceFingerprint { bytes, crc32 })
        };
        let error = || invalid("invalid FASTA fingerprint manifest entries");
        let fasta = parse("fasta").ok_or_else(error)?;
        let fai = parse("fai").ok_or_else(error)?;
        let gzi = parse("gzi");
        // parse consumes a line even when it fails. Check the count so an
        // invalid optional entry cannot be silently treated as absent.
        if lines.next().is_some() || text.lines().count() != 3 + usize::from(gzi.is_some()) {
            return Err(error());
        }
        Ok(Self { fasta, fai, gzi })
    }
}

fn verify(file: &mut File, expected: SourceFingerprint, kind: &str) -> Result<(), Error> {
    file.rewind()?;
    if SourceFingerprint::read(&mut *file)? != expected {
        return Err(invalid(format!(
            "{kind} fingerprint does not match the manifest"
        )));
    }
    file.rewind()?;
    Ok(())
}

fn checkpoints(file: File, memory: &mut usize) -> Result<Vec<(u64, u64)>, Error> {
    let mut input = BufReader::new(file);
    let mut number = || -> Result<u64, Error> {
        let mut bytes = [0; 8];
        input.read_exact(&mut bytes)?;
        Ok(u64::from_le_bytes(bytes))
    };
    let n = number()?;
    let size = n
        .checked_add(1)
        .and_then(|n| n.checked_mul(16))
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| invalid("invalid GZI size"))?;
    *memory = memory
        .checked_sub(size)
        .ok_or_else(|| invalid("GZI exceeds --memory-limit"))?;
    let mut points = vec![(0, 0)];
    for _ in 0..n {
        let compressed = number()?;
        let offset = number()?;
        let &(last, position) = points.last().unwrap();
        if compressed <= position || offset <= last || offset - last > 65536 {
            return Err(invalid("invalid GZI checkpoints"));
        }
        points.push((offset, compressed));
    }
    if !input.fill_buf()?.is_empty() {
        return Err(invalid("trailing GZI bytes"));
    }
    Ok(points)
}

pub(super) fn open(
    path: &str,
    refs: &ReferenceDictionary,
    memory: &mut usize,
    manifest_path: Option<&str>,
) -> Result<Reference, Error> {
    let mut file = File::open(path)?;
    let mut magic = [0; 2];
    file.read_exact(&mut magic)?;
    let compressed = magic == [31, 139];
    let manifest = manifest_path.map(Fingerprints::read).transpose()?;
    if let Some(manifest) = &manifest {
        if compressed != manifest.gzi.is_some() {
            return Err(invalid(
                "FASTA fingerprint manifest must list GZI exactly for BGZF input",
            ));
        }
        verify(&mut file, manifest.fasta, "FASTA")?;
    }
    let checkpoints = if compressed {
        let mut gzi = File::open(format!("{path}.gzi"))
            .map_err(|e| invalid(format!("BGZF FASTA needs a .gzi index: {e}")))?;
        if let Some(expected) = manifest.as_ref().and_then(|m| m.gzi) {
            verify(&mut gzi, expected, "GZI")?;
        }
        checkpoints(gzi, memory)?
    } else {
        Vec::new()
    };
    let mut contigs = Vec::new();
    let mut ids = BTreeMap::new();
    let mut lines = Vec::new();
    let mut fai = File::open(format!("{path}.fai"))?;
    if let Some(manifest) = manifest {
        verify(&mut fai, manifest.fai, "FAI")?;
    }
    let mut input = BufReader::new(fai);
    let mut line = String::new();
    loop {
        line.clear();
        let n = input.by_ref().take(65537).read_line(&mut line)?;
        if n == 0 {
            break;
        }
        if n > 65536 {
            return Err(invalid("FAI line too long"));
        }
        let mut fields = line.trim_end_matches(['\r', '\n']).split('\t');
        let source_name = fields.next().unwrap_or("");
        let name = refs.canonical(source_name);
        let mut number = || {
            fields
                .next()
                .and_then(|v| v.parse::<u64>().ok())
                .ok_or_else(|| invalid("invalid FAI column"))
        };
        let len = number()?;
        let offset = number()?;
        let bases = number()?;
        let width = number()?;
        if name.is_empty()
            || fields.next().is_some()
            || bases == 0
            || width < bases
            || width - bases > 2
            || (width == bases && len > bases)
            || offset == 0
        {
            return Err(invalid("invalid FASTA index geometry"));
        }
        let last = len.saturating_sub(1);
        let end = (last / bases)
            .checked_mul(width)
            .and_then(|v| v.checked_add(offset))
            .and_then(|v| v.checked_add(last % bases))
            .ok_or_else(|| invalid("FAI offset overflow"))?;
        if checkpoints.is_empty() && end >= file.metadata()?.len() {
            return Err(invalid("FAI exceeds FASTA length"));
        }
        *memory = memory
            .checked_sub(256 + 2 * name.len() + source_name.len())
            .ok_or_else(|| invalid("FAI exceeds --memory-limit"))?;
        if ids.insert(name.to_owned(), contigs.len()).is_some() {
            return Err(invalid("duplicate FASTA reference"));
        }
        refs.declare(name, Some(len), None)?;
        contigs.push(Contig {
            name: name.to_owned(),
            len,
            offset,
        });
        lines.push(Geometry {
            name: source_name.to_owned(),
            bases,
            width,
            last: end,
            checked: false,
        });
    }
    if contigs.is_empty() {
        return Err(invalid("empty FASTA index"));
    }
    let capacity = if checkpoints.is_empty() {
        (*memory / 4).min(SEQUENCE_BUFFER)
    } else {
        SEQUENCE_BUFFER + 1
    };
    *memory = memory
        .checked_sub(capacity)
        .filter(|_| capacity > 0)
        .ok_or_else(|| invalid("FAI window exceeds --memory-limit"))?;
    Ok(Reference {
        contigs,
        ids,
        data: SpooledTempFile::new(0),
        first_line_width: 0,
        indexed: Some(Indexed {
            file: BufReader::new(file),
            lines,
            checkpoints,
            window: Vec::with_capacity(capacity),
            offset: 0,
        }),
    })
}

impl Indexed {
    fn refill(&mut self, at: u64) -> Result<(), Error> {
        self.window.clear();
        if self.checkpoints.is_empty() {
            self.offset = at;
            self.file.seek(SeekFrom::Start(at))?;
            self.window.resize(self.window.capacity(), 0);
            let n = self.file.read(&mut self.window)?;
            self.window.truncate(n);
        } else {
            #[cfg(not(feature = "compression"))]
            return Err(invalid("BGZF FASTA requires compression support"));
            #[cfg(feature = "compression")]
            {
                let i = self.checkpoints.partition_point(|&(p, _)| p <= at) - 1;
                let (base, compressed) = self.checkpoints[i];
                self.offset = base;
                self.file.seek(SeekFrom::Start(compressed))?;
                let mut decoder = flate2::bufread::GzDecoder::new(&mut self.file);
                decoder.by_ref().take(65537).read_to_end(&mut self.window)?;
                let block_size = decoder
                    .header()
                    .and_then(|header| header.extra())
                    .and_then(bgzf_size)
                    .ok_or_else(|| invalid("indexed FASTA member is not a BGZF block"))?;
                let physical_end = decoder.into_inner().stream_position()?;
                if physical_end.checked_sub(compressed) != Some(block_size)
                    || self
                        .checkpoints
                        .get(i + 1)
                        .is_some_and(|&(_, next)| next != physical_end)
                {
                    return Err(invalid("BGZF block boundary and GZI disagree"));
                }
                if let Some(&(_, last_checkpoint)) = self.checkpoints.last()
                    && last_checkpoint == compressed
                    && !self.file.fill_buf()?.is_empty()
                {
                    // A .gzi can omit the empty EOF member, but must list
                    // every subsequent nonempty block.
                    let eof = flate2::bufread::GzDecoder::new(&mut self.file);
                    if eof.take(1).read(&mut [0])? != 0 || !self.file.fill_buf()?.is_empty() {
                        return Err(invalid("GZI omits a BGZF data block"));
                    }
                }
                if self.window.len() > 65536
                    || self
                        .checkpoints
                        .get(i + 1)
                        .is_some_and(|&(next, _)| next - base != self.window.len() as u64)
                {
                    return Err(invalid("BGZF block and GZI disagree"));
                }
            }
        }
        Ok(())
    }

    fn byte(&mut self, at: u64) -> Result<Option<u8>, Error> {
        if at < self.offset || at - self.offset >= self.window.len() as u64 {
            // Align plain-text reads so a backward scan shares each window.
            let start = if self.checkpoints.is_empty() {
                let width = self.window.capacity() as u64;
                at / width * width
            } else {
                at
            };
            self.refill(start)?;
        }
        Ok(usize::try_from(at - self.offset)
            .ok()
            .and_then(|index| self.window.get(index))
            .copied())
    }

    pub(super) fn validate_contig(&mut self, contig: &Contig, id: usize) -> Result<(), Error> {
        let geometry = &self.lines[id];
        if geometry.checked {
            return Ok(());
        }
        let (bases, width, last) = (geometry.bases, geometry.width, geometry.last);
        let stale = || invalid(format!("FAI and FASTA disagree for {:?}", contig.name));
        let mut head = contig.offset - 1;
        if self.byte(head)? != Some(b'\n') {
            return Err(stale());
        }
        while head > 0 && self.byte(head - 1)? != Some(b'\n') {
            head -= 1;
            if contig.offset - head > kira_intervals::formats::DEFAULT_MAX_LINE as u64 {
                return Err(stale());
            }
        }
        if self.byte(head)? != Some(b'>') {
            return Err(stale());
        }
        head += 1;
        while self.byte(head)?.is_some_and(|b| matches!(b, b' ' | b'\t')) {
            head += 1;
        }
        for i in 0..self.lines[id].name.len() {
            let expected = self.lines[id].name.as_bytes()[i];
            if self.byte(head)? != Some(expected) {
                return Err(stale());
            }
            head += 1;
        }
        if !self.byte(head)?.is_some_and(|b| b.is_ascii_whitespace()) {
            return Err(stale());
        }

        if contig.len > 0 {
            if !self.byte(contig.offset)?.is_some_and(sequence_byte)
                || !self.byte(last)?.is_some_and(sequence_byte)
            {
                return Err(stale());
            }
            if contig.len > bases {
                let separator = contig.offset.checked_add(bases).ok_or_else(stale)?;
                if (width - bases == 2 && self.byte(separator)? != Some(b'\r'))
                    || self.byte(separator.checked_add(width - bases - 1).ok_or_else(stale)?)?
                        != Some(b'\n')
                {
                    return Err(stale());
                }
            }
            let mut next = last.checked_add(1).ok_or_else(stale)?;
            if self.byte(next)? == Some(b'\r') {
                next = next.checked_add(1).ok_or_else(stale)?;
                if self.byte(next)? != Some(b'\n') {
                    return Err(stale());
                }
            }
            match self.byte(next)? {
                Some(b'\n') => {
                    next = next.checked_add(1).ok_or_else(stale)?;
                    // The sequential reader accepts blank lines between records.
                    while matches!(self.byte(next)?, Some(b'\r' | b'\n')) {
                        next = next.checked_add(1).ok_or_else(stale)?;
                    }
                    if !matches!(self.byte(next)?, None | Some(b'>')) {
                        return Err(stale());
                    }
                }
                None => {}
                _ => return Err(stale()),
            }
        }
        self.lines[id].checked = true;
        Ok(())
    }

    pub(super) fn read(
        &mut self,
        contig: &Contig,
        id: usize,
        mut start: u64,
        mut dest: &mut [u8],
    ) -> Result<(), Error> {
        let (bases, width) = (self.lines[id].bases, self.lines[id].width);
        while !dest.is_empty() {
            // The final coordinate was checked at open time. Reuse the window
            // for adjoining lines and nearby queries, preserving input order.
            let column = start % bases;
            let at = contig.offset + (start / bases) * width + column;
            if at < self.offset || at - self.offset >= self.window.len() as u64 {
                self.refill(at)?;
            }
            let from = usize::try_from(at - self.offset)
                .ok()
                .filter(|&pos| pos < self.window.len())
                .ok_or_else(|| invalid("FAI offset outside sequence data"))?;
            let n = (bases - column)
                .min(dest.len() as u64)
                .min((self.window.len() - from) as u64) as usize;
            let chunk = &self.window[from..from + n];
            if !chunk.iter().copied().all(sequence_byte) {
                return Err(invalid("invalid indexed bases or stale FAI"));
            }
            dest[..n].copy_from_slice(chunk);
            dest = &mut dest[n..];
            start += n as u64;
        }
        Ok(())
    }
}

#[cfg(feature = "compression")]
fn bgzf_size(mut extra: &[u8]) -> Option<u64> {
    while let [a, b, low, high, tail @ ..] = extra {
        let length = u16::from_le_bytes([*low, *high]) as usize;
        let (value, rest) = tail.split_at_checked(length)?;
        if [*a, *b] == *b"BC" {
            let value = <[u8; 2]>::try_from(value).ok()?;
            return Some(u64::from(u16::from_le_bytes(value)) + 1);
        }
        extra = rest;
    }
    None
}
