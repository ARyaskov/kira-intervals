//! Random FASTA access using faidx byte geometry and optional BGZF checkpoints.
use super::*;
use std::{fs::File, io::BufReader};

pub(super) struct Indexed {
    file: File,
    lines: Vec<(u64, u64)>,
    checkpoints: Vec<(u64, u64)>,
    window: Vec<u8>,
    offset: u64,
}

fn checkpoints(path: &str, memory: &mut usize) -> Result<Vec<(u64, u64)>, Error> {
    let mut input = BufReader::new(
        File::open(format!("{path}.gzi"))
            .map_err(|e| invalid(format!("BGZF FASTA needs a .gzi index: {e}")))?,
    );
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
) -> Result<Reference, Error> {
    let mut file = File::open(path)?;
    let mut magic = [0; 2];
    file.read_exact(&mut magic)?;
    let checkpoints = if magic == [31, 139] {
        checkpoints(path, memory)?
    } else {
        Vec::new()
    };
    let mut contigs = Vec::new();
    let mut ids = BTreeMap::new();
    let mut lines = Vec::new();
    let mut input = BufReader::new(File::open(format!("{path}.fai"))?);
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
        let name = refs.canonical(fields.next().unwrap_or(""));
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
            .checked_sub(224 + 2 * name.len())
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
        lines.push((bases, width));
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
            file,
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
                let decoder = flate2::read::GzDecoder::new(&mut self.file);
                decoder.take(65537).read_to_end(&mut self.window)?;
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
        if at - self.offset >= self.window.len() as u64 {
            return Err(invalid("FAI offset outside sequence data"));
        }
        Ok(())
    }

    pub(super) fn read(
        &mut self,
        contig: &Contig,
        id: usize,
        mut start: u64,
        mut dest: &mut [u8],
    ) -> Result<(), Error> {
        let (bases, width) = self.lines[id];
        while !dest.is_empty() {
            // The final coordinate was checked at open time. Reuse the window
            // for adjoining lines and nearby queries, preserving input order.
            let column = start % bases;
            let at = contig.offset + (start / bases) * width + column;
            if at < self.offset || at - self.offset >= self.window.len() as u64 {
                self.refill(at)?;
            }
            let from = (at - self.offset) as usize;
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
