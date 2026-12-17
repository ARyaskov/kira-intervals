use super::*;
use std::io::BufWriter;

const MAGIC: &str = "KIRA-VARIANT-EXTENTS-1";
const BLOCK_RECORDS: usize = 256;

#[derive(Debug)]
pub(super) struct Block<'a> {
    pub offset: u64,
    pub count: usize,
    pub name: &'a str,
    start: u64,
    end: u64,
}

pub(super) struct Index {
    rows: String,
    _held: Reservation,
}

impl Index {
    /// A missing, stale, malformed, or unaffordable sidecar cannot suppress matches.
    pub fn open(args: &Args, path: &str, source: &std::fs::File) -> Option<Self> {
        let mut file = std::fs::File::open(path).ok()?;
        let size = usize::try_from(file.metadata().ok()?.len()).ok()?;
        let held = args
            .memory()
            .reserve(Class::Index, size.checked_add(1)?)
            .ok()?;
        let mut bytes = Vec::new();
        bytes.try_reserve_exact(size).ok()?;
        bytes.resize(size, 0);
        file.read_exact(&mut bytes).ok()?;
        if file.read(&mut [0]).ok()? != 0 {
            return None;
        }
        let mut text = String::from_utf8(bytes).ok()?;
        let (header, tail) = text.split_once('\n')?;
        let (magic, identity) = header.split_once('\t')?;
        if magic != MAGIC || identity != source_identity(source).ok()? {
            return None;
        }
        let (rows, checksum) = tail.strip_suffix('\n')?.rsplit_once('\n')?;
        if u32::from_str_radix(checksum, 16).ok()? != crc32fast::hash(rows.as_bytes()) {
            return None;
        }
        let mut previous = None;
        for line in rows.lines() {
            let block = parse(line)?;
            if previous.is_some_and(|offset| block.offset <= offset) {
                return None;
            }
            previous = Some(block.offset);
        }
        let start = header.len() + 1;
        let end = start + rows.len();
        text.truncate(end);
        text.drain(..start);
        Some(Self {
            rows: text,
            _held: held,
        })
    }

    pub fn matching<'a>(&'a self, regions: &'a Regions) -> impl Iterator<Item = Block<'a>> {
        self.rows
            .lines()
            .map(|line| parse(line).expect("validated offset directory"))
            .filter(|block| {
                regions.get(block.name).is_some_and(|spans| {
                    overlap_any(
                        spans,
                        Interval::new(block.start, block.end).expect("validated block extent"),
                    )
                })
            })
    }
}

fn parse(line: &str) -> Option<Block<'_>> {
    let mut fields = line.split('\t');
    let name = fields.next()?;
    let offset = fields.next()?.parse().ok()?;
    let count = fields.next()?.parse().ok()?;
    let start = fields.next()?.parse().ok()?;
    let end = fields.next()?.parse().ok()?;
    if !name.is_empty()
        && (1..=BLOCK_RECORDS).contains(&count)
        && start < end
        && fields.next().is_none()
    {
        Some(Block {
            name,
            offset,
            count,
            start,
            end,
        })
    } else {
        None
    }
}

pub(super) struct Builder {
    output: BufWriter<std::fs::File>,
    temp: tempfile::TempPath,
    identity: String,
    checksum: crc32fast::Hasher,
    block: Option<Pending>,
    row: String,
}

struct Pending {
    name: String,
    offset: u64,
    count: usize,
    start: u64,
    end: u64,
}

impl Builder {
    pub fn new(args: &Args, path: &str, source: &std::fs::File) -> Result<Self, Error> {
        if path == "-"
            || args.get("--stats-file").is_some_and(|stats| {
                destination(stats)
                    .ok()
                    .zip(destination(path).ok())
                    .is_some_and(|(a, b)| a == b)
            })
        {
            return Err(invalid(
                "variant index output must differ from diagnostics and stdout",
            ));
        }
        let target = destination(path)?;
        let (file, temp) =
            tempfile::NamedTempFile::new_in(target.parent().unwrap_or(Path::new(".")))?
                .into_parts();
        let identity = source_identity(source)?;
        let mut output = BufWriter::with_capacity(args.buffer()?, file);
        writeln!(output, "{MAGIC}\t{identity}")?;
        Ok(Self {
            output,
            temp,
            identity,
            checksum: crc32fast::Hasher::new(),
            block: None,
            row: String::new(),
        })
    }

    pub fn push(&mut self, name: &str, offset: u64, span: Interval) -> Result<(), Error> {
        if name.is_empty() || name.contains(['\t', '\r', '\n']) {
            return Err(invalid("invalid variant index reference name"));
        }
        if self
            .block
            .as_ref()
            .is_some_and(|block| block.count == BLOCK_RECORDS || block.name != name)
        {
            self.flush_block()?;
        }
        let block = self.block.get_or_insert_with(|| Pending {
            name: name.to_owned(),
            offset,
            count: 0,
            start: span.start(),
            end: span.end(),
        });
        block.count += 1;
        block.start = block.start.min(span.start());
        block.end = block.end.max(span.end());
        Ok(())
    }

    fn flush_block(&mut self) -> Result<(), Error> {
        use std::fmt::Write as _;
        if let Some(block) = self.block.take() {
            self.row.clear();
            writeln!(
                self.row,
                "{}\t{}\t{}\t{}\t{}",
                block.name, block.offset, block.count, block.start, block.end
            )
            .map_err(|_| invalid("cannot format variant index entry"))?;
            self.checksum.update(self.row.as_bytes());
            self.output.write_all(self.row.as_bytes())?;
        }
        Ok(())
    }

    pub fn finish(mut self, target: &str, source: &std::fs::File) -> Result<(), Error> {
        self.flush_block()?;
        // The leading separator permits an empty directory without a special checksum format.
        writeln!(self.output, "\n{:08x}", self.checksum.finalize())?;
        self.output.flush()?;
        if self.identity != source_identity(source)? {
            return Err(invalid(
                "variant source changed while building extent index",
            ));
        }
        self.temp
            .persist_noclobber(target)
            .map_err(|error| error.error)?;
        Ok(())
    }
}

fn destination(path: &str) -> std::io::Result<std::path::PathBuf> {
    let path = Path::new(path);
    let name = path
        .file_name()
        .ok_or_else(|| std::io::Error::other("invalid variant index output path"))?;
    let parent = path
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    Ok(parent.canonicalize()?.join(name))
}

#[cfg(unix)]
fn source_identity(source: &std::fs::File) -> Result<String, Error> {
    use std::os::unix::fs::MetadataExt;
    let m = source.metadata()?;
    Ok(format!(
        "unix:{}:{}:{}:{}:{}:{}:{}",
        m.dev(),
        m.ino(),
        m.len(),
        m.mtime(),
        m.mtime_nsec(),
        m.ctime(),
        m.ctime_nsec()
    ))
}

#[cfg(not(unix))]
fn source_identity(source: &std::fs::File) -> Result<String, Error> {
    // On hosts without a change-time and inode pair, verify all compressed bytes.
    let mut reader = std::io::BufReader::new(source.try_clone()?);
    use std::io::{Seek, SeekFrom};
    let prior = reader.stream_position()?;
    reader.seek(SeekFrom::Start(0))?;
    let mut checksum = crc32fast::Hasher::new();
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        checksum.update(buf);
        let consumed = buf.len();
        reader.consume(consumed);
    }
    reader.seek(SeekFrom::Start(prior))?;
    Ok(format!(
        "crc32:{}:{:08x}",
        source.metadata()?.len(),
        checksum.finalize()
    ))
}
