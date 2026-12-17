use super::*;
use std::{
    fs::{self, File},
    io::{BufReader, BufWriter, Read, Write},
    path::PathBuf,
};

pub(super) struct PairRecord {
    pub(super) name: String,
    pub(super) group: String,
    contig: String,
    pub(super) mate: u16,
    pub(super) locus: u32,
    pub(super) hits: Option<u32>,
    strand: Strand,
    blocks: Vec<Interval>,
}

impl PairRecord {
    pub(super) fn feature(&self) -> Result<Feature<'_>, Error> {
        let (start, end) = match (self.blocks.first(), self.blocks.last()) {
            (Some(first), Some(last)) => (first.start(), last.end()),
            _ => (0, 0),
        };
        Ok(Feature {
            contig: &self.contig,
            strand: self.strand,
            span: Interval::new(start, end)?,
            blocks: &self.blocks,
        })
    }

    fn write_to(&self, out: &mut impl Write) -> Result<(), Error> {
        let strand = match self.strand {
            Strand::Plus => 0,
            Strand::Minus => 1,
            Strand::Unknown => 2,
        };
        out.write_all(&[strand])?;
        out.write_all(&self.locus.to_le_bytes())?;
        out.write_all(&self.mate.to_le_bytes())?;
        out.write_all(&self.hits.unwrap_or(0).to_le_bytes())?;
        for value in [&self.name, &self.group, &self.contig] {
            put_count(out, value.len())?;
            out.write_all(value.as_bytes())?;
        }
        put_count(out, self.blocks.len())?;
        for interval in &self.blocks {
            out.write_all(&interval.start().to_le_bytes())?;
            out.write_all(&interval.end().to_le_bytes())?;
        }
        Ok(())
    }

    fn read_from(input: &mut impl Read, mut budget: usize) -> Result<Option<Self>, Error> {
        let mut tag = [0];
        if input.read(&mut tag)? == 0 {
            return Ok(None);
        }
        let strand = match tag {
            [0] => Strand::Plus,
            [1] => Strand::Minus,
            [2] => Strand::Unknown,
            _ => return Err(invalid("invalid fragment run strand")),
        };
        let locus = u32::from_le_bytes(read_array(input)?);
        let mate = u16::from_le_bytes(read_array(input)?);
        let hits = std::num::NonZeroU32::new(u32::from_le_bytes(read_array(input)?))
            .map(std::num::NonZeroU32::get);
        let name = read_string(input, &mut budget)?;
        let group = read_string(input, &mut budget)?;
        let contig = read_string(input, &mut budget)?;
        let count = read_count(input)?;
        if count > budget / size_of::<Interval>() {
            return Err(invalid("fragment run block count exceeds workspace"));
        }
        let mut blocks = Vec::with_capacity(count);
        for _ in 0..count {
            let start = u64::from_le_bytes(read_array(input)?);
            let end = u64::from_le_bytes(read_array(input)?);
            blocks.push(Interval::new(start, end)?);
        }
        Ok(Some(Self {
            name,
            group,
            contig,
            mate,
            locus,
            hits,
            strand,
            blocks,
        }))
    }
}

fn put_count(out: &mut impl Write, length: usize) -> Result<(), Error> {
    let length = u32::try_from(length).map_err(|_| invalid("fragment run field exceeds u32"))?;
    out.write_all(&length.to_le_bytes())?;
    Ok(())
}

fn read_array<const N: usize>(input: &mut impl Read) -> Result<[u8; N], Error> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}

fn read_count(input: &mut impl Read) -> Result<usize, Error> {
    Ok(u32::from_le_bytes(read_array(input)?) as usize)
}

fn read_string(input: &mut impl Read, budget: &mut usize) -> Result<String, Error> {
    let size = read_count(input)?;
    *budget = budget
        .checked_sub(size)
        .ok_or_else(|| invalid("fragment run string exceeds workspace"))?;
    let mut bytes = vec![0; size];
    input.read_exact(&mut bytes)?;
    String::from_utf8(bytes).map_err(|_| invalid("invalid UTF-8 in fragment run"))
}

/// External merge sort with bounded chunks and two inputs per merge pass.
pub(super) struct Runs {
    directory: tempfile::TempDir,
    count: usize,
    chunk: Vec<PairRecord>,
    used: usize,
    workspace: usize,
    block_limit: usize,
    buffer: usize,
}

impl Runs {
    pub(super) fn new(args: &Args, memory: &mut usize) -> Result<Self, Error> {
        let mut builder = tempfile::Builder::new();
        builder.prefix("kira-fragments-");
        let directory = match args.get("--tmp-dir") {
            Some(path) => builder.tempdir_in(path)?,
            None => builder.tempdir()?,
        };
        let workspace = *memory / 2;
        *memory -= workspace;
        Ok(Self {
            directory,
            count: 0,
            chunk: Vec::new(),
            used: 0,
            workspace,
            block_limit: workspace / 4,
            buffer: (workspace / 16).clamp(1, 64 * 1024).min(args.buffer()?),
        })
    }

    pub(super) fn push(
        &mut self,
        feature: Feature<'_>,
        name: &str,
        group: &str,
        mate: u16,
        hits: Option<u32>,
        locus: u32,
    ) -> Result<(), Error> {
        let cost = 2 * size_of::<PairRecord>()
            + name.len()
            + group.len()
            + feature.contig.len()
            + size_of_val(feature.blocks);
        if cost > self.block_limit {
            return Err(invalid(
                "fragment record exceeds external grouping workspace",
            ));
        }
        if self.used.saturating_add(cost) > self.workspace / 2 {
            self.spill()?;
        }
        self.chunk.push(PairRecord {
            name: name.to_owned(),
            group: group.to_owned(),
            contig: feature.contig.to_owned(),
            mate,
            locus,
            hits,
            strand: feature.strand,
            blocks: feature.blocks.to_vec(),
        });
        self.used += cost;
        Ok(())
    }

    fn path(&self, pass: usize, run: usize) -> PathBuf {
        self.directory.path().join(format!("{pass}-{run}"))
    }

    fn spill(&mut self) -> Result<(), Error> {
        if self.chunk.is_empty() {
            return Ok(());
        }
        self.chunk.sort_unstable_by(|a, b| a.name.cmp(&b.name));
        let mut out =
            BufWriter::with_capacity(self.buffer, File::create_new(self.path(0, self.count))?);
        for record in self.chunk.drain(..) {
            record.write_to(&mut out)?;
        }
        out.flush()?;
        self.count += 1;
        self.used = 0;
        Ok(())
    }

    pub(super) fn finish(
        mut self,
        args: &Args,
        memory: &mut usize,
        mut emit: impl FnMut(PairRecord, &mut usize) -> Result<(), Error>,
    ) -> Result<(), Error> {
        if self.count == 0 {
            self.chunk.sort_unstable_by(|a, b| a.name.cmp(&b.name));
            for record in self.chunk {
                emit(record, memory)?;
            }
        } else {
            self.spill()?;
            self.chunk = Vec::new();
            let mut runs = self.count;
            let mut pass = 0;
            while runs > 1 {
                for i in (0..runs).step_by(2) {
                    let left = self.path(pass, i);
                    let destination = self.path(pass + 1, i / 2);
                    if pass == 0 {
                        args.record_spill(fs::metadata(&left)?.len());
                    }
                    if i + 1 == runs {
                        fs::rename(left, destination)?;
                        continue;
                    }
                    let right = self.path(pass, i + 1);
                    if pass == 0 {
                        args.record_spill(fs::metadata(&right)?.len());
                    }
                    let mut out =
                        BufWriter::with_capacity(self.buffer, File::create_new(&destination)?);
                    self.merge(&left, &right, &mut out)?;
                    out.flush()?;
                    args.record_spill(out.get_ref().metadata()?.len());
                    fs::remove_file(left)?;
                    fs::remove_file(right)?;
                }
                pass += 1;
                runs = runs.div_ceil(2);
            }
            let path = self.path(pass, 0);
            if pass == 0 {
                args.record_spill(fs::metadata(&path)?.len());
            }
            let mut input = BufReader::with_capacity(self.buffer, File::open(path)?);
            while let Some(record) = PairRecord::read_from(&mut input, self.block_limit)? {
                emit(record, memory)?;
            }
        }
        *memory += self.workspace;
        Ok(())
    }

    fn merge(&self, left: &Path, right: &Path, out: &mut impl Write) -> Result<(), Error> {
        let mut a = BufReader::with_capacity(self.buffer, File::open(left)?);
        let mut b = BufReader::with_capacity(self.buffer, File::open(right)?);
        let mut first = PairRecord::read_from(&mut a, self.block_limit)?;
        let mut second = PairRecord::read_from(&mut b, self.block_limit)?;
        while let (Some(head), Some(tail)) = (&first, &second) {
            if head.name <= tail.name {
                head.write_to(out)?;
                first = PairRecord::read_from(&mut a, self.block_limit)?;
            } else {
                tail.write_to(out)?;
                second = PairRecord::read_from(&mut b, self.block_limit)?;
            }
        }
        let (last, mut input) = if first.is_some() {
            (first, a)
        } else {
            (second, b)
        };
        if let Some(last) = last {
            last.write_to(out)?;
            std::io::copy(&mut input, out)?;
        }
        Ok(())
    }
}
