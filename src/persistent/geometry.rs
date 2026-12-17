//! Optional block and numeric projections stored after the KINT text section.
use super::*;

pub(super) const VERSION: u16 = 5;
pub(super) const HEADER_TRAILER: usize = 16;
const ROW: usize = 32;
const BLOCK: usize = 16;
pub(super) const MISSING: u64 = 0x7ff8_0000_0000_0000;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(super) struct Options {
    pub(super) split: bool,
    pub(super) numeric: Option<usize>,
}

impl Options {
    pub(super) fn enabled(self) -> bool {
        self.split || self.numeric.is_some()
    }

    pub(super) fn encode(self, header: &mut Vec<u8>) -> Result<(), Error> {
        header.extend_from_slice(&u64::from(self.split).to_le_bytes());
        let numeric = self.numeric.map_or(Ok(0), |column| add(column, 1))?;
        header.extend_from_slice(&(numeric as u64).to_le_bytes());
        Ok(())
    }

    pub(super) fn write(
        self,
        out: &mut ChecksummedWriter<'_, impl Write>,
        format: Format,
        rows: &[(usize, &Record)],
    ) -> Result<(), Error> {
        let parts = |row: &Record| {
            if self.split && !row.interval.is_empty() {
                crate::formats::split_blocks(row, format)
            } else {
                Ok(Vec::new())
            }
        };
        let mut first = 0;
        for (_, row) in rows {
            let blocks = parts(row)?;
            let length = block_length(row.interval, blocks.iter().copied().map(Ok))?;
            let value = numeric(self.numeric, &row.payload).map_or(MISSING, f64::to_bits);
            for word in [first as u64, blocks.len() as u64, length, value] {
                out.write(&word.to_le_bytes())?;
            }
            first = add(first, blocks.len())?;
        }
        if self.split {
            for (_, row) in rows {
                for block in parts(row)? {
                    out.write(&block.start().to_le_bytes())?;
                    out.write(&block.end().to_le_bytes())?;
                }
            }
        }
        Ok(())
    }
}

fn block_length(
    span: Interval,
    blocks: impl Iterator<Item = Result<Interval, Error>>,
) -> Result<u64, Error> {
    let mut previous = span.start();
    let mut length = 0;
    for block in blocks {
        let block = block?;
        if block.is_empty() || block.start() < previous || block.end() > span.end() {
            return Err(invalid("invalid or unordered geometry block coordinates"));
        }
        previous = block.end();
        length += block.len();
    }
    Ok(length)
}

pub(super) fn numeric(column: Option<usize>, payload: &str) -> Option<f64> {
    payload
        .split('\t')
        .nth(column?)?
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
}

pub(super) struct Geometry {
    options: Options,
    table: usize,
    blocks: usize,
    block_count: usize,
}

impl Geometry {
    pub(super) fn decode(
        bytes: &[u8],
        base_header: usize,
        layout: Layout,
        n: usize,
    ) -> Result<Self, Error> {
        let header = bytes
            .get(base_header..layout.directory)
            .ok_or_else(|| invalid("truncated geometry header"))?;
        let split = match read_u64(header, 0) {
            0 => false,
            1 => true,
            _ => return Err(invalid("unknown geometry flags")),
        };
        let numeric = read_size(header, 8)?.checked_sub(1);
        let options = Options { split, numeric };
        if !options.enabled() {
            return Err(invalid("missing geometry projections"));
        }
        let table = layout.size;
        let blocks = add(table, multiply(n, ROW)?)?;
        let bytes_after = bytes
            .len()
            .checked_sub(blocks)
            .ok_or_else(|| invalid("truncated geometry records"))?;
        if !bytes_after.is_multiple_of(BLOCK) || (!split && bytes_after != 0) {
            return Err(invalid("invalid geometry block section length"));
        }
        Ok(Self {
            options,
            table,
            blocks,
            block_count: bytes_after / BLOCK,
        })
    }

    pub(super) fn has_blocks(&self) -> bool {
        self.options.split
    }

    pub(super) fn numeric_column(&self) -> Option<usize> {
        self.options.numeric
    }

    fn row<'a>(&self, bytes: &'a [u8], id: usize) -> &'a [u8] {
        let offset = self.table + id * ROW;
        &bytes[offset..offset + ROW]
    }

    fn block(&self, bytes: &[u8], id: usize) -> Result<Interval, Error> {
        let offset = self.blocks + id * BLOCK;
        Interval::new(read_u64(bytes, offset), read_u64(bytes, offset + 8))
    }

    pub(super) fn validate(
        &self,
        bytes: &[u8],
        id: usize,
        next: &mut usize,
        span: Interval,
        payload: &str,
        format: Format,
    ) -> Result<(), Error> {
        let row = self.row(bytes, id);
        let first = read_size(row, 0)?;
        let count = read_size(row, 8)?;
        let end = add(first, count)?;
        if first != *next || end > self.block_count || (!self.options.split && count != 0) {
            return Err(invalid(
                "geometry block records do not partition the block section",
            ));
        }
        if self.options.split {
            let mut actual = first;
            if !span.is_empty() {
                crate::formats::visit_split_geometry(span, payload, format, |part| {
                    if actual == end || self.block(bytes, actual)? != part {
                        return Err(invalid("stored block projection differs from record"));
                    }
                    actual += 1;
                    Ok(())
                })?;
            }
            if actual != end {
                return Err(invalid("stored block projection differs from record"));
            }
        }
        let length = block_length(span, (first..end).map(|id| self.block(bytes, id)))?;
        if length != read_u64(row, 16) {
            return Err(invalid("invalid stored geometry block length"));
        }
        if numeric(self.options.numeric, payload).map_or(MISSING, f64::to_bits) != read_u64(row, 24)
        {
            return Err(invalid("stored numeric projection differs from record"));
        }
        *next = end;
        Ok(())
    }

    pub(super) fn validate_end(&self, count: usize) -> Result<(), Error> {
        if count != self.block_count {
            return Err(invalid("unreferenced geometry blocks"));
        }
        Ok(())
    }

    pub(super) fn numeric(&self, bytes: &[u8], id: usize) -> Option<f64> {
        let value = read_u64(self.row(bytes, id), 24);
        (value != MISSING).then(|| f64::from_bits(value))
    }

    pub(super) fn block_length(&self, bytes: &[u8], id: usize) -> Option<u64> {
        self.has_blocks().then(|| read_u64(self.row(bytes, id), 16))
    }

    pub(super) fn view<'a>(&self, bytes: &'a [u8], id: usize) -> Option<StoredBlocks<'a>> {
        let length = self.block_length(bytes, id)?;
        let row = self.row(bytes, id);
        let first = read_u64(row, 0) as usize;
        let count = read_u64(row, 8) as usize;
        let offset = self.blocks + first * BLOCK;
        Some(StoredBlocks {
            bytes: &bytes[offset..offset + count * BLOCK],
            length,
        })
    }
}

/// A borrowed, checked sequence of blocks in a persistent index.
#[derive(Clone, Copy)]
pub struct StoredBlocks<'a> {
    bytes: &'a [u8],
    length: u64,
}

impl StoredBlocks<'_> {
    /// Number of reference bases in this projection.
    pub fn length(self) -> u64 {
        self.length
    }

    /// Visit cached blocks without allocating or copying a block vector.
    pub fn iter(self) -> impl ExactSizeIterator<Item = Interval> {
        self.iter_from(0)
    }

    /// Skip the disjoint prefix ending at or before the given coordinate.
    pub fn iter_from(self, coordinate: u64) -> impl ExactSizeIterator<Item = Interval> {
        let mut lo = 0;
        let mut hi = self.bytes.len() / BLOCK;
        while coordinate != 0 && lo < hi {
            let mid = midpoint(&(lo..hi));
            if read_u64(self.bytes, mid * BLOCK + 8) <= coordinate {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        let (blocks, []) = self.bytes[lo * BLOCK..].as_chunks::<BLOCK>() else {
            unreachable!("validated block width")
        };
        blocks.iter().map(|bytes| {
            Interval::new(read_u64(bytes, 0), read_u64(bytes, 8))
                .expect("blocks validated when opening KINT")
        })
    }
}
