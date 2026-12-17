//! Completed rows waiting for earlier targets, addressed by input ordinal.

use crate::cli::{Error, Output, invalid};
use std::{
    fs::File,
    io::{self, BufWriter, Read, Seek, SeekFrom, Write},
};

const BUFFER: usize = 4096;
const SLOT: u64 = 16;
// The two writers and the fixed copy buffer used by io::copy.
pub(super) const BUFFER_BYTES: usize = 2 * BUFFER + 8192;

pub(super) struct Ready {
    ordinal: u64,
    index: BufWriter<File>,
    index_position: u64,
    data: BufWriter<File>,
    end: u64,
    index_bytes: u64,
}

impl Ready {
    pub(super) fn new(ordinal: u64) -> Result<Self, Error> {
        Ok(Self {
            ordinal,
            index: BufWriter::with_capacity(BUFFER, tempfile::tempfile()?),
            index_position: 0,
            data: BufWriter::with_capacity(BUFFER, tempfile::tempfile()?),
            end: 0,
            index_bytes: 0,
        })
    }

    fn locate(&mut self, ordinal: u64) -> Result<(), Error> {
        let position = (ordinal - self.ordinal)
            .checked_mul(SLOT)
            .ok_or_else(|| invalid("coverage spill index overflow"))?;
        if position != self.index_position {
            self.index.seek(SeekFrom::Start(position))?;
            self.index_position = position;
        }
        Ok(())
    }

    pub(super) fn push(
        &mut self,
        ordinal: u64,
        render: impl FnOnce(Output<'_>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let start = self.end;
        render(&mut CountBytes {
            writer: &mut self.data,
            offset: &mut self.end,
        })?;
        self.locate(ordinal)?;
        let mut slot = [0; SLOT as usize];
        slot[..8].copy_from_slice(&start.to_le_bytes());
        slot[8..].copy_from_slice(&(self.end - start).to_le_bytes());
        self.index.write_all(&slot)?;
        self.index_bytes = self.index_bytes.saturating_add(SLOT);
        self.index_position += SLOT;
        Ok(())
    }

    pub(super) fn drain(
        &mut self,
        ordinals: std::ops::Range<u64>,
        out: Output<'_>,
    ) -> Result<(), Error> {
        if ordinals.is_empty() {
            return Ok(());
        }
        self.locate(ordinals.start)?;
        self.index.flush()?;
        self.data.flush()?;
        for _ in ordinals {
            let mut slot = [0; SLOT as usize];
            self.index.get_mut().read_exact(&mut slot)?;
            self.index_position += SLOT;
            let offset = u64::from_le_bytes(slot[..8].try_into().unwrap());
            let length = u64::from_le_bytes(slot[8..].try_into().unwrap());
            if length != 0 {
                let data = self.data.get_mut();
                data.seek(SeekFrom::Start(offset))?;
                if io::copy(&mut data.take(length), out)? != length {
                    return Err(invalid("truncated coverage spill output"));
                }
            }
        }
        self.data.get_mut().seek(SeekFrom::Start(self.end))?;
        Ok(())
    }
    pub(super) fn bytes(&self) -> u64 {
        self.end.saturating_add(self.index_bytes)
    }
}

struct CountBytes<'a> {
    writer: &'a mut BufWriter<File>,
    offset: &'a mut u64,
}

impl Write for CountBytes<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let n = self.writer.write(bytes)?;
        *self.offset = self
            .offset
            .checked_add(n as u64)
            .ok_or_else(|| io::Error::other("coverage spill file offset overflow"))?;
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.writer.flush()
    }
}
