//! Shared accounting for managed allocations. Estimates exclude allocator and OS overhead.
use crate::Error;
use std::sync::{Arc, Mutex};

#[derive(Clone, Copy, Debug)]
pub enum Class {
    Index,
    Active,
    Scratch,
}

#[derive(Default, Debug, Clone, Copy)]
pub struct Usage {
    pub limit: usize,
    pub peak: usize,
    pub peaks: [usize; 3],
    current: [usize; 3],
}

#[derive(Clone, Debug)]
pub struct Pool(Arc<Mutex<Usage>>);

impl Default for Pool {
    fn default() -> Self {
        Self::new(usize::MAX)
    }
}

impl Pool {
    pub fn new(limit: usize) -> Self {
        Self(Arc::new(Mutex::new(Usage {
            limit,
            ..Usage::default()
        })))
    }
    pub fn usage(&self) -> Usage {
        *self.0.lock().unwrap()
    }
    pub fn available(&self) -> usize {
        let usage = self.usage();
        usage.limit - usage.current.iter().sum::<usize>()
    }
    pub fn reserve(&self, class: Class, bytes: usize) -> Result<Reservation, Error> {
        let mut lease = self.empty(class);
        lease.resize(bytes)?;
        Ok(lease)
    }
    pub fn empty(&self, class: Class) -> Reservation {
        Reservation {
            pool: self.clone(),
            class,
            bytes: 0,
        }
    }
}

/// One live allocation or collection. The charge is released on all exit paths.
#[derive(Debug)]
pub struct Reservation {
    pool: Pool,
    class: Class,
    bytes: usize,
}

impl Reservation {
    pub fn grow(&mut self, additional: usize) -> Result<(), Error> {
        let bytes = self.bytes.checked_add(additional).ok_or_else(exceeded)?;
        self.resize(bytes)
    }
    pub fn resize(&mut self, bytes: usize) -> Result<(), Error> {
        if self.bytes == bytes {
            return Ok(());
        }
        let mut usage = self.pool.0.lock().unwrap();
        let other = usage.current.iter().sum::<usize>() - self.bytes;
        if bytes > usage.limit - other {
            return Err(exceeded());
        }
        let i = self.class as usize;
        usage.current[i] = usage.current[i] - self.bytes + bytes;
        usage.peaks[i] = usage.peaks[i].max(usage.current[i]);
        usage.peak = usage.peak.max(other + bytes);
        self.bytes = bytes;
        Ok(())
    }
}
fn exceeded() -> Error {
    Error::Invalid("live managed allocations exceed --memory-limit".into())
}
impl Drop for Reservation {
    fn drop(&mut self) {
        if self.bytes > 0 {
            let mut usage = self.pool.0.lock().unwrap();
            usage.current[self.class as usize] -= self.bytes;
        }
    }
}
