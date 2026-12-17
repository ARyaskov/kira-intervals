//! The caller decodes input and drains a bounded FIFO. Workers never
//! share an output handle. Oversized results roll over to temporary files.
use super::*;
use std::{
    collections::VecDeque,
    io::{self, Seek},
    thread::{self, ScopedJoinHandle},
};
use tempfile::SpooledTempFile;

type Pending<'a> = ScopedJoinHandle<'a, Result<SpooledTempFile, Error>>;

fn drain(args: &Args, job: Pending<'_>, out: Output<'_>) -> Result<(), Error> {
    let mut result = job
        .join()
        .map_err(|_| invalid("parallel worker panicked"))??;
    if result.is_rolled() {
        args.record_spill(result.seek(std::io::SeekFrom::End(0))?);
    }
    result.rewind()?;
    io::copy(&mut result, out)?;
    Ok(())
}

pub(super) fn ordered<T: Send>(
    args: &Args,
    available: usize,
    max_rows: usize,
    rows: impl Iterator<Item = Result<T, Error>>,
    cost: impl Fn(&T) -> (usize, usize),
    render: impl Fn(T, Output<'_>, usize) -> Result<(), Error> + Sync,
    out: Output<'_>,
) -> Result<(), Error> {
    let available = available.min(args.memory().available());
    let workers = args.threads.min(available / (64 * 1024));
    if workers < 2 {
        for row in rows {
            render(row?, out, available)?;
        }
        return Ok(());
    }
    // One extra slot belongs to the decoder. Leave half of each worker
    // slot for query scratch and one quarter for spool capacity growth.
    let slot = available / (workers + 1);
    let input = (slot / 4).min(1024 * 1024);
    let spool = (slot / 16).min(512 * 1024);
    let write_buffer = (slot / 8).min(32 * 1024);
    let scratch = slot / 2;
    // Worker slots include a bounded input chunk, spool growth and a writer.
    // Query scratch is reserved by its owner while the job is running.
    let _queues = args.memory().reserve(
        Class::Active,
        input * (workers + 1) + (2 * spool + write_buffer) * workers,
    )?;
    thread::scope(|scope| {
        let mut pending = VecDeque::new();
        let render = &render;
        let submit = |chunk: Vec<T>| {
            thread::Builder::new().spawn_scoped(scope, move || {
                let mut output =
                    io::BufWriter::with_capacity(write_buffer, SpooledTempFile::new(spool));
                for row in chunk {
                    render(row, &mut output, scratch)?;
                }
                output.flush()?;
                Ok(output.into_inner().map_err(|err| err.into_error())?)
            })
        };
        let mut chunk = Vec::new();
        let mut used = 0;
        for row in rows {
            let row = match row {
                Ok(row) => row,
                Err(error) => {
                    while let Some(job) = pending.pop_front() {
                        drain(args, job, out)?;
                    }
                    for row in chunk {
                        render(row, out, available)?;
                    }
                    return Err(error);
                }
            };
            let (heap, needed) = cost(&row);
            let bytes = heap.saturating_add(2 * size_of::<T>());
            if !chunk.is_empty()
                && (bytes > input - used || needed > scratch || chunk.len() >= max_rows)
            {
                if pending.len() == workers {
                    drain(args, pending.pop_front().unwrap(), out)?;
                }
                pending.push_back(submit(std::mem::take(&mut chunk))?);
                used = 0;
            }
            if bytes > input || needed > scratch {
                while let Some(job) = pending.pop_front() {
                    drain(args, job, out)?;
                }
                render(row, out, available)?;
            } else {
                used += bytes;
                chunk.push(row);
            }
        }
        if !chunk.is_empty() {
            if pending.len() == workers {
                drain(args, pending.pop_front().unwrap(), out)?;
            }
            pending.push_back(submit(chunk)?);
        }
        for job in pending {
            drain(args, job, out)?;
        }
        Ok(())
    })
}
