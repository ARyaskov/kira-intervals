//! Bounded command-scoped workers. The caller owns input decoding and
//! output ordering, and workers never share an output handle.
use super::*;
use std::{
    collections::VecDeque,
    io::{self, Seek},
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{
        atomic::{AtomicUsize, Ordering},
        mpsc::{self, Receiver, SyncSender},
    },
    thread::{self, Scope},
    time::{Duration, Instant},
};
use tempfile::SpooledTempFile;

static WORKERS_CREATED: AtomicUsize = AtomicUsize::new(0);

pub(super) fn workers_created() -> usize {
    WORKERS_CREATED.load(Ordering::Relaxed) + kira_intervals::algorithms::index_workers_created()
}

/// One job may be outstanding on each lane. Each lane owns its reusable state.
pub(super) struct Worker<T, R> {
    jobs: SyncSender<T>,
    results: Receiver<Result<R, Error>>,
}

impl<T: Send, R: Send> Worker<T, R> {
    pub(super) fn start<'scope, 'env, S: 'scope>(
        scope: &'scope Scope<'scope, 'env>,
        initialize: impl FnOnce() -> S + Send + 'scope,
        mut run: impl FnMut(&mut S, T) -> Result<R, Error> + Send + 'scope,
    ) -> Result<Self, Error>
    where
        T: 'scope,
        R: 'scope,
    {
        let (jobs, input) = mpsc::sync_channel(1);
        let (output, results) = mpsc::sync_channel(1);
        thread::Builder::new().spawn_scoped(scope, move || {
            let mut state = initialize();
            for job in input {
                let result = catch_unwind(AssertUnwindSafe(|| run(&mut state, job)))
                    .map_err(|_| invalid("parallel worker panicked"))
                    .and_then(|result| result);
                let failed = result.is_err();
                if output.send(result).is_err() || failed {
                    break;
                }
            }
        })?;
        WORKERS_CREATED.fetch_add(1, Ordering::Relaxed);
        Ok(Self { jobs, results })
    }

    pub(super) fn send(&self, job: T) -> Result<(), Error> {
        self.jobs
            .send(job)
            .map_err(|_| invalid("parallel worker stopped before receiving input"))
    }

    pub(super) fn receive(&self) -> Result<R, Error> {
        self.results
            .recv()
            .map_err(|_| invalid("parallel worker stopped before producing a result"))?
    }
}

struct Rendered<C, S> {
    chunk: C,
    output: SpooledTempFile,
    state: S,
    rows: usize,
    duration: Duration,
}

fn drain<C, S>(
    args: &Args,
    mut result: Rendered<C, S>,
    merge: &mut dyn FnMut(S) -> Result<(), Error>,
    out: Output<'_>,
) -> Result<C, Error> {
    merge(result.state)?;
    if result.output.is_rolled() {
        args.record_spill(result.output.seek(io::SeekFrom::End(0))?);
    }
    result.output.rewind()?;
    io::copy(&mut result.output, out)?;
    Ok(result.chunk)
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
    ordered_with_state(
        args,
        (available, max_rows),
        rows,
        cost,
        (|| (), |()| Ok(())),
        |(), row, out, budget| render(row, out, budget),
        out,
    )
}

pub(super) fn ordered_with_state<T: Send, S: Send>(
    args: &Args,
    limits: (usize, usize),
    rows: impl Iterator<Item = Result<T, Error>>,
    cost: impl Fn(&T) -> (usize, usize),
    reduce: (impl Fn() -> S + Sync, impl FnMut(S) -> Result<(), Error>),
    render: impl Fn(&mut S, T, Output<'_>, usize) -> Result<(), Error> + Sync,
    out: Output<'_>,
) -> Result<(), Error> {
    let (state, mut merge) = reduce;
    let (available, max_rows) = limits;
    let available = available.min(args.memory().available());
    let workers = args.threads.min(available / (64 * 1024));
    let serial = |row, out: Output<'_>, budget, merge: &mut dyn FnMut(S) -> Result<(), Error>| {
        let mut state = state();
        render(&mut state, row, out, budget)?;
        merge(state)
    };
    if workers < 2 {
        for row in rows {
            serial(row?, out, available, &mut merge)?;
        }
        return Ok(());
    }
    let slot = available / (workers + 1);
    let input = (slot / 4).min(1024 * 1024);
    let spool = (slot / 16).min(512 * 1024);
    let write_buffer = (slot / 8).min(32 * 1024);
    let scratch = slot / 2;
    let _queues = args.memory().reserve(
        Class::Active,
        input * (workers + 1) + (2 * spool + write_buffer) * workers,
    )?;
    thread::scope(|scope| {
        let mut scheduler = Scheduler::<Vec<T>, S>::new();
        let state = &state;
        let render = &render;
        let mut chunk = Vec::new();
        let mut used = 0;
        let mut target_rows = max_rows.min(512);
        let dispatch = |scheduler: &mut Scheduler<Vec<T>, S>,
                        chunk: &mut Vec<T>,
                        out: Output<'_>,
                        merge: &mut dyn FnMut(S) -> Result<(), Error>,
                        rows: &mut usize| {
            let Scheduler {
                lanes,
                pending,
                idle,
                spare,
            } = scheduler;
            let lane = if let Some(lane) = idle.pop() {
                lane
            } else if lanes.len() < workers {
                let lane = lanes.len();
                lanes.push(Worker::start(
                    scope,
                    move || io::BufWriter::with_capacity(write_buffer, SpooledTempFile::new(spool)),
                    move |writer, mut chunk: Vec<T>| {
                        let started = Instant::now();
                        let rows = chunk.len();
                        let mut state = state();
                        for row in chunk.drain(..) {
                            render(&mut state, row, writer, scratch)?;
                        }
                        writer.flush()?;
                        let output =
                            std::mem::replace(writer.get_mut(), SpooledTempFile::new(spool));
                        Ok(Rendered {
                            chunk,
                            output,
                            state,
                            rows,
                            duration: started.elapsed(),
                        })
                    },
                )?);
                lane
            } else {
                let lane: usize = pending.pop_front().expect("all lanes are active");
                let result = lanes[lane].receive()?;
                // Adjust the row target toward two milliseconds based on the
                // observed rendering cost. The byte and scratch bounds hold
                // regardless of the target.
                if max_rows > 32 {
                    let desired = (result.rows as u128 * 2_000_000
                        / result.duration.as_nanos().max(1))
                    .clamp(32, max_rows as u128) as usize;
                    *rows = (*rows + desired) / 2;
                }
                *spare = drain(args, result, merge, out)?;
                lane
            };
            lanes[lane].send(std::mem::replace(chunk, std::mem::take(spare)))?;
            pending.push_back(lane);
            Ok::<_, Error>(())
        };
        // Resume after serial oversized tasks with the same lanes.
        let mut rows = rows;
        loop {
            let mut deferred = None;
            for row in rows.by_ref() {
                let (bytes, needed) = match &row {
                    Ok(row) => {
                        let (heap, scratch) = cost(row);
                        (heap.saturating_add(2 * size_of::<T>()), scratch)
                    }
                    Err(_) => (usize::MAX, usize::MAX),
                };
                if !chunk.is_empty()
                    && (bytes > input - used || needed > scratch || chunk.len() >= target_rows)
                {
                    dispatch(
                        &mut scheduler,
                        &mut chunk,
                        out,
                        &mut merge,
                        &mut target_rows,
                    )?;
                    used = 0;
                }
                if bytes > input || needed > scratch {
                    deferred = Some(row);
                    break;
                }
                used += bytes;
                chunk.push(row?);
            }
            if let Some(row) = deferred {
                scheduler.drain(args, &mut merge, out)?;
                serial(row?, out, available, &mut merge)?;
            } else {
                break;
            }
        }
        if scheduler.lanes.is_empty() {
            for row in chunk {
                serial(row, out, available, &mut merge)?;
            }
            return Ok(());
        }
        if !chunk.is_empty() {
            dispatch(
                &mut scheduler,
                &mut chunk,
                out,
                &mut merge,
                &mut target_rows,
            )?;
        }
        scheduler.drain(args, &mut merge, out)
    })
}

struct Scheduler<C, S> {
    lanes: Vec<Worker<C, Rendered<C, S>>>,
    pending: VecDeque<usize>,
    idle: Vec<usize>,
    spare: C,
}

impl<C: Default + Send, S: Send> Scheduler<C, S> {
    fn new() -> Self {
        Self {
            lanes: Vec::new(),
            pending: VecDeque::new(),
            idle: Vec::new(),
            spare: C::default(),
        }
    }

    fn drain(
        &mut self,
        args: &Args,
        merge: &mut dyn FnMut(S) -> Result<(), Error>,
        out: Output<'_>,
    ) -> Result<(), Error> {
        for lane in self.pending.drain(..) {
            self.spare = drain(args, self.lanes[lane].receive()?, merge, out)?;
            self.idle.push(lane);
        }
        Ok(())
    }
}

mod views;
pub(super) use views::ordered_views;
