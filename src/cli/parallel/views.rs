//! Transfer borrowed rows to workers in reusable text slabs.
use super::*;
use kira_intervals::{Strand, formats::RecordView};

#[derive(Default)]
struct Chunk {
    text: String,
    entries: Vec<PackedEntry>,
    previous_contig: Option<TextRange>,
}

#[derive(Clone, Copy)]
struct TextRange {
    start: u32,
    end: u32,
}

impl TextRange {
    fn get(self, text: &str) -> &str {
        &text[self.start as usize..self.end as usize]
    }
}

enum PackedEntry {
    Header(TextRange),
    Record {
        contig: TextRange,
        payload: TextRange,
        strand: Strand,
        interval: Interval,
    },
}

impl PackedEntry {
    fn view<'a>(&self, text: &'a str) -> EntryView<'a> {
        match self {
            Self::Header(line) => EntryView::Header(line.get(text)),
            Self::Record {
                contig,
                payload,
                strand,
                interval,
            } => EntryView::Record(RecordView {
                contig: contig.get(text),
                payload: payload.get(text),
                strand: *strand,
                interval: *interval,
            }),
        }
    }
}

impl Chunk {
    fn additional_text(&self, entry: &EntryView<'_>) -> usize {
        match entry {
            EntryView::Header(line) => line.len(),
            EntryView::Record(row) => {
                let same = self
                    .previous_contig
                    .is_some_and(|range| range.get(&self.text) == row.contig);
                row.payload.len() + if same { 0 } else { row.contig.len() }
            }
        }
    }

    /// Compute capacities before allocating, including both reused buffers.
    fn capacity_for(&self, entry: &EntryView<'_>, limit: usize) -> Option<(usize, usize)> {
        let text = self.text.len().checked_add(self.additional_text(entry))?;
        let entries = self.entries.len() + 1;
        let size = size_of::<PackedEntry>();
        let minimum_text = text.max(self.text.capacity());
        let minimum_entries = entries.max(self.entries.capacity());
        if minimum_text + minimum_entries * size > limit {
            return None;
        }
        let text_capacity = self
            .text
            .capacity()
            .saturating_mul(2)
            .max(8)
            .min(limit - minimum_entries * size)
            .max(minimum_text);
        let text_capacity = if text <= self.text.capacity() {
            self.text.capacity()
        } else {
            text_capacity
        };
        let entries_capacity = self
            .entries
            .capacity()
            .saturating_mul(2)
            .max(4)
            .min((limit - text_capacity) / size)
            .max(minimum_entries);
        let entries_capacity = if entries <= self.entries.capacity() {
            self.entries.capacity()
        } else {
            entries_capacity
        };
        Some((text_capacity, entries_capacity))
    }

    fn push(&mut self, entry: EntryView<'_>, capacities: (usize, usize)) -> Result<(), Error> {
        let (text_capacity, entries_capacity) = capacities;
        if text_capacity > self.text.capacity() {
            self.text
                .try_reserve_exact(text_capacity - self.text.len())
                .map_err(|_| invalid("cannot reserve worker text slab"))?;
        }
        if entries_capacity > self.entries.capacity() {
            self.entries
                .try_reserve_exact(entries_capacity - self.entries.len())
                .map_err(|_| invalid("cannot reserve worker row descriptors"))?;
        }
        fn append(text: &mut String, value: &str) -> TextRange {
            // The caller bounds each slab to at most one MiB.
            let start = text.len() as u32;
            text.push_str(value);
            TextRange {
                start,
                end: text.len() as u32,
            }
        }
        let entry = match entry {
            EntryView::Header(line) => PackedEntry::Header(append(&mut self.text, line)),
            EntryView::Record(row) => {
                let contig = self
                    .previous_contig
                    .filter(|range| range.get(&self.text) == row.contig)
                    .unwrap_or_else(|| append(&mut self.text, row.contig));
                self.previous_contig = Some(contig);
                PackedEntry::Record {
                    contig,
                    payload: append(&mut self.text, row.payload),
                    strand: row.strand,
                    interval: row.interval,
                }
            }
        };
        self.entries.push(entry);
        Ok(())
    }
}

/// Render prevalidated views using reusable text slabs and per-lane state.
/// The source callback keeps the current reader row borrowed on the caller.
/// A row that cannot fit into a slab is rendered after earlier rows drain.
pub(in crate::cli) fn ordered_views<S: Send>(
    args: &Args,
    limits: (usize, usize),
    source: impl FnOnce(&mut dyn FnMut(EntryView<'_>) -> Result<(), Error>) -> Result<(), Error>,
    scratch: usize,
    initialize: impl Fn() -> S + Sync,
    render: impl Fn(&mut S, EntryView<'_>, Output<'_>) -> Result<(), Error> + Sync,
    out: Output<'_>,
) -> Result<(), Error> {
    let (available, max_rows) = limits;
    let available = available.min(args.memory().available());
    let workers = args.threads.min(available / (64 * 1024));
    let mut caller = initialize();
    if workers < 2 || scratch > available / (2 * (workers + 1)) {
        return source(&mut |entry| render(&mut caller, entry, out));
    }
    let slot = available / (workers + 1);
    let input = (slot / 4).min(1024 * 1024);
    let spool = (slot / 16).min(512 * 1024);
    let buffer = (slot / 8).min(32 * 1024);
    let _queues = args.memory().reserve(
        Class::Active,
        input * (workers + 1) + (2 * spool + buffer + scratch) * workers + scratch,
    )?;
    thread::scope(|scope| {
        let mut scheduler = Scheduler::<Chunk, ()>::new();
        let mut chunk = Chunk::default();
        let initialize = &initialize;
        let render = &render;
        let mut target = max_rows.min(512);
        let dispatch = |scheduler: &mut Scheduler<Chunk, ()>,
                        chunk: &mut Chunk,
                        output: Output<'_>,
                        target: &mut usize,
                        admission: Duration|
         -> Result<(), Error> {
            let dispatched = Instant::now();
            let lane = if let Some(lane) = scheduler.idle.pop() {
                lane
            } else if scheduler.lanes.len() < workers {
                let lane = scheduler.lanes.len();
                scheduler.lanes.push(Worker::start(
                    scope,
                    move || {
                        (
                            initialize(),
                            io::BufWriter::with_capacity(buffer, SpooledTempFile::new(spool)),
                        )
                    },
                    move |(state, writer), mut chunk: Chunk| {
                        let started = Instant::now();
                        let rows = chunk.entries.len();
                        for entry in chunk.entries.drain(..) {
                            render(state, entry.view(&chunk.text), writer)?;
                        }
                        chunk.text.clear();
                        chunk.previous_contig = None;
                        writer.flush()?;
                        let output =
                            std::mem::replace(writer.get_mut(), SpooledTempFile::new(spool));
                        Ok(Rendered {
                            chunk,
                            output,
                            state: (),
                            rows,
                            duration: started.elapsed(),
                        })
                    },
                )?);
                lane
            } else {
                let lane = scheduler.pending.pop_front().expect("all lanes active");
                let result = scheduler.lanes[lane].receive()?;
                let render_duration = result.duration;
                let previous_rows = result.rows;
                scheduler.spare = drain(args, result, &mut |()| Ok(()), output)?;
                // Include caller admission (decode and pack) and dispatch
                // (wait and ordered output) in the adaptive target.
                if max_rows > 32 {
                    let worker_ns = render_duration.as_nanos() / previous_rows as u128;
                    let coordinator_ns =
                        (admission + dispatched.elapsed()).as_nanos() / chunk.entries.len() as u128;
                    let cost = worker_ns.max(coordinator_ns).max(1);
                    let desired = (2_000_000 / cost).clamp(32, max_rows as u128) as usize;
                    *target = (*target + desired) / 2;
                }
                lane
            };
            scheduler.lanes[lane].send(std::mem::replace(
                chunk,
                std::mem::take(&mut scheduler.spare),
            ))?;
            scheduler.pending.push_back(lane);
            Ok(())
        };
        let mut admission_start = Instant::now();
        let mut callback_failed = false;
        let input_result = source(&mut |entry| {
            let result = (|| {
                if !chunk.entries.is_empty()
                    && (chunk.entries.len() >= target
                        || chunk.capacity_for(&entry, input).is_none())
                {
                    dispatch(
                        &mut scheduler,
                        &mut chunk,
                        out,
                        &mut target,
                        admission_start.elapsed(),
                    )?;
                    admission_start = Instant::now();
                }
                if let Some(capacities) = chunk.capacity_for(&entry, input) {
                    chunk.push(entry, capacities)?;
                } else if let Some(capacities) = Chunk::default().capacity_for(&entry, input) {
                    // A reused slab can have capacities shaped by different rows.
                    chunk = Chunk::default();
                    chunk.push(entry, capacities)?;
                } else {
                    scheduler.drain(args, &mut |()| Ok(()), out)?;
                    render(&mut caller, entry, out)?;
                    admission_start = Instant::now();
                }
                Ok(())
            })();
            callback_failed = result.is_err();
            result
        });
        if callback_failed {
            return input_result;
        }
        if scheduler.lanes.is_empty() {
            for entry in &chunk.entries {
                render(&mut caller, entry.view(&chunk.text), out)?;
            }
        } else {
            if !chunk.entries.is_empty() {
                dispatch(
                    &mut scheduler,
                    &mut chunk,
                    out,
                    &mut target,
                    admission_start.elapsed(),
                )?;
            }
            scheduler.drain(args, &mut |()| Ok(()), out)?;
        }
        input_result
    })
}
