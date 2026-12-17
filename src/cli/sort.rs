use std::{
    cmp::Reverse,
    collections::{BinaryHeap, HashMap},
    fs::{self, File},
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    mem::size_of,
    ops::Range,
    path::{Path, PathBuf},
    thread::{self, Scope},
};

use kira_intervals::{
    Error,
    formats::{DEFAULT_MAX_LINE, Entry, open_text},
};

use super::{Args, Class, Output, check_stdin, invalid, parallel::Worker};

const MAX_FAN_IN: usize = 32;
const RUN_HEADER_BYTES: usize = 24;
type ContigOrder = HashMap<String, usize>;

#[derive(Eq, Ord, PartialEq, PartialOrd)]
struct Key {
    rank: usize,
    contig: String,
    start: u64,
}

struct SortRecord {
    key: Key,
    ordinal: usize,
    payload: String,
}

#[derive(Eq, Ord, PartialEq, PartialOrd)]
struct Head {
    key: Key,
    // Earlier runs contain earlier input records, also after a merge pass.
    run: usize,
    payload_len: u64,
}

struct Runs<'a> {
    args: &'a Args,
    directory: tempfile::TempDir,
    order: Option<&'a ContigOrder>,
    buffer: usize,
    line_limit: usize,
}

struct SortJob {
    path: PathBuf,
    records: Vec<SortRecord>,
}

type WrittenRun = (u64, Vec<SortRecord>);
struct SortWorkers {
    lanes: Vec<Worker<SortJob, WrittenRun>>,
    writer_memory: kira_intervals::memory::Reservation,
}

#[derive(Default)]
struct RunOutput(Option<File>);

impl Write for RunOutput {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.0.as_mut().expect("active sort run").write(bytes)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.as_mut().expect("active sort run").flush()
    }
}

pub(super) fn run(args: &Args, out: Output<'_>) -> Result<(), Error> {
    thread::scope(|scope| run_scoped(args, out, scope))
}

fn run_scoped<'scope, 'env>(
    args: &'env Args,
    out: Output<'_>,
    scope: &'scope Scope<'scope, 'env>,
) -> Result<(), Error> {
    let mut workers = SortWorkers {
        lanes: Vec::new(),
        writer_memory: args.memory().empty(Class::Scratch),
    };
    let external = match args.get("--algorithm").unwrap_or("auto") {
        "auto" => false,
        "external" => true,
        other => return Err(invalid(format!("unsupported sort algorithm {other:?}"))),
    };
    let input = args.input()?;
    let ordering_path = args.get("-g");
    check_stdin(std::iter::once(input).chain(ordering_path))?;
    let memory = args.budget.remaining;
    let buffer = args.buffer()?.min((memory / (MAX_FAN_IN * 4)).max(2));
    let mut working_memory = memory;
    let order = ordering_path
        .map(|path| load_order(args, path, buffer, &mut working_memory))
        .transpose()?;

    let target = working_memory / 2;
    let line_limit = memory.min(DEFAULT_MAX_LINE);
    let (reader, _) = args.reader(input, "--format")?;
    let mut chunk = Vec::new();
    let mut used = 0;
    let mut held = args.memory().empty(Class::Active);
    let mut longest_name = 0;
    let mut runs = None;
    let mut run_count = 0;
    let mut ordinal = 0usize;
    for entry in reader {
        let record = match entry? {
            Entry::Header(line) => {
                if args.has("-header") {
                    writeln!(out, "{line}")?;
                }
                continue;
            }
            Entry::Record(record) => record,
        };
        let rank = rank(order.as_ref(), &record.contig)?;
        let cost =
            2 * size_of::<SortRecord>() + record.contig.capacity() + record.payload.capacity();
        if cost > target {
            return Err(invalid(
                "sort record exceeds the managed chunk budget; raise --memory-limit",
            ));
        }
        if used > target - cost {
            if runs.is_none() {
                runs = Some(Runs::new(
                    args,
                    args.get("--tmp-dir"),
                    order.as_ref(),
                    buffer,
                    line_limit,
                )?);
            }
            run_count += runs
                .as_ref()
                .expect("sort spill directory has been created")
                .spill(run_count, &mut chunk, scope, &mut workers)?;
            used = 0;
        }
        longest_name = longest_name.max(record.contig.len());
        chunk.push(SortRecord {
            key: Key {
                rank,
                contig: record.contig,
                start: record.interval.start(),
            },
            ordinal,
            payload: record.payload,
        });
        used += cost;
        held.resize(used)?;
        ordinal = ordinal
            .checked_add(1)
            .ok_or_else(|| invalid("sort input has too many records"))?;
    }

    if chunk.is_empty() {
        return Ok(());
    }
    if external && runs.is_none() {
        runs = Some(Runs::new(
            args,
            args.get("--tmp-dir"),
            order.as_ref(),
            buffer,
            line_limit,
        )?);
    }
    if let Some(runs) = runs {
        run_count += runs.spill(run_count, &mut chunk, scope, &mut workers)?;
        drop(chunk);
        drop(held);
        let per_run = buffer + longest_name + 2 * size_of::<Head>() + size_of::<BufReader<File>>();
        let max_fan_in = (target / per_run).min(MAX_FAN_IN);
        if max_fan_in < 2 && run_count > 1 {
            return Err(invalid(
                "sort budget cannot hold two merge inputs; raise --memory-limit",
            ));
        }
        runs.finish(run_count, max_fan_in.max(2), out)
    } else {
        sort_chunk(&mut chunk);
        for record in chunk {
            writeln!(out, "{}", record.payload)?;
        }
        Ok(())
    }
}

fn load_order(
    args: &Args,
    path: &str,
    buffer: usize,
    budget: &mut usize,
) -> Result<ContigOrder, Error> {
    let mut reader = open_text(path, buffer)?;
    let mut order = ContigOrder::new();
    let mut line = String::new();
    loop {
        line.clear();
        let limit = (*budget).min(DEFAULT_MAX_LINE);
        let bytes = (&mut reader)
            .take((limit + 1) as u64)
            .read_line(&mut line)?;
        if bytes == 0 {
            return Ok(order);
        }
        if bytes > limit {
            return Err(invalid(
                "sort genome file exceeds the managed memory budget",
            ));
        }
        let Some(contig) = line.split_ascii_whitespace().next() else {
            continue;
        };
        if contig.starts_with('#') {
            continue;
        }
        let contig = args.references.canonical(contig);
        let position = order.len();
        if order.insert(contig.to_owned(), position).is_some() {
            return Err(invalid(format!(
                "duplicate contig {contig:?} in sort genome file"
            )));
        }
        *budget = budget
            .checked_sub(2 * size_of::<(String, usize)>() + contig.len())
            .ok_or_else(|| invalid("sort contig order exceeds the managed memory budget"))?;
    }
}

fn rank(order: Option<&ContigOrder>, contig: &str) -> Result<usize, Error> {
    order.map_or(Ok(0), |order| {
        order.get(contig).copied().ok_or_else(|| {
            invalid(format!(
                "contig {contig:?} is missing from the sort genome file"
            ))
        })
    })
}

fn sort_chunk(chunk: &mut [SortRecord]) {
    chunk.sort_unstable_by(|left, right| {
        (&left.key, left.ordinal).cmp(&(&right.key, right.ordinal))
    });
}

fn write_run(
    output: &mut BufWriter<RunOutput>,
    path: PathBuf,
    records: &mut [SortRecord],
) -> Result<u64, Error> {
    sort_chunk(records);
    output.get_mut().0 = Some(File::create_new(path)?);
    for record in records {
        write_header(output, &record.key, record.payload.len() as u64)?;
        output.write_all(record.payload.as_bytes())?;
    }
    output.flush()?;
    let file = output.get_mut().0.take().expect("active sort run");
    Ok(file.metadata()?.len())
}

impl<'a> Runs<'a> {
    fn new(
        args: &'a Args,
        tmp_dir: Option<&str>,
        order: Option<&'a ContigOrder>,
        buffer: usize,
        line_limit: usize,
    ) -> Result<Self, Error> {
        let mut builder = tempfile::Builder::new();
        builder.prefix("kira-sort-");
        let directory = match tmp_dir {
            Some(directory) => builder.tempdir_in(directory)?,
            None => builder.tempdir()?,
        };
        Ok(Self {
            args,
            directory,
            order,
            buffer,
            line_limit,
        })
    }

    fn path(&self, pass: usize, run: usize) -> PathBuf {
        self.directory.path().join(format!("{pass}-{run}"))
    }

    fn spill<'scope, 'env>(
        &self,
        first: usize,
        chunk: &mut Vec<SortRecord>,
        scope: &'scope Scope<'scope, 'env>,
        workers: &mut SortWorkers,
    ) -> Result<usize, Error> {
        let n = self
            .args
            .threads
            .min(MAX_FAN_IN)
            .min((chunk.len() / 1024).max(1));
        if n == 1 {
            return self.spill_serial(first, chunk);
        }
        let step = chunk.len().div_ceil(n);
        let count = chunk.len().div_ceil(step);
        // Split ownership of records across runs. The source allocation may
        // remain live while workers hold the partition slots.
        let temporary = (chunk.len() - step).saturating_mul(size_of::<SortRecord>());
        let Ok(_slots) = self.args.memory().reserve(Class::Scratch, temporary) else {
            return self.spill_serial(first, chunk);
        };
        let buffer = self.buffer;
        if workers
            .writer_memory
            .resize(count.max(workers.lanes.len()) * buffer)
            .is_err()
        {
            return self.spill_serial(first, chunk);
        }
        while workers.lanes.len() < count {
            workers.lanes.push(Worker::start(
                scope,
                move || BufWriter::with_capacity(buffer, RunOutput::default()),
                |output, mut job: SortJob| {
                    let size = write_run(output, job.path, &mut job.records)?;
                    job.records.clear();
                    Ok((size, job.records))
                },
            )?);
        }
        // Splitting from the end preserves the mapping from partition order
        // to run number. Earlier runs still win ties in every merge pass.
        for offset in (0..count).rev() {
            let records = if offset == 0 {
                std::mem::take(chunk)
            } else {
                chunk.split_off(offset * step)
            };
            workers.lanes[offset].send(SortJob {
                path: self.path(0, first + offset),
                records,
            })?;
        }
        for (offset, worker) in workers.lanes[..count].iter().enumerate() {
            let (bytes, records) = worker.receive()?;
            self.args.record_spill(bytes);
            if offset == 0 {
                *chunk = records;
            }
        }
        Ok(count)
    }

    fn spill_serial(&self, run: usize, chunk: &mut Vec<SortRecord>) -> Result<usize, Error> {
        let mut output = BufWriter::with_capacity(self.buffer, RunOutput::default());
        self.args
            .record_spill(write_run(&mut output, self.path(0, run), chunk)?);
        chunk.clear();
        Ok(1)
    }

    fn finish(&self, mut count: usize, fan_in: usize, out: Output<'_>) -> Result<(), Error> {
        let mut pass = 0;
        while count > fan_in {
            for (run, start) in (0..count).step_by(fan_in).enumerate() {
                let group = start..start.saturating_add(fan_in).min(count);
                let destination = self.path(pass + 1, run);
                if group.len() == 1 {
                    fs::rename(self.path(pass, start), destination)?;
                    continue;
                }
                self.merge_to_run(pass, group.clone(), &destination)?;
                for source in group {
                    fs::remove_file(self.path(pass, source))?;
                }
            }
            pass += 1;
            count = count.div_ceil(fan_in);
        }
        self.merge(pass, 0..count, out, false)
    }

    fn merge_to_run(&self, pass: usize, group: Range<usize>, path: &Path) -> Result<(), Error> {
        let mut output = BufWriter::with_capacity(self.buffer, File::create_new(path)?);
        self.merge(pass, group, &mut output, true)?;
        output.flush()?;
        self.args.record_spill(output.get_ref().metadata()?.len());
        Ok(())
    }

    fn merge(
        &self,
        pass: usize,
        group: Range<usize>,
        out: Output<'_>,
        spill: bool,
    ) -> Result<(), Error> {
        let mut inputs = Vec::with_capacity(group.len());
        let mut heap = BinaryHeap::with_capacity(group.len());
        for (index, source) in group.enumerate() {
            let mut reader =
                BufReader::with_capacity(self.buffer, File::open(self.path(pass, source))?);
            if let Some(head) = self.read_head(&mut reader, index)? {
                heap.push(Reverse(head));
            }
            inputs.push(reader);
        }

        while let Some(Reverse(head)) = heap.pop() {
            let reader = &mut inputs[head.run];
            if spill {
                write_header(out, &head.key, head.payload_len)?;
            }
            let bytes = io::copy(&mut (&mut *reader).take(head.payload_len), out)?;
            if bytes != head.payload_len {
                return Err(invalid("truncated sort run payload"));
            }
            if !spill {
                out.write_all(b"\n")?;
            }
            if let Some(head) = self.read_head(reader, head.run)? {
                heap.push(Reverse(head));
            }
        }
        Ok(())
    }

    fn read_head(&self, input: &mut BufReader<File>, run: usize) -> Result<Option<Head>, Error> {
        if input.fill_buf()?.is_empty() {
            return Ok(None);
        }
        let mut header = [0_u8; RUN_HEADER_BYTES];
        input.read_exact(&mut header)?;
        let contig_len = u64::from_le_bytes(header[..8].try_into().unwrap());
        let start = u64::from_le_bytes(header[8..16].try_into().unwrap());
        let payload_len = u64::from_le_bytes(header[16..].try_into().unwrap());
        if contig_len == 0
            || contig_len > self.line_limit as u64
            || payload_len > self.line_limit as u64
        {
            return Err(invalid("invalid sort run record length"));
        }
        let mut bytes = vec![0; contig_len as usize];
        input.read_exact(&mut bytes)?;
        let contig = String::from_utf8(bytes).map_err(|_| invalid("invalid sort run contig"))?;
        let rank = rank(self.order, &contig)?;
        Ok(Some(Head {
            key: Key {
                rank,
                contig,
                start,
            },
            run,
            payload_len,
        }))
    }
}

fn write_header(out: Output<'_>, key: &Key, payload_len: u64) -> Result<(), Error> {
    out.write_all(&(key.contig.len() as u64).to_le_bytes())?;
    out.write_all(&key.start.to_le_bytes())?;
    out.write_all(&payload_len.to_le_bytes())?;
    out.write_all(key.contig.as_bytes())?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::schema;

    fn arguments(raw: &[&str]) -> Args {
        Args::parse(
            &schema("sort").unwrap(),
            raw.iter().map(|value| (*value).to_owned()).collect(),
        )
        .unwrap()
    }

    #[test]
    fn multipass_sort_matches_in_memory_sort_and_stable_oracle() {
        let temporary = tempfile::tempdir().unwrap();
        let input = temporary.path().join("records.bed");
        let genome = temporary.path().join("genome.sizes");
        let runs = temporary.path().join("runs");
        fs::create_dir(&runs).unwrap();
        fs::write(&genome, "chr2\t100\nchr1\t100\n").unwrap();
        let header = "track name=records\n";
        let mut unsorted = String::from(header);
        let mut oracle = Vec::new();
        for ordinal in 0..240 {
            let rank = ordinal % 3 / 2;
            let contig = if rank == 0 { "chr2" } else { "chr1" };
            let start = ordinal * 7 % 11;
            let line = format!("{contig}\t{start}\t{}\titem{ordinal}\n", start + 1);
            unsorted.push_str(&line);
            oracle.push((rank, start, ordinal, line));
        }
        fs::write(&input, unsorted).unwrap();
        oracle.sort_unstable();
        let expected = format!(
            "{header}{}",
            oracle
                .into_iter()
                .map(|(_, _, _, line)| line)
                .collect::<String>()
        );

        for (algorithm, memory) in [("auto", "1M"), ("external", "2K"), ("auto", "2K")] {
            let args = arguments(&[
                "-i",
                input.to_str().unwrap(),
                "-g",
                genome.to_str().unwrap(),
                "-header",
                "--algorithm",
                algorithm,
                "--memory-limit",
                memory,
                "--tmp-dir",
                runs.to_str().unwrap(),
            ]);
            let mut output = Vec::new();
            run(&args, &mut output).unwrap();
            assert_eq!(output, expected.as_bytes(), "{algorithm}, {memory}");
            assert!(fs::read_dir(&runs).unwrap().next().is_none());
        }
    }

    #[test]
    fn invalid_record_after_first_spill_cleans_the_run_directory() {
        let temporary = tempfile::tempdir().unwrap();
        let input = temporary.path().join("records.bed");
        let runs = temporary.path().join("runs");
        fs::create_dir(&runs).unwrap();
        let mut data = "chr1\t0\t10\trecord\n".repeat(60);
        data.push_str("chr1\t10\t0\tinvalid\n");
        fs::write(&input, data).unwrap();

        let args = arguments(&[
            "-i",
            input.to_str().unwrap(),
            "--memory-limit",
            "2K",
            "--tmp-dir",
            runs.to_str().unwrap(),
        ]);
        let mut output = Vec::new();
        assert!(run(&args, &mut output).is_err());
        assert!(output.is_empty());
        assert!(fs::read_dir(&runs).unwrap().next().is_none());
    }
}
