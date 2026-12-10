//! Compare index construction, reopening and query costs on identical records.

use kira_intervals::{
    Error, Hardware, Interval, Record, Strand,
    algorithms::{EndpointIndex, IntervalIndex},
    persistent::{IndexBuilder, PersistentIndex},
};
use std::{
    hint::black_box,
    time::{Duration, Instant},
};

fn measure<T>(label: &str, mut run: impl FnMut() -> Result<T, Error>) -> Result<T, Error> {
    black_box(run()?);
    let mut elapsed = [Duration::ZERO; 3];
    let mut value = None;
    for duration in &mut elapsed {
        let start = Instant::now();
        value = Some(black_box(run()?));
        *duration = start.elapsed();
    }
    elapsed.sort_unstable();
    println!(
        "{label}\t{:.6}\t{:.6}\t{:.6}",
        elapsed[0].as_secs_f64(),
        elapsed[1].as_secs_f64(),
        elapsed[2].as_secs_f64()
    );
    Ok(value.unwrap())
}

fn main() -> Result<(), Error> {
    let backend = Hardware::detect()?.backend();
    let length = 100_000u64;
    let mut records = Vec::with_capacity(length as usize);
    let mut queries = Vec::with_capacity(length as usize);
    for i in 0..length {
        let start = i.wrapping_mul(32771) % (length * 16);
        records.push(Record {
            contig: "chr1".to_owned(),
            interval: Interval::new(start, start + (i % 80) + 1)?,
            strand: Strand::Unknown,
            payload: format!("chr1\t{start}\t{}", start + (i % 80) + 1),
        });
        let query = i.wrapping_mul(33547) % (length * 16);
        queries.push(Interval::new(query, query + 40)?);
    }
    println!("backend\t{backend}\trecords\t{length}\tqueries\t{length}");
    println!("stage\tmin_seconds\tmedian_seconds\tmax_seconds");
    let memory = measure("memory_build", || {
        Ok(IntervalIndex::new(black_box(&records)))
    })?;
    let endpoint = measure("endpoint_build", || {
        EndpointIndex::from_records(records.iter().cloned().map(Ok))
    })?;
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("bench.kint");
    measure("persistent_build", || {
        IndexBuilder::new().build(&path, &records)
    })?;
    let persistent = measure("persistent_buffered_open", || PersistentIndex::open(&path))?;
    let mapped = measure("persistent_mapped_open", || {
        // SAFETY: the private fixture is immutable throughout all mapped reads.
        unsafe { PersistentIndex::open_mapped(&path) }
    })?;
    let expected = measure("memory_enumeration", || {
        Ok(queries
            .iter()
            .map(|&query| {
                let mut count = 0;
                memory.visit("chr1", black_box(query), |_, _| count += 1);
                count
            })
            .collect::<Vec<_>>())
    })?;
    let bits = measure("endpoint_count", || {
        Ok(queries
            .iter()
            .map(|&query| endpoint.count("chr1", black_box(query)))
            .collect::<Vec<_>>())
    })?;
    let disk = measure("persistent_buffered_enumeration", || {
        Ok(queries
            .iter()
            .map(|&query| persistent.query("chr1", black_box(query)).count())
            .collect::<Vec<_>>())
    })?;
    let mapped_hits = measure("persistent_mapped_enumeration", || {
        Ok(queries
            .iter()
            .map(|&query| mapped.query("chr1", black_box(query)).count())
            .collect::<Vec<_>>())
    })?;
    assert_eq!(expected, bits);
    assert_eq!(expected, disk);
    assert_eq!(expected, mapped_hits);
    println!("persistent_bytes\t{}", std::fs::metadata(path)?.len());
    Ok(())
}
