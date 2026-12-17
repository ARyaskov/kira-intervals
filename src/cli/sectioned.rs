use super::*;
use kira_intervals::persistent::SectionedIndex;

pub(super) fn read(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let mut index =
        SectionedIndex::open_with_limit(args.require("--index")?, args.budget.remaining)?;
    let _sections = args.memory().reserve(Class::Index, index.storage_bytes())?;
    let inspecting = command == "inspect";
    let metadata = index.metadata();
    let mut budget = args.budget.after_index(metadata, false)?;
    budget.reserve(
        index.storage_bytes() - metadata.storage_bytes(),
        "section directory",
    )?;
    reference::check_index(args, metadata, inspecting)?;
    if inspecting {
        if let Some(source) = args.get("--verify-source") {
            metadata.verify_source(std::fs::File::open(source)?)?;
        }
        index.validate_all_with_limit(budget.remaining.min(args.memory().available()))?;
        let metadata = index.metadata();
        writeln!(
            out,
            "index_layout\t{}",
            if index.is_paged() {
                "paged"
            } else {
                "sectioned"
            }
        )?;
        reference::describe(metadata, out)?;
        if let Some((format, _)) = metadata.schema() {
            writeln!(out, "format\t{format:?}")?;
        }
        if let Some(fp) = metadata.source_fingerprint() {
            writeln!(
                out,
                "source_bytes\t{}\nsource_crc32\t{:08x}",
                fp.bytes, fp.crc32
            )?;
        }
        writeln!(
            out,
            "records\t{}\nassembly\t{}\nsource\t{}",
            index.record_count(),
            metadata.assembly(),
            metadata.source()
        )?;
    } else {
        let (contig, region) = parse_region(args.require("--region")?)?;
        let key = args.references.canonical(contig);
        let mut stored = key.to_owned();
        if args.references.has_aliases() {
            let mut names = BTreeSet::new();
            for name in index.contig_names() {
                let canonical = args.references.canonical(name);
                budget.reserve(80, "index aliases")?;
                if !names.insert(canonical) {
                    return Err(invalid(format!("ambiguous index alias for {canonical:?}")));
                }
                if canonical == key {
                    name.clone_into(&mut stored);
                }
            }
        }
        let mut pages = index.candidate_pages(&stored, region);
        while let Some(page) = index.next_page(&mut pages) {
            if index.page_load_bound(page, region).is_none() {
                continue;
            }
            let block = index
                .load_page_with_limit(page, budget.remaining.min(args.memory().available()))?;
            let _block = args.index_memory(&block)?;
            for hit in block.query(&stored, region) {
                if args.has("--bed") {
                    bed(out, args.references.canonical(hit.contig), hit.interval)?;
                } else {
                    writeln!(out, "{}", hit.payload)?;
                }
            }
        }
    }
    Ok(())
}

pub(super) fn batch(args: &Args, out: Output<'_>) -> Result<(), Error> {
    use super::native::{batch_event, batch_request, batch_rows};
    use kira_intervals::persistent::{BatchEvent, BatchOperation};
    use std::collections::VecDeque;
    use std::time::Instant;

    let start = Instant::now();
    let mut index =
        SectionedIndex::open_with_limit(args.require("--index")?, args.budget.remaining)?;
    let open = start.elapsed();
    let _directory = args.memory().reserve(Class::Index, index.storage_bytes())?;
    reference::check_index(args, index.metadata(), false)?;
    let mut names = HashMap::new();
    let mut aliases = args.memory().empty(Class::Index);
    if args.references.has_aliases() {
        for stored in index.contig_names() {
            aliases.grow(96 + stored.len())?;
            let canonical = args.references.canonical(stored);
            if names
                .insert(canonical.to_owned(), stored.to_owned())
                .is_some()
            {
                return Err(invalid(format!("ambiguous index alias for {canonical:?}")));
            }
        }
    }
    let mut manifest = args.clone();
    manifest.budget.remaining =
        (args.memory().available() / 8).min(kira_intervals::formats::DEFAULT_MAX_LINE);
    let rows = batch_rows(&manifest)?;
    let _manifest = args
        .memory()
        .reserve(Class::Active, manifest.budget.remaining)?;
    let query = Instant::now();
    let mut cache = VecDeque::<(usize, PersistentIndex, Reservation)>::new();
    let framed = args.has("--framed");

    for row in rows {
        let row = row?;
        let Some(mut request) = batch_request(&row)? else {
            continue;
        };
        let key = args.references.canonical(request.contig);
        request.contig = names.get(key).map_or(key, String::as_str);
        let mut count = 0usize;
        let mut exists = false;
        let mut pages = index.candidate_pages(request.contig, request.interval);
        while let Some(page) = index.next_page(&mut pages) {
            let Some(bound) = index.page_load_bound(page, request.interval) else {
                continue;
            };
            let resident = cache
                .iter()
                .position(|(id, _, _)| *id == page)
                .and_then(|at| cache.remove(at));
            let entry = if let Some(resident) = resident {
                resident
            } else {
                const CACHE_ENTRY_BYTES: usize = 512;
                while bound.saturating_add(CACHE_ENTRY_BYTES) > args.memory().available()
                    && cache.pop_back().is_some()
                {}
                let limit = args.memory().available().saturating_sub(CACHE_ENTRY_BYTES);
                let snapshot = index.load_page_with_limit(page, limit)?;
                let held = args
                    .memory()
                    .reserve(Class::Index, snapshot.storage_bytes() + CACHE_ENTRY_BYTES)?;
                (page, snapshot, held)
            };
            match request.operation {
                BatchOperation::Count => {
                    count = count
                        .checked_add(entry.1.count(request.contig, request.interval))
                        .ok_or_else(|| invalid("batch count exceeds usize"))?;
                }
                BatchOperation::Exists => {
                    exists |= entry.1.exists(request.contig, request.interval);
                }
                BatchOperation::Query => {
                    for hit in entry.1.query(request.contig, request.interval) {
                        batch_event(out, request.id, BatchEvent::Hit(hit), framed)?;
                    }
                }
            }
            cache.push_front(entry);
            if exists {
                break;
            }
        }
        match request.operation {
            BatchOperation::Count => {
                batch_event(out, request.id, BatchEvent::Count(count), framed)?
            }
            BatchOperation::Exists => {
                batch_event(out, request.id, BatchEvent::Exists(exists), framed)?
            }
            BatchOperation::Query => {}
        }
        batch_event(out, request.id, BatchEvent::Complete, framed)?;
    }

    let _ = args.batch_times.set((
        open.as_secs_f64() * 1000.,
        query.elapsed().as_secs_f64() * 1000.,
    ));
    Ok(())
}
