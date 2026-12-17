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
        writeln!(out, "index_layout\tsectioned")?;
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
        if let Some(block) =
            index.load_with_limit(&stored, budget.remaining.min(args.memory().available()))?
        {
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
