//! Local HTS query sessions with bounded gaps between batched regions.

use super::*;
mod extent_index;
use noodles_core::Region;
use noodles_sam::{self as sam, alignment::io::Write as _};
use noodles_vcf::{self as vcf, variant::io::Write as _};

pub(super) fn fetch(
    args: &Args,
    path: &str,
    kind: &str,
    regions: &Regions,
    out: Output<'_>,
) -> Result<(), Error> {
    match kind {
        "bam" => bam(args, path, regions, out),
        "cram" => cram(args, path, regions, out),
        "vcf" => variants(args, path, regions, false, out),
        "bcf" => variants(args, path, regions, true, out),
        _ => unreachable!("validated native indexed format"),
    }
}

fn region(name: &str, spans: &[Interval]) -> Result<Region, Error> {
    let first = spans.first().expect("nonempty contig regions");
    let last = spans.last().expect("nonempty contig regions");
    format!("{name}:{}-{}", first.start() + 1, last.end())
        .parse()
        .map_err(|_| invalid(format!("cannot represent indexed region on {name}")))
}

struct Batch<'a> {
    spans: &'a [Interval],
    start: usize,
    end: usize,
}

impl Batch<'_> {
    fn selects(&self, start: u64, end: u64) -> bool {
        // An alignment or variant may span several disjoint queries. Emit it
        // only for the batch containing its first intersecting region. Equal
        // records in the file remain separate and retain file order.
        let first = self.spans.partition_point(|span| span.end() <= start);
        (self.start..self.end).contains(&first) && self.spans[first].start() < end
    }

    fn extent(&self, name: &str) -> Result<Region, Error> {
        region(name, &self.spans[self.start..self.end])
    }
}

fn batches(spans: &[Interval]) -> impl Iterator<Item = Batch<'_>> {
    // Nearby windows often seek into the same BGZF blocks. A bounded gap
    // keeps dispersed regions from turning into an entire contig scan.
    const MAX_GAP: u64 = 16_384;
    let mut start = 0;
    std::iter::from_fn(move || {
        if start == spans.len() {
            return None;
        }
        let mut end = start + 1;
        while end < spans.len() && spans[end].start() - spans[end - 1].end() <= MAX_GAP {
            end += 1;
        }
        let batch = Batch { spans, start, end };
        start = end;
        Some(batch)
    })
}

fn write_alignment(
    writer: &mut sam::io::Writer<Output<'_>>,
    record: &dyn sam::alignment::Record,
    header: &sam::Header,
    batch: &Batch<'_>,
) -> Result<(), Error> {
    let Some(start) = record.alignment_start().transpose()? else {
        return Ok(());
    };
    let end = record.alignment_end().transpose()?.unwrap_or(start);
    if batch.selects((usize::from(start) - 1) as u64, usize::from(end) as u64) {
        writer.write_alignment_record(header, record)?;
    }
    Ok(())
}

fn alignment_regions(
    args: &Args,
    header: &sam::Header,
    regions: &Regions,
) -> Result<(Regions, Reservation), Error> {
    alignment::declare_header(args, header)?;
    let names = header
        .reference_sequences()
        .iter()
        .map(|(name, reference)| {
            let name = std::str::from_utf8(name.as_ref())
                .map_err(|_| invalid("invalid reference name"))?;
            Ok::<_, Error>((name, Some(reference.length().get() as u64)))
        })
        .collect::<Result<Vec<_>, _>>()?;
    resolve_regions(args, regions, names)
}

fn bam(args: &Args, path: &str, regions: &Regions, out: Output<'_>) -> Result<(), Error> {
    let mut reader = noodles_bam::io::indexed_reader::Builder::default()
        .build_from_path(path)
        .map_err(|e| invalid(format!("cannot open indexed BAM {path}: {e}")))?;
    let header = reader.read_header()?;
    if reader.index().reference_sequences().count() != header.reference_sequences().len() {
        return Err(invalid(
            "BAM index reference count does not match the header",
        ));
    }
    let (regions, _resolved) = alignment_regions(args, &header, regions)?;
    let mut writer = sam::io::Writer::new(out);
    if args.has("-header") {
        writer.write_header(&header)?;
    }
    for name in header.reference_sequences().keys() {
        let name = std::str::from_utf8(name.as_ref())
            .map_err(|_| invalid("invalid BAM reference name"))?;
        if let Some(spans) = regions.get(name) {
            for batch in batches(spans) {
                let query = reader.query(&header, &batch.extent(name)?)?;
                for record in query.records() {
                    write_alignment(&mut writer, &record?, &header, &batch)?;
                }
            }
        }
    }
    Ok(())
}

fn cram(args: &Args, path: &str, regions: &Regions, out: Output<'_>) -> Result<(), Error> {
    use noodles_fasta as fasta;
    let repository = args
        .get("--reference")
        .map(|src| fasta::io::indexed_reader::Builder::default().build_from_path(src))
        .transpose()?
        .map(fasta::repository::adapters::IndexedReader::new)
        .map(fasta::Repository::new)
        .unwrap_or_default();
    let mut reader = noodles_cram::io::indexed_reader::Builder::default()
        .set_reference_sequence_repository(repository)
        .build_from_path(path)
        .map_err(|e| invalid(format!("cannot open indexed CRAM {path}: {e}")))?;
    let header = reader.read_header()?;
    let (regions, _resolved) = alignment_regions(args, &header, regions)?;
    let mut writer = sam::io::Writer::new(out);
    if args.has("-header") {
        writer.write_header(&header)?;
    }
    for name in header.reference_sequences().keys() {
        let name = std::str::from_utf8(name.as_ref())
            .map_err(|_| invalid("invalid CRAM reference name"))?;
        if let Some(spans) = regions.get(name) {
            for batch in batches(spans) {
                let query = reader.query(&header, &batch.extent(name)?)?;
                for record in query.records() {
                    write_alignment(&mut writer, &record?, &header, &batch)?;
                }
            }
        }
    }
    Ok(())
}

struct VariantOutput<'a, 'b> {
    header: &'a vcf::Header,
    mode: Option<kira_intervals::formats::VariantOverlap>,
    names: &'a kira_intervals::reference::ReferenceDictionary,
    version: String,
    line: Vec<u8>,
    out: Output<'b>,
}

impl<'a, 'b> VariantOutput<'a, 'b> {
    fn new(args: &'a Args, header: &'a vcf::Header, out: Output<'b>) -> Result<Self, Error> {
        let mut result = Self {
            header,
            mode: args
                .has("--project")
                .then(|| args.get("--variant-overlap").unwrap_or("record").parse())
                .transpose()?,
            names: &args.references,
            version: version(header),
            line: Vec::new(),
            out,
        };
        vcf::io::Writer::new(&mut result.line).write_header(header)?;
        args.configured_reader(result.line.as_slice(), Format::Vcf)?
            .visit_views(|_| Ok(()))?;
        if args.has("-header") {
            vcf::io::Writer::new(&mut *result.out).write_header(header)?;
        }
        Ok(result)
    }

    fn write(
        &mut self,
        record: &dyn vcf::variant::Record,
        regions: &Regions,
        batch: Option<&Batch<'_>>,
    ) -> Result<(), Error> {
        let name = record.reference_sequence_name(self.header)?;
        let Some(spans) = regions.get(name) else {
            return Ok(());
        };
        let extent = project(
            record,
            self.header,
            VariantOverlap::RecordSpan,
            &self.version,
        )?;
        let selected = batch.map_or_else(
            || overlap_any(spans, extent),
            |batch| batch.selects(extent.start(), extent.end()),
        );
        if selected {
            if let Some(mode) = self.mode {
                let projected = if mode == VariantOverlap::RecordSpan {
                    extent
                } else {
                    project(record, self.header, mode, &self.version)?
                };
                bed(self.out, self.names.canonical(name), projected)?;
            } else {
                vcf::io::Writer::new(&mut *self.out).write_variant_record(self.header, record)?;
            }
        }
        Ok(())
    }
}

fn project(
    record: &dyn vcf::variant::Record,
    header: &vcf::Header,
    mode: VariantOverlap,
    version: &str,
) -> Result<Interval, Error> {
    kira_intervals::formats::project_variant_record(header, record, mode, version).or_else(|_| {
        let mut line = Vec::new();
        vcf::io::Writer::new(&mut line).write_variant_record(header, record)?;
        let raw = std::str::from_utf8(line.strip_suffix(b"\n").unwrap_or(&line))
            .map_err(|_| invalid("invalid UTF-8 in variant"))?;
        Ok(kira_intervals::formats::project_vcf(raw, mode, Some(version))?.interval)
    })
}

fn version(header: &vcf::Header) -> String {
    format!(
        "VCFv{}.{}",
        header.file_format().major(),
        header.file_format().minor()
    )
}

macro_rules! build_extents {
    ($args:expr, $reader:expr, $record:ty, $target:expr) => {{
        let header = $reader.read_header()?;
        let version = version(&header);
        let mut index = extent_index::Builder::new($args, $target, $reader.get_ref().get_ref())?;
        let mut record = <$record>::default();
        loop {
            let offset = u64::from($reader.get_ref().virtual_position());
            if $reader.read_record(&mut record)? == 0 {
                break;
            }
            let name = vcf::variant::Record::reference_sequence_name(&record, &header)?;
            let geometry = project(&record, &header, VariantOverlap::RecordSpan, &version)?;
            index.push(name, offset, geometry)?;
        }
        index.finish($target, $reader.get_ref().get_ref())
    }};
}

pub(super) fn build_variant_index(
    args: &Args,
    path: &str,
    kind: &str,
    target: &str,
) -> Result<(), Error> {
    if kind == "bcf" {
        let mut reader =
            noodles_bcf::io::indexed_reader::Builder::default().build_from_path(path)?;
        build_extents!(args, reader, noodles_bcf::Record, target)
    } else {
        let mut reader = vcf::io::indexed_reader::Builder::default().build_from_path(path)?;
        build_extents!(args, reader, vcf::Record, target)
    }
}

macro_rules! fetch_extents {
    ($args:expr, $reader:expr, $record:ty, $regions:expr, $writer:expr) => {
        if let Some(index) = $args
            .get("--variant-index")
            .and_then(|path| extent_index::Index::open($args, path, $reader.get_ref().get_ref()))
        {
            let mut record = <$record>::default();
            for block in index.matching(&$regions) {
                if u64::from($reader.get_ref().virtual_position()) != block.offset {
                    $reader.get_mut().seek(block.offset.into())?;
                }
                for _ in 0..block.count {
                    if $reader.read_record(&mut record)? == 0 {
                        return Err(invalid("unexpected end of indexed variant block"));
                    }
                    $writer.write(&record, &$regions, None)?;
                }
            }
            return Ok(());
        }
    };
}

fn variants(
    args: &Args,
    path: &str,
    regions: &Regions,
    binary: bool,
    out: Output<'_>,
) -> Result<(), Error> {
    if binary {
        let mut reader = noodles_bcf::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| invalid(format!("cannot open indexed BCF {path}: {e}")))?;
        let header = reader.read_header()?;
        let declared = header
            .contigs()
            .iter()
            .map(|(name, data)| (name.as_str(), data.length().map(|length| length as u64)));
        let (regions, _resolved) = resolve_regions(args, regions, declared)?;
        let mut writer = VariantOutput::new(args, &header, out)?;
        fetch_extents!(args, reader, noodles_bcf::Record, regions, writer);
        if variant_requires_scan(&writer.version) || header.infos().contains_key("SVLEN") {
            for record in reader.records() {
                writer.write(&record?, &regions, None)?;
            }
        } else {
            for (name, spans) in &regions {
                for batch in batches(spans) {
                    let query = reader.query(&header, &batch.extent(name)?)?;
                    for record in query.records() {
                        writer.write(&record?, &regions, Some(&batch))?;
                    }
                }
            }
        }
    } else {
        let mut reader = vcf::io::indexed_reader::Builder::default()
            .build_from_path(path)
            .map_err(|e| invalid(format!("cannot open indexed VCF {path}: {e}")))?;
        let header = reader.read_header()?;
        let declared = header
            .contigs()
            .iter()
            .map(|(name, data)| (name.as_str(), data.length().map(|length| length as u64)));
        let fallback;
        let (regions, _resolved) = if header.contigs().is_empty()
            && let Some(index) = reader.index().header()
        {
            fallback = index
                .reference_sequence_names()
                .iter()
                .map(|name| {
                    std::str::from_utf8(name.as_ref())
                        .map(|name| (name, None))
                        .map_err(|_| invalid("invalid VCF index reference name"))
                })
                .collect::<Result<Vec<_>, _>>()?;
            resolve_regions(args, regions, fallback)?
        } else {
            resolve_regions(args, regions, declared)?
        };
        let mut writer = VariantOutput::new(args, &header, out)?;
        fetch_extents!(args, reader, vcf::Record, regions, writer);
        if variant_requires_scan(&writer.version) || header.infos().contains_key("SVLEN") {
            for record in reader.records() {
                writer.write(&record?, &regions, None)?;
            }
        } else {
            for (name, spans) in &regions {
                for batch in batches(spans) {
                    let query = reader.query(&header, &batch.extent(name)?)?;
                    for record in query.records() {
                        writer.write(&record?, &regions, Some(&batch))?;
                    }
                }
            }
        }
    }
    Ok(())
}
