use std::{
    borrow::Cow,
    io::{self, Write},
    mem::size_of,
    num::NonZeroUsize,
    path::Path,
    slice,
    sync::{Arc, Mutex},
};

use kira_bam::{BamWriter, types::OutputFormat};
use kira_intervals::{
    Error, Interval, Strand,
    algorithms::IntervalIndex,
    alignment::{Alignment, AlignmentReader},
    formats::{Format, split_blocks},
};
use noodles_sam::{
    Header,
    alignment::{
        RecordBuf,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
        },
    },
    header::record::value::{Map, map::ReferenceSequence},
};

use super::{Args, Output, check_stdin, invalid, records, transforms};

pub(super) fn bamtobed(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let blocked = args.has("-bed12");
    let split_deletions = args.has("-splitD");
    let split = blocked || split_deletions || args.has("-split");
    let cigar = args.has("-cigar");
    if cigar && split {
        return Err(invalid("-cigar is supported only with unsplit BED6 output"));
    }
    if args.has("--format") {
        return Err(invalid("bamtobed detects SAM, BAM, or CRAM by content"));
    }

    let source = args.input()?;
    let mut input = alignment_input(source, args)?;
    while let Some(mut record) = input.next_mapped()? {
        record.contig = args.references.canonical(record.contig);
        if blocked {
            write_bed12(out, record, split_deletions)?;
        } else if split {
            for block in record.blocks(split_deletions) {
                write_bed6(out, record, block)?;
                writeln!(out)?;
            }
        } else {
            write_bed6(out, record, record.interval())?;
            if cigar {
                write!(out, "\t")?;
                for operation in record.cigar() {
                    let code = match operation.kind() {
                        Kind::Match => 'M',
                        Kind::Insertion => 'I',
                        Kind::Deletion => 'D',
                        Kind::Skip => 'N',
                        Kind::SoftClip => 'S',
                        Kind::HardClip => 'H',
                        Kind::Pad => 'P',
                        Kind::SequenceMatch => '=',
                        Kind::SequenceMismatch => 'X',
                    };
                    write!(out, "{}{code}", operation.len())?;
                }
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

pub(super) fn alignment_input(source: &str, args: &Args) -> Result<AlignmentReader, Error> {
    let source = if source == "stdin" { "-" } else { source };
    let reader = AlignmentReader::open(Path::new(source), args.get("--reference").map(Path::new))?;
    declare_header(args, reader.header())?;
    Ok(reader)
}

pub(super) fn declare_header(args: &Args, header: &Header) -> Result<(), Error> {
    use noodles_sam::header::record::value::map::reference_sequence::tag::{
        ASSEMBLY_ID, MD5_CHECKSUM, MOLECULE_TOPOLOGY,
    };
    let mut seen = std::collections::HashSet::new();
    for (name, reference) in header.reference_sequences() {
        let name =
            std::str::from_utf8(name.as_ref()).map_err(|_| invalid("invalid reference name"))?;
        let assembly = reference
            .other_fields()
            .get(&ASSEMBLY_ID)
            .map(|id| std::str::from_utf8(id.as_ref()))
            .transpose()
            .map_err(|_| invalid("invalid assembly label"))?;
        let field = |key| {
            reference
                .other_fields()
                .get(key)
                .map(|id| std::str::from_utf8(id.as_ref()))
                .transpose()
                .map_err(|_| invalid("invalid reference metadata"))
        };
        args.references.declare_sequence(
            name,
            Some(reference.length().get() as u64),
            assembly,
            field(&MD5_CHECKSUM)?,
            field(&MOLECULE_TOPOLOGY)?,
        )?;
        if !seen.insert(args.references.canonical(name)) {
            return Err(invalid("duplicate canonical reference in alignment header"));
        }
    }
    Ok(())
}

pub(super) fn bedtobam(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let source = args.input()?;
    let genome = args.require("-g")?;
    check_stdin([source, genome])?;
    let mapq = MappingQuality::new(args.number("-mapq", 255_u8)?);
    let output_format = if args.has("-ubam") {
        OutputFormat::UncompressedBam
    } else {
        OutputFormat::Bam
    };
    let (reader, input_format) = args.reader(source, "--format")?;
    let blocked = args.has("-bed12");
    if input_format == Format::Sam {
        return Err(invalid("bedtobam expects an interval format"));
    }
    if blocked && input_format != Format::Bed {
        return Err(invalid("-bed12 requires BED input"));
    }

    let mut header = Header::builder().set_header(Map::default());
    for (name, length) in transforms::genome(args, genome)? {
        let length = i32::try_from(length)
            .ok()
            .and_then(|length| NonZeroUsize::new(length as usize))
            .ok_or_else(|| {
                invalid(format!(
                    "reference {name:?} length is outside the BAM range"
                ))
            })?;
        if name.starts_with(['*', '=']) || !name.bytes().all(|byte| byte.is_ascii_graphic()) {
            return Err(invalid(format!("invalid BAM reference name {name:?}")));
        }
        header = header.add_reference_sequence(name, Map::<ReferenceSequence>::new(length));
    }
    let pending = BamOutput::default();
    let mut bam = BamWriter::from_writer(Box::new(pending.clone()), header.build(), output_format)
        .map_err(|error| invalid(format!("cannot open BAM writer: {error:#}")))?;
    bam.write_header()
        .map_err(|error| invalid(format!("cannot write BAM header: {error:#}")))?;
    pending.drain(out)?;

    let mut alignment = RecordBuf::default();
    for record in records(reader) {
        let record = record?;
        let reference = bam
            .header()
            .reference_sequences()
            .get_full(record.contig.as_bytes());
        let Some((id, _, reference)) = reference else {
            return Err(invalid(format!(
                "contig {:?} is missing from the BAM reference dictionary",
                record.contig
            )));
        };
        let span = record.interval;
        if span.is_empty() || span.end() > reference.length().get() as u64 {
            return Err(invalid(format!(
                "empty interval or interval outside BAM reference {:?}",
                record.contig
            )));
        }
        validate_bin(span)?;
        *alignment.reference_sequence_id_mut() = Some(id);
        *alignment.alignment_start_mut() = Some(
            (span.start() as usize + 1)
                .try_into()
                .map_err(|_| invalid("BAM alignment start is out of range"))?,
        );
        *alignment.flags_mut() = if record.strand == Strand::Minus {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        };
        *alignment.mapping_quality_mut() = mapq;
        let name = feature_name(&record.payload, input_format)
            .map(Cow::Borrowed)
            .unwrap_or_else(|| {
                Cow::Owned(format!("{}:{}-{}", record.contig, span.start(), span.end()))
            });
        if name.len() > 254
            || !name
                .bytes()
                .all(|byte| matches!(byte, b'!'..=b'?' | b'A'..=b'~'))
        {
            return Err(invalid(
                "feature name cannot be represented as a BAM read name",
            ));
        }
        *alignment.name_mut() = Some(name.as_ref().into());
        let operations = alignment.cigar_mut().as_mut();
        operations.clear();
        if blocked {
            if record.payload.split('\t').nth(11).is_none() {
                return Err(invalid("-bed12 requires twelve BED columns"));
            }
            let blocks = split_blocks(&record, input_format)?;
            if blocks
                .first()
                .is_none_or(|first| first.start() != span.start())
                || blocks.last().is_none_or(|last| last.end() != span.end())
            {
                return Err(invalid(
                    "BED12 blocks must span the feature bounds for BAM output",
                ));
            }
            let mut position = span.start();
            for block in blocks {
                if block.start() > position {
                    push_cigar(operations, Kind::Skip, block.start() - position);
                }
                push_cigar(operations, Kind::Match, block.len());
                position = block.end();
            }
        } else {
            push_cigar(operations, Kind::Match, span.len());
        }
        bam.write_record_buf(&alignment)
            .map_err(|error| invalid(format!("cannot write BAM record: {error:#}")))?;
        pending.drain(out)?;
    }
    bam.finish()
        .map_err(|error| invalid(format!("cannot finish BAM output: {error:#}")))?;
    pending.drain(out)?;
    Ok(())
}

// kira-bam requires an owned Send sink. Retain only the compressed output
// emitted by each encoder call, then forward it to the caller's writer.
#[derive(Clone, Default)]
struct BamOutput(Arc<Mutex<Vec<u8>>>);

impl BamOutput {
    fn drain(&self, out: Output<'_>) -> io::Result<()> {
        let mut buffer = self
            .0
            .lock()
            .map_err(|_| io::Error::other("BAM output buffer unavailable"))?;
        out.write_all(&buffer)?;
        buffer.clear();
        Ok(())
    }
}

impl Write for BamOutput {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let mut buffer = self
            .0
            .lock()
            .map_err(|_| io::Error::other("BAM output buffer unavailable"))?;
        buffer.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn feature_name(payload: &str, format: Format) -> Option<&str> {
    let name = match format {
        Format::Bed => payload.split('\t').nth(3),
        Format::Vcf => payload.split('\t').nth(2),
        _ => None,
    };
    name.filter(|name| !matches!(*name, "" | "." | "*"))
}

fn push_cigar(operations: &mut Vec<Op>, kind: Kind, mut length: u64) {
    const MAX_OPERATION: u64 = (1 << 28) - 1;
    if let Some(previous) = operations
        .last_mut()
        .filter(|previous| previous.kind() == kind)
    {
        let current = previous.len() as u64;
        let filled = length.min(MAX_OPERATION - current);
        *previous = Op::new(kind, (current + filled) as usize);
        length -= filled;
    }
    while length > 0 {
        let chunk = length.min(MAX_OPERATION);
        operations.push(Op::new(kind, chunk as usize));
        length -= chunk;
    }
}

fn validate_bin(span: Interval) -> Result<(), Error> {
    // The upstream BAM encoder uses the legacy bin field and truncates values
    // over u16. With a signed 32-bit reference length, overflow is possible
    // only at this finest binning level.
    let start_bin = span.start() >> 14;
    if start_bin == (span.end() - 1) >> 14 && start_bin + 4681 > u64::from(u16::MAX) {
        return Err(invalid("interval exceeds the BAM writer's bin range"));
    }
    Ok(())
}

enum Assignment {
    All,
    None,
    Fractional,
}

impl Assignment {
    fn parse(args: &Args) -> Result<Self, Error> {
        let policy = match args.get("--assignment") {
            None | Some("all") => Self::All,
            Some("none") => Self::None,
            Some("fractional") => Self::Fractional,
            _ => return Err(invalid("--assignment expects all, none or fractional")),
        };
        if args.has("--bedtools") && !matches!(policy, Self::All) {
            return Err(invalid("--bedtools requires --assignment all"));
        }
        Ok(policy)
    }
}

#[derive(Default)]
struct AssignmentSummary {
    units: u128,
    assigned: u128,
    no_feature: u128,
    ambiguous: u128,
    missing_nh: u128,
    multimapping: u128,
    rejected_nh: u128,
    discordant: u128,
    rejected_discordant: u128,
}

#[derive(Clone, Copy, Default)]
struct FractionalCount {
    sum: f64,
    correction: f64,
}

impl FractionalCount {
    fn add(&mut self, weight: f64) {
        let corrected = weight - self.correction;
        let next = self.sum + corrected;
        self.correction = (next - self.sum) - corrected;
        self.sum = next;
    }
}

pub(super) fn multicov(args: &Args, out: Output<'_>) -> Result<(), Error> {
    let regions_path = args.require("-bed")?;
    let paths = args.list("-bams");
    if paths.is_empty() {
        return Err(invalid("missing -bams"));
    }
    check_stdin(std::iter::once(regions_path).chain(paths.iter().map(String::as_str)))?;
    args.one_of(&["-s", "-S"])?;
    let same_strand = args.has("-s");
    let other_strand = args.has("-S");
    let split = args.has("-split");
    let reciprocal = args.has("-r");
    let bedtools = args.has("--bedtools");
    let assignment = Assignment::parse(args)?;
    let loci = args.get("--multimapping") == Some("loci");
    if loci
        && (args.get("--fragment-scope") != Some("template")
            || args.has("--primary-only")
            || args.has("--exclude-secondary")
            || args.has("--missing-nh"))
    {
        return Err(invalid(
            "loci requires --fragment-scope template, NH and secondary alignments",
        ));
    }
    let mapping = match args.get("--multimapping").unwrap_or("all") {
        "all" => Assignment::All,
        "none" => Assignment::None,
        "fractional" | "loci" => Assignment::Fractional,
        _ => {
            return Err(invalid(
                "--multimapping expects all, none, fractional or loci",
            ));
        }
    };
    let missing_nh = args.get("--missing-nh").unwrap_or("include");
    if !matches!(missing_nh, "include" | "exclude" | "error") {
        return Err(invalid("--missing-nh expects include, exclude or error"));
    }
    let scope = args.get("--fragment-scope").unwrap_or("contig");
    if !matches!(scope, "contig" | "template")
        || (args.has("--fragment-scope") && args.get("--unit") != Some("fragment"))
    {
        return Err(invalid(
            "--fragment-scope expects contig or template with --unit fragment",
        ));
    }
    let discordant_policy = args.get("--discordant").unwrap_or("include");
    if !matches!(discordant_policy, "include" | "exclude")
        || (args.has("--discordant") && scope != "template")
    {
        return Err(invalid(
            "--discordant expects include or exclude with --fragment-scope template",
        ));
    }
    if bedtools
        && ["--fragment-scope", "--multimapping", "--missing-nh"]
            .iter()
            .any(|flag| args.has(flag))
    {
        return Err(invalid(
            "--bedtools does not support template-scope assignment or NH policies",
        ));
    }
    let summarize = args.has("--assignment-summary");
    let weighted =
        matches!(assignment, Assignment::Fractional) || matches!(mapping, Assignment::Fractional);
    let fraction_literal = args.get("-f").unwrap_or("1e-9");
    let fraction = super::numeric::Threshold::parse(fraction_literal, true)
        .ok_or_else(|| invalid("-f must be between zero and one"))?;
    let bedtools_fraction = fraction_literal
        .parse::<f64>()
        .expect("threshold has already been parsed") as f32;

    let mut remaining = args.budget.remaining;
    let (regions, format) = args.load(regions_path, "--format", &mut remaining)?;
    let columns = paths.len();
    let count_cells = regions
        .len()
        .checked_mul(columns)
        .ok_or_else(|| invalid("multicov count matrix size overflow"))?;
    let mut counters = Vec::new();
    let mut fractional = Vec::new();
    if weighted {
        take_memory(&mut remaining, count_cells, size_of::<FractionalCount>())?;
        fractional.resize(count_cells, FractionalCount::default());
    } else {
        take_memory(&mut remaining, count_cells, size_of::<u128>())?;
        counters.resize(count_cells, 0_u128);
    }
    let mut region_blocks = Vec::new();
    if split {
        take_memory(
            &mut remaining,
            regions.len(),
            size_of::<(Vec<Interval>, u64)>(),
        )?;
        region_blocks.reserve_exact(regions.len());
        for region in &regions {
            let blocks = split_blocks(region, format)?;
            take_memory(&mut remaining, blocks.capacity(), size_of::<Interval>())?;
            let length = blocks.iter().map(|block| block.len()).sum::<u64>();
            region_blocks.push((blocks, length));
        }
    }

    let _index = args.retained(remaining)?;
    let region_index = IntervalIndex::with_threads(&regions, args.threads, |_| true);
    for (column, path) in paths.iter().enumerate() {
        let mut budget = remaining;
        let mut summary = AssignmentSummary::default();
        let missing_weight = super::counting::visit_units(
            args,
            path,
            false,
            true,
            &mut budget,
            |parts, nh, discordant, _| {
                summary.units += 1;
                if discordant {
                    summary.discordant += 1;
                    if discordant_policy == "exclude" {
                        summary.rejected_discordant += 1;
                        return Ok(());
                    }
                }
                if nh.is_none() {
                    summary.missing_nh += 1;
                    if missing_nh == "error" {
                        return Err(invalid("counting unit has no NH tag"));
                    }
                }
                if nh.is_none() && missing_nh == "exclude" {
                    summary.rejected_nh += 1;
                    return Ok(());
                }
                let nh = nh.unwrap_or(1);
                if nh > 1 {
                    summary.multimapping += 1;
                }
                let weight = if matches!(mapping, Assignment::Fractional) {
                    1.0 / f64::from(nh)
                } else {
                    1.0
                };
                if nh > 1 && matches!(mapping, Assignment::None) {
                    summary.rejected_nh += 1;
                    return Ok(());
                }
                let mut add = |row: usize, weight: f64| {
                    if weighted {
                        fractional[row * columns + column].add(weight);
                    } else {
                        counters[row * columns + column] += 1;
                    }
                };
                let passes = |read: super::counting::Feature<'_>,
                              read_length: u64,
                              row: usize,
                              region: &kira_intervals::Record| {
                    if (same_strand && read.strand != region.strand)
                        || (other_strand
                            && (read.strand == region.strand
                                || (!bedtools && region.strand == Strand::Unknown)))
                    {
                        return false;
                    }
                    let (region_intervals, region_length) = if split {
                        let (blocks, length) = &region_blocks[row];
                        (blocks.as_slice(), *length)
                    } else {
                        (slice::from_ref(&region.interval), region.interval.len())
                    };
                    let overlap =
                        kira_intervals::blocks::block_intersections(region_intervals, read.blocks)
                            .map(Interval::len)
                            .sum::<u64>();
                    if overlap == 0 {
                        return false;
                    }
                    // BEDTools 2.31.1 applies a strict threshold on its split path.
                    if bedtools {
                        let a = overlap as f32 / region_length as f32;
                        let b = overlap as f32 / read_length as f32;
                        let f = bedtools_fraction;
                        if split {
                            b > f && (!reciprocal || a > f)
                        } else {
                            a >= f && (!reciprocal || b >= f)
                        }
                    } else {
                        fraction.accepts(overlap, region_length)
                            && (!reciprocal || fraction.accepts(overlap, read_length))
                    }
                };
                // Whole-template groups have at most one footprint per reference.
                // Each target belongs to one reference, so a row cannot repeat.
                let visit = |visit: &mut dyn FnMut(usize)| {
                    for &part in parts {
                        let length = part.blocks.iter().map(|b| b.len()).sum::<u64>();
                        region_index.visit(part.contig, part.span, |row, region| {
                            if passes(part, length, row, region) {
                                visit(row);
                            }
                        });
                    }
                };
                let mut count = 0usize;
                match assignment {
                    Assignment::All => visit(&mut |row| {
                        count += 1;
                        add(row, weight);
                    }),
                    Assignment::None => {
                        let mut recipient = None;
                        for &part in parts {
                            let length = part.blocks.iter().map(|b| b.len()).sum::<u64>();
                            if region_index.any(part.contig, part.span, |row, region| {
                                if passes(part, length, row, region) {
                                    count += 1;
                                    recipient.replace(row).is_some()
                                } else {
                                    false
                                }
                            }) {
                                break;
                            }
                        }
                        if count == 1 {
                            add(recipient.expect("one matching row"), weight);
                        }
                    }
                    Assignment::Fractional => {
                        let mut recipients = [0; 16];
                        visit(&mut |row| {
                            if let Some(slot) = recipients.get_mut(count) {
                                *slot = row;
                            }
                            count += 1;
                        });
                        if count != 0 {
                            let weight = weight / count as f64;
                            if let Some(rows) = recipients.get(..count) {
                                for &row in rows {
                                    add(row, weight);
                                }
                            } else {
                                visit(&mut |row| add(row, weight));
                            }
                        }
                    }
                }
                if count == 0 {
                    summary.no_feature += 1;
                }
                if count > 1 {
                    summary.ambiguous += 1;
                }
                if count != 0 && (count == 1 || !matches!(assignment, Assignment::None)) {
                    summary.assigned += 1;
                }
                Ok(())
            },
        )?;
        if summarize && !args.has("--quiet") {
            if loci {
                eprintln!("loci\t{}\tmissing_weight={missing_weight}", column + 1);
            }
            eprintln!(
                "assignment\t{}\tunits={}\tassigned={}\tno_feature={}\tambiguous={}\tmissing_nh={}\tmultimapping={}\trejected_nh={}\tdiscordant={}\trejected_discordant={}",
                column + 1,
                summary.units,
                summary.assigned,
                summary.no_feature,
                summary.ambiguous,
                summary.missing_nh,
                summary.multimapping,
                summary.rejected_nh,
                summary.discordant,
                summary.rejected_discordant
            );
        }
    }

    for (row, region) in regions.iter().enumerate() {
        write!(out, "{}", region.payload)?;
        for position in row * columns..(row + 1) * columns {
            if weighted {
                write!(out, "\t{}", fractional[position].sum)?;
            } else {
                write!(out, "\t{}", counters[position])?;
            }
        }
        writeln!(out)?;
    }
    Ok(())
}

fn take_memory(available: &mut usize, count: usize, unit: usize) -> Result<(), Error> {
    *available = count
        .checked_mul(unit)
        .and_then(|bytes| available.checked_sub(bytes))
        .ok_or_else(|| {
            invalid("multicov exceeds the managed memory budget; raise --memory-limit")
        })?;
    Ok(())
}

fn write_bed6(out: Output<'_>, record: Alignment<'_>, span: Interval) -> Result<(), Error> {
    let first = if record.flags.is_first_segment() {
        "/1"
    } else {
        ""
    };
    let last = if record.flags.is_last_segment() {
        "/2"
    } else {
        ""
    };
    let strand = match record.strand {
        Strand::Plus => '+',
        Strand::Minus => '-',
        Strand::Unknown => '.',
    };
    write!(
        out,
        "{}\t{}\t{}\t{}{first}{last}\t{}\t{strand}",
        record.contig,
        span.start(),
        span.end(),
        record.name,
        record.mapping_quality.unwrap_or(255),
    )?;
    Ok(())
}

fn write_bed12(out: Output<'_>, record: Alignment<'_>, split_deletions: bool) -> Result<(), Error> {
    let count = record.blocks(split_deletions).count();
    if count == 0 {
        return Err(invalid("alignment has no nonempty BED12 blocks"));
    }
    let span = record.interval();
    write_bed6(out, record, span)?;
    write!(
        out,
        "\t{}\t{}\t255,0,0\t{count}\t",
        span.start(),
        span.end()
    )?;
    for (position, block) in record.blocks(split_deletions).enumerate() {
        if position > 0 {
            write!(out, ",")?;
        }
        write!(out, "{}", block.len())?;
    }
    write!(out, "\t")?;
    for (position, block) in record.blocks(split_deletions).enumerate() {
        if position > 0 {
            write!(out, ",")?;
        }
        write!(out, "{}", block.start() - span.start())?;
    }
    writeln!(out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::schema;

    #[test]
    fn bedtobam_writes_reference_order_mapping_quality_and_blocked_cigar() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("regions.bed");
        let genome = directory.path().join("genome.sizes");
        std::fs::write(&genome, "other\t500\nctg\t100\n").unwrap();
        std::fs::write(&path, "ctg\t7\t18\tfeature\t0\t-\t7\t18\t0\t2\t2,6\t0,5\n").unwrap();
        let args = Args::parse(
            &schema("bedtobam").unwrap(),
            [
                "-i",
                path.to_str().unwrap(),
                "-g",
                genome.to_str().unwrap(),
                "-bed12",
                "-ubam",
                "-mapq",
                "31",
            ]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        )
        .unwrap();
        let mut output = Vec::new();
        bedtobam(&args, &mut output).unwrap();

        let mut bam = AlignmentReader::from_reader(io::Cursor::new(output), None).unwrap();
        let header = bam.header().reference_sequences();
        assert_eq!(header.get_index_of(&b"other"[..]), Some(0));
        assert_eq!(header.get_index_of(&b"ctg"[..]), Some(1));
        let record = bam.next_mapped().unwrap().unwrap();
        assert_eq!(
            (
                record.contig,
                record.name,
                record.strand,
                record.mapping_quality
            ),
            ("ctg", "feature", Strand::Minus, Some(31))
        );
        assert_eq!(record.interval(), Interval::new(7, 18).unwrap());
        assert_eq!(
            record.cigar(),
            [
                Op::new(Kind::Match, 2),
                Op::new(Kind::Skip, 3),
                Op::new(Kind::Match, 6),
            ]
        );
        assert!(bam.next_mapped().unwrap().is_none());
    }

    #[test]
    fn bedtobam_rejects_features_outside_reference_length() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("regions.bed");
        let genome = directory.path().join("genome.sizes");
        std::fs::write(&genome, "ctg\t100\n").unwrap();
        std::fs::write(&path, "ctg\t99\t101\n").unwrap();
        let args = Args::parse(
            &schema("bedtobam").unwrap(),
            ["-i", path.to_str().unwrap(), "-g", genome.to_str().unwrap()]
                .into_iter()
                .map(str::to_owned)
                .collect(),
        )
        .unwrap();
        assert!(
            matches!(bedtobam(&args, &mut Vec::new()), Err(Error::Invalid(message)) if message.contains("outside BAM reference"))
        );
    }

    #[test]
    fn converts_spliced_sam_to_bed6_bed12_and_split_deletions() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("read.sam");
        std::fs::write(
            &path,
            "@SQ\tSN:ctg\tLN:100\nr\t81\tctg\t8\t33\t2M3N3M1D2M\t=\t20\t0\tAAAAAAA\t*\n",
        )
        .unwrap();
        for (option, expected) in [
            ("-cigar", "ctg\t7\t18\tr/1\t33\t-\t2M3N3M1D2M\n"),
            (
                "-bed12",
                "ctg\t7\t18\tr/1\t33\t-\t7\t18\t255,0,0\t2\t2,6\t0,5\n",
            ),
            (
                "-splitD",
                "ctg\t7\t9\tr/1\t33\t-\nctg\t12\t15\tr/1\t33\t-\nctg\t16\t18\tr/1\t33\t-\n",
            ),
        ] {
            let args = Args::parse(
                &schema("bamtobed").unwrap(),
                vec!["-i".into(), path.to_str().unwrap().into(), option.into()],
            )
            .unwrap();
            let mut output = Vec::new();
            bamtobed(&args, &mut output).unwrap();
            assert_eq!(output, expected.as_bytes());
        }
    }

    #[test]
    fn multicov_counts_each_alignment_once_and_applies_flag_filters() {
        let directory = tempfile::tempdir().unwrap();
        let first = directory.path().join("first.sam");
        let second = directory.path().join("second.sam");
        let regions = directory.path().join("regions.bed");
        std::fs::write(
            &first,
            "@SQ\tSN:ctg\tLN:100\nspliced\t0\tctg\t1\t40\t5M10N5M\t*\t0\t0\tAAAAAAAAAA\t*\nduplicate\t1024\tctg\t1\t60\t4M\t*\t0\t0\tAAAA\t*\n",
        ).unwrap();
        std::fs::write(
            &second,
            "@SQ\tSN:ctg\tLN:100\nlow\t0\tctg\t1\t1\t4M\t*\t0\t0\tAAAA\t*\nminus\t16\tctg\t1\t20\t4M\t*\t0\t0\tAAAA\t*\n",
        ).unwrap();
        std::fs::write(&regions, "ctg\t0\t20\tspan\t0\t+\nctg\t6\t10\tgap\t0\t+\n").unwrap();
        let args = Args::parse(
            &schema("multicov").unwrap(),
            [
                "-bed",
                regions.to_str().unwrap(),
                "-bams",
                first.to_str().unwrap(),
                second.to_str().unwrap(),
                "-split",
                "-s",
                "-q",
                "10",
            ]
            .into_iter()
            .map(str::to_owned)
            .collect(),
        )
        .unwrap();
        let mut output = Vec::new();
        multicov(&args, &mut output).unwrap();
        assert_eq!(
            output,
            b"ctg\t0\t20\tspan\t0\t+\t1\t0\nctg\t6\t10\tgap\t0\t+\t0\t0\n"
        );
    }
}
