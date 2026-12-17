use super::*;
use kira_intervals::{Strand, algorithms::merge, formats::split_blocks};
use std::io::{BufWriter, Read, Seek, SeekFrom};
use tempfile::{NamedTempFile, SpooledTempFile};

mod faidx;
const SEQUENCE_BUFFER: usize = 64 * 1024;

pub(super) fn run(command: &str, args: &Args, out: Output<'_>) -> Result<(), Error> {
    let fasta_path = args.require("-fi")?;
    let intervals_path = args.require("-bed")?;
    check_stdin([fasta_path, intervals_path])?;
    let execute = |out: Output<'_>| {
        let mut memory = args.budget.remaining;
        let (intervals, format) = args.reader(intervals_path, "--format")?;
        let manifest = args.get("--verify-reference");
        let reference = if command != "maskfasta"
            && !args.has("-fullHeader")
            && !matches!(fasta_path, "-" | "stdin")
            && Path::new(&format!("{fasta_path}.fai")).try_exists()?
        {
            faidx::open(fasta_path, &args.references, &mut memory, manifest)?
        } else {
            if manifest.is_some() {
                return Err(invalid(
                    "--verify-reference requires indexed FASTA without -fullHeader",
                ));
            }
            Reference::read(
                open_text(fasta_path, args.buffer()?)?,
                args.has("-fullHeader"),
                &args.references,
                &mut memory,
            )?
        };
        match command {
            "getfasta" => getfasta(args, reference, intervals, format, out),
            "maskfasta" => maskfasta(args, reference, intervals, memory, out),
            "nuc" => nuc(args, reference, intervals, memory, out),
            _ => Err(invalid(format!("unsupported sequence command {command}"))),
        }
    };
    if let Some(path) = args
        .get("-fo")
        .filter(|path| !matches!(*path, "stdout" | "-"))
    {
        let path = Path::new(path);
        for input in [fasta_path, intervals_path] {
            let input = Path::new(input);
            if input == path
                || input
                    .canonicalize()
                    .ok()
                    .zip(path.canonicalize().ok())
                    .is_some_and(|(input, output)| input == output)
            {
                return Err(invalid("sequence output must differ from all inputs"));
            }
        }
        let parent = path
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        let mut temporary = NamedTempFile::new_in(parent)?;
        {
            let mut writer = BufWriter::new(temporary.as_file_mut());
            execute(&mut writer)?;
            writer.flush()?;
        }
        temporary.as_file().sync_all()?;
        temporary.persist(path).map_err(|error| error.error)?;
        Ok(())
    } else {
        execute(out)
    }
}

struct Contig {
    name: String,
    offset: u64,
    len: u64,
}

struct Reference {
    contigs: Vec<Contig>,
    ids: BTreeMap<String, usize>,
    data: SpooledTempFile,
    indexed: Option<faidx::Indexed>,
    first_line_width: u64,
}

impl Reference {
    fn read(
        mut input: impl BufRead,
        full_header: bool,
        references: &ReferenceDictionary,
        memory: &mut usize,
    ) -> Result<Self, Error> {
        let spool_size = (*memory / 8).min(64 * 1024 * 1024);
        *memory -= 2 * spool_size;
        let mut data = BufWriter::new(SpooledTempFile::new(spool_size));
        let mut contigs: Vec<Contig> = Vec::new();
        let mut ids = BTreeMap::new();
        let mut offset = 0_u64;
        let mut starts_line = true;
        let mut first_line_width = None;
        let mut line_bases = 0_u64;
        let mut header = Vec::new();
        loop {
            let chunk = input.fill_buf()?;
            let Some(&first) = chunk.first() else {
                break;
            };
            if starts_line && first == b'>' {
                header.clear();
                let limit = (*memory).min(kira_intervals::formats::DEFAULT_MAX_LINE);
                (&mut input)
                    .take(limit as u64 + 1)
                    .read_until(b'\n', &mut header)?;
                if header.len() > limit {
                    return Err(invalid("FASTA header exceeds its line or memory limit"));
                }
                let decoded = std::str::from_utf8(&header[1..])
                    .map_err(|_| invalid("FASTA header is not valid UTF-8"))?
                    .trim_end_matches(['\r', '\n']);
                let id = decoded
                    .split_ascii_whitespace()
                    .next()
                    .ok_or_else(|| invalid("empty FASTA header"))?;
                let name = references.canonical(if full_header { decoded } else { id });
                if name
                    .bytes()
                    .any(|byte| byte.is_ascii_control() && byte != b'\t')
                {
                    return Err(invalid("FASTA header contains a control character"));
                }
                let estimate = 2 * name.len() + 192;
                *memory = memory
                    .checked_sub(estimate)
                    .ok_or_else(|| invalid("FASTA dictionary exceeds managed memory budget"))?;
                if ids.insert(name.to_owned(), contigs.len()).is_some() {
                    return Err(invalid(format!("duplicate FASTA contig {name:?}")));
                }
                contigs.push(Contig {
                    name: name.to_owned(),
                    offset,
                    len: 0,
                });
                continue;
            }
            let newline = chunk.iter().position(|&byte| byte == b'\n');
            let text = &chunk[..newline.unwrap_or(chunk.len())];
            for bases in text
                .split(u8::is_ascii_whitespace)
                .filter(|part| !part.is_empty())
            {
                let contig = contigs
                    .last_mut()
                    .ok_or_else(|| invalid("FASTA sequence appears before a header"))?;
                if !bases.iter().copied().all(sequence_byte) {
                    return Err(invalid(format!(
                        "invalid sequence byte in FASTA contig {:?}",
                        contig.name
                    )));
                }
                offset = offset
                    .checked_add(bases.len() as u64)
                    .ok_or_else(|| invalid("FASTA reference length overflow"))?;
                contig.len = offset - contig.offset;
                line_bases += bases.len() as u64;
                data.write_all(bases)?;
            }
            let consumed = text.len() + usize::from(newline.is_some());
            input.consume(consumed);
            starts_line = newline.is_some();
            if starts_line {
                if first_line_width.is_none() && line_bases != 0 {
                    first_line_width = Some(line_bases);
                }
                line_bases = 0;
            }
        }
        if contigs.is_empty() {
            return Err(invalid("input contains no FASTA headers"));
        }
        for contig in &contigs {
            references.declare(&contig.name, Some(contig.len), None)?;
        }
        data.flush()?;
        let data = data.into_inner().map_err(|error| error.into_error())?;
        Ok(Self {
            contigs,
            ids,
            data,
            indexed: None,
            first_line_width: first_line_width.unwrap_or(line_bases.max(1)),
        })
    }

    fn locate(&mut self, record: &Record) -> Result<usize, Error> {
        let &id = self
            .ids
            .get(&record.contig)
            .ok_or_else(|| invalid(format!("unknown FASTA contig {:?}", record.contig)))?;
        let contig = &self.contigs[id];
        if record.interval.end() > contig.len {
            return Err(invalid(format!(
                "interval {}:{}-{} exceeds FASTA contig length {}",
                record.contig,
                record.interval.start(),
                record.interval.end(),
                contig.len
            )));
        }
        if let Some(indexed) = &mut self.indexed {
            indexed.validate_contig(contig, id)?;
        }
        Ok(id)
    }

    fn bases(&mut self, id: usize, start: u64, data: &mut [u8]) -> Result<(), Error> {
        if let Some(indexed) = &mut self.indexed {
            return indexed.read(&self.contigs[id], id, start, data);
        }
        self.data
            .seek(SeekFrom::Start(self.contigs[id].offset + start))?;
        self.data.read_exact(data)?;
        Ok(())
    }

    fn visit(
        &mut self,
        id: usize,
        spans: &[Interval],
        reverse: bool,
        rna: bool,
        mut consume: impl FnMut(&[u8]) -> Result<(), Error>,
    ) -> Result<(), Error> {
        let spans = spans.iter();
        let mut buffer = [0; SEQUENCE_BUFFER];
        if reverse {
            for span in spans.rev() {
                let mut end = span.end();
                while end > span.start() {
                    let len = (end - span.start()).min(buffer.len() as u64) as usize;
                    end -= len as u64;
                    let data = &mut buffer[..len];
                    self.bases(id, end, data)?;
                    data.reverse();
                    for base in &mut *data {
                        *base = complement(*base, rna);
                    }
                    consume(data)?;
                }
            }
        } else {
            for span in spans {
                let mut start = span.start();
                let mut remaining = span.len();
                while remaining != 0 {
                    let len = remaining.min(buffer.len() as u64) as usize;
                    self.bases(id, start, &mut buffer[..len])?;
                    start += len as u64;
                    consume(&buffer[..len])?;
                    remaining -= len as u64;
                }
            }
        }
        Ok(())
    }
}

fn sequence_byte(byte: u8) -> bool {
    byte.is_ascii_alphabetic() || matches!(byte, b'-' | b'.' | b'*' | b'?')
}

fn complement(base: u8, rna: bool) -> u8 {
    let result = match base.to_ascii_uppercase() {
        b'A' => {
            if rna {
                b'U'
            } else {
                b'T'
            }
        }
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    };
    if base.is_ascii_lowercase() {
        result.to_ascii_lowercase()
    } else {
        result
    }
}

fn getfasta(
    args: &Args,
    mut reference: Reference,
    intervals: Reader,
    format: Format,
    out: Output<'_>,
) -> Result<(), Error> {
    args.one_of(&["-name", "-name+", "-nameOnly"])?;
    args.one_of(&["-tab", "-bedOut"])?;
    let stranded = args.has("-s");
    let name_only = args.has("-nameOnly");
    let name_prefix = args.has("-name") || args.has("-name+");
    if (name_only || name_prefix) && format != Format::Bed {
        return Err(invalid("named FASTA output requires BED input"));
    }
    if args.has("-split") && format != Format::Bed {
        return Err(invalid("getfasta -split requires BED input"));
    }
    for record in records(intervals) {
        let record = record?;
        if record.interval.is_empty() {
            continue;
        }
        let id = reference.locate(&record)?;
        let spans = if args.has("-split") {
            split_blocks(&record, format)?
        } else {
            vec![record.interval]
        };
        if args.has("-bedOut") {
            write!(out, "{}\t", record.payload)?;
        } else {
            if !args.has("-tab") {
                out.write_all(b">")?;
            }
            if name_only || name_prefix {
                let name = record.payload.split('\t').nth(3).unwrap_or("");
                write!(out, "{name}")?;
                if name_prefix {
                    out.write_all(b"::")?;
                }
            }
            if !name_only {
                write!(
                    out,
                    "{}:{}-{}",
                    record.contig,
                    record.interval.start(),
                    record.interval.end()
                )?;
            }
            if stranded {
                let strand = match record.strand {
                    Strand::Plus => '+',
                    Strand::Minus => '-',
                    Strand::Unknown => '.',
                };
                write!(out, "({strand})")?;
            }
            out.write_all(if args.has("-tab") { b"\t" } else { b"\n" })?;
        }
        reference.visit(
            id,
            &spans,
            stranded && record.strand == Strand::Minus,
            args.has("-rna"),
            |bases| {
                out.write_all(bases)?;
                Ok(())
            },
        )?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

fn maskfasta(
    args: &Args,
    mut reference: Reference,
    intervals: Reader,
    mut memory: usize,
    out: Output<'_>,
) -> Result<(), Error> {
    args.one_of(&["-mc", "-soft"])?;
    let soft = args.has("-soft");
    let replacement = args.get("-mc").unwrap_or("N").as_bytes();
    if replacement.len() != 1 || !sequence_byte(replacement[0]) {
        return Err(invalid("-mc requires one ASCII sequence character"));
    }
    let replacement = replacement[0];
    let mut masks = vec![Vec::new(); reference.contigs.len()];
    for record in records(intervals) {
        let record = record?;
        let id = reference.locate(&record)?;
        if !record.interval.is_empty() {
            memory = memory
                .checked_sub(4 * size_of::<Interval>())
                .ok_or_else(|| invalid("FASTA mask intervals exceed managed memory budget"))?;
            masks[id].push(record.interval);
        }
    }
    let width = reference.first_line_width;
    let mut buffer = [0; SEQUENCE_BUFFER];
    for (contig, mask) in reference.contigs.iter().zip(masks) {
        let mask = merge(mask, 0);
        let mut mask = mask.iter().peekable();
        writeln!(out, ">{}", contig.name)?;
        reference.data.seek(SeekFrom::Start(contig.offset))?;
        let mut start = 0;
        let mut line = 0;
        while start < contig.len {
            let len = (contig.len - start)
                .min(buffer.len() as u64)
                .min(width - line) as usize;
            let end = start + len as u64;
            let bases = &mut buffer[..len];
            reference.data.read_exact(bases)?;
            while let Some(span) = mask.peek().filter(|span| span.start() < end) {
                let left = span.start().saturating_sub(start) as usize;
                let right = (span.end().min(end) - start) as usize;
                if soft {
                    bases[left..right].make_ascii_lowercase();
                } else {
                    bases[left..right].fill(replacement);
                }
                if span.end() > end {
                    break;
                }
                mask.next();
            }
            out.write_all(bases)?;
            start = end;
            line += len as u64;
            if line == width || start == contig.len {
                out.write_all(b"\n")?;
                line = 0;
            }
        }
    }
    Ok(())
}

struct Pattern {
    bases: Vec<u8>,
    prefixes: Vec<usize>,
    ignore_case: bool,
}

impl Pattern {
    fn new(text: &str, ignore_case: bool, memory: usize) -> Result<Self, Error> {
        if text.is_empty() || !text.bytes().all(sequence_byte) {
            return Err(invalid("-pattern requires a nonempty ASCII sequence"));
        }
        if text.len() > memory / (size_of::<usize>() + 1) {
            return Err(invalid("nucleotide pattern exceeds managed memory budget"));
        }
        let mut bases = text.as_bytes().to_vec();
        if ignore_case {
            bases.make_ascii_uppercase();
        }
        let mut prefixes = vec![0; bases.len()];
        let mut len = 0;
        for index in 1..bases.len() {
            len = Self::advance(&bases, &prefixes, len, bases[index]);
            prefixes[index] = len;
        }
        Ok(Self {
            bases,
            prefixes,
            ignore_case,
        })
    }

    fn advance(bases: &[u8], prefixes: &[usize], mut len: usize, base: u8) -> usize {
        while len > 0 && bases[len] != base {
            len = prefixes[len - 1];
        }
        len + usize::from(bases[len] == base)
    }

    fn count(&self, bases: &[u8], len: &mut usize, count: &mut u64) {
        for &base in bases {
            let base = if self.ignore_case {
                base.to_ascii_uppercase()
            } else {
                base
            };
            *len = Self::advance(&self.bases, &self.prefixes, *len, base);
            if *len == self.bases.len() {
                *count += 1;
                *len = self.prefixes[*len - 1];
            }
        }
    }
}

fn nuc(
    args: &Args,
    mut reference: Reference,
    intervals: Reader,
    memory: usize,
    out: Output<'_>,
) -> Result<(), Error> {
    let include_sequence = args.has("-seq");
    let pattern = args
        .get("-pattern")
        .map(|text| Pattern::new(text, args.has("-C"), memory))
        .transpose()?;
    let mut input_columns = None;
    for record in records(intervals) {
        let record = record?;
        if record.interval.is_empty() {
            continue;
        }
        let id = reference.locate(&record)?;
        let columns = record.payload.split('\t').count();
        match input_columns {
            Some(expected) if expected != columns => {
                return Err(invalid("nuc requires a consistent number of input columns"));
            }
            None => {
                input_columns = Some(columns);
                out.write_all(b"#")?;
                for index in 1..=columns {
                    write!(out, "{index}_usercol\t")?;
                }
                let names = [
                    "pct_at", "pct_gc", "num_A", "num_C", "num_G", "num_T", "num_N", "num_oth",
                    "seq_len",
                ];
                for (index, name) in names.iter().enumerate() {
                    if index != 0 {
                        out.write_all(b"\t")?;
                    }
                    write!(out, "{}_{name}", columns + index + 1)?;
                }
                if include_sequence {
                    write!(out, "\t{}_seq", columns + 10)?;
                }
                if pattern.is_some() {
                    write!(
                        out,
                        "\t{}_user_patt_count",
                        columns + 10 + usize::from(include_sequence)
                    )?;
                }
                out.write_all(b"\n")?;
            }
            _ => {}
        }
        let mut counts = [0_u64; 6];
        let mut pattern_count = 0;
        let mut matched_prefix = 0;
        let reverse = args.has("-s") && record.strand == Strand::Minus;
        let spans = [record.interval];
        reference.visit(id, &spans, reverse, false, |bases| {
            for &base in bases {
                let index = match base.to_ascii_uppercase() {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' | b'U' => 3,
                    b'N' => 4,
                    _ => 5,
                };
                counts[index] += 1;
            }
            if let Some(pattern) = &pattern {
                pattern.count(bases, &mut matched_prefix, &mut pattern_count);
            }
            Ok(())
        })?;
        let [a, c, g, t, n, other] = counts;
        let len = record.interval.len();
        let at = (a + t) as f32 / len as f32;
        let gc = (c + g) as f32 / len as f32;
        write!(
            out,
            "{}\t{at:.6}\t{gc:.6}\t{a}\t{c}\t{g}\t{t}\t{n}\t{other}\t{len}",
            record.payload
        )?;
        if include_sequence {
            out.write_all(b"\t")?;
            reference.visit(id, &spans, reverse, false, |bases| {
                out.write_all(bases)?;
                Ok(())
            })?;
        }
        if pattern.is_some() {
            write!(out, "\t{pattern_count}")?;
        }
        out.write_all(b"\n")?;
    }
    Ok(())
}

pub(super) struct VariantReference {
    source: Reference,
    _charge: Reservation,
}

impl VariantReference {
    pub(super) fn open(args: &Args, path: &str) -> Result<Self, Error> {
        let initial = args.memory().available();
        let mut memory = initial;
        let source =
            if !matches!(path, "-" | "stdin") && Path::new(&format!("{path}.fai")).try_exists()? {
                faidx::open(path, &args.references, &mut memory, None)?
            } else {
                Reference::read(
                    open_text(path, args.buffer()?)?,
                    false,
                    &args.references,
                    &mut memory,
                )?
            };
        Ok(Self {
            source,
            _charge: args.memory().reserve(Class::Index, initial - memory)?,
        })
    }

    pub(super) fn check(
        &mut self,
        row: kira_intervals::formats::RecordView<'_>,
    ) -> Result<(), Error> {
        let &id = self
            .source
            .ids
            .get(row.contig)
            .ok_or_else(|| invalid(format!("unknown FASTA contig {:?}", row.contig)))?;
        if let Some(indexed) = &mut self.source.indexed {
            indexed.validate_contig(&self.source.contigs[id], id)?;
        }
        let expected = row
            .payload
            .split('\t')
            .nth(3)
            .ok_or_else(|| invalid("missing REF allele"))?
            .as_bytes();
        let start = row
            .payload
            .split('\t')
            .nth(1)
            .and_then(|s| s.parse::<u64>().ok())
            .and_then(|pos| pos.checked_sub(1))
            .ok_or_else(|| invalid("invalid VCF position"))?;
        let end = start
            .checked_add(expected.len() as u64)
            .ok_or_else(|| invalid("REF coordinate overflow"))?;
        if end > self.source.contigs[id].len {
            return Err(invalid("REF exceeds FASTA length"));
        }
        let mut offset = 0;
        self.source
            .visit(id, &[Interval::new(start, end)?], false, false, |chunk| {
                if !chunk.eq_ignore_ascii_case(&expected[offset..offset + chunk.len()]) {
                    return Err(invalid(format!(
                        "VCF REF mismatch at {}:{}",
                        row.contig,
                        start + 1
                    )));
                }
                offset += chunk.len();
                Ok(())
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kira_intervals::Hardware;
    use std::fs;

    fn invoke(
        command: &str,
        fasta: &Path,
        coordinates: &Path,
        flags: &[&str],
    ) -> Result<Vec<u8>, Error> {
        let args = [
            command,
            "-fi",
            fasta.to_str().unwrap(),
            "-bed",
            coordinates.to_str().unwrap(),
        ]
        .into_iter()
        .chain(flags.iter().copied())
        .map(str::to_owned);
        let mut output = Vec::new();
        crate::cli::run(args, Hardware::detect()?.backend(), &mut output)?;
        Ok(output)
    }

    #[test]
    fn getfasta_preserves_bed_order_and_reverse_complements_split_blocks() {
        let directory = tempfile::tempdir().unwrap();
        let fasta = directory.path().join("test.fa");
        let bed = directory.path().join("test.bed");
        fs::write(&fasta, b">ctg description\r\nAAaa\r\nCCGG\r\nTTNN").unwrap();
        fs::write(
            &bed,
            b"ctg\t1\t7\tread\t0\t-\t1\t7\t0\t2\t2,3,\t0,3,\nctg\t0\t2\tfirst\t0\t+\t0\t2\t0\t1\t2,\t0,\n",
        )
        .unwrap();
        assert_eq!(
            invoke(
                "getfasta",
                &fasta,
                &bed,
                &["-s", "-split", "-name", "-tab", "--buffer-size", "2"]
            )
            .unwrap(),
            b"read::ctg:1-7(-)\tCGGtT\nfirst::ctg:0-2(+)\tAA\n"
        );
    }

    #[test]
    fn maskfasta_merges_masks_and_preserves_output_on_late_error() {
        let directory = tempfile::tempdir().unwrap();
        let fasta = directory.path().join("test.fa");
        let bed = directory.path().join("test.bed");
        let destination = directory.path().join("masked.fa");
        fs::write(&fasta, b">ctg description\nAACC\nGGTT\n").unwrap();
        fs::write(&bed, b"ctg\t2\t6\nctg\t1\t3\n").unwrap();
        assert_eq!(
            invoke("maskfasta", &fasta, &bed, &[]).unwrap(),
            b">ctg\nANNN\nNNTT\n"
        );
        fs::write(&destination, b"existing output").unwrap();
        fs::write(&bed, b"ctg\t1\t3\nctg\t2\t9\n").unwrap();
        assert!(
            invoke(
                "maskfasta",
                &fasta,
                &bed,
                &["-fo", destination.to_str().unwrap()]
            )
            .is_err()
        );
        assert_eq!(fs::read(&destination).unwrap(), b"existing output");
    }

    #[test]
    fn nuc_reports_exact_columns_counts_and_overlapping_patterns() {
        let directory = tempfile::tempdir().unwrap();
        let fasta = directory.path().join("test.fa");
        let bed = directory.path().join("test.bed");
        fs::write(&fasta, b">ctg\naAaACGTUNx\n").unwrap();
        fs::write(&bed, b"ctg\t0\t10\n").unwrap();
        assert_eq!(
            invoke("nuc", &fasta, &bed, &["-pattern", "aa", "-C", "-seq"]).unwrap(),
            b"#1_usercol\t2_usercol\t3_usercol\t4_pct_at\t5_pct_gc\t6_num_A\t7_num_C\t8_num_G\t9_num_T\t10_num_N\t11_num_oth\t12_seq_len\t13_seq\t14_user_patt_count\nctg\t0\t10\t0.600000\t0.200000\t4\t1\t1\t2\t1\t1\t10\taAaACGTUNx\t3\n"
        );
    }

    #[test]
    fn pattern_matches_across_chunks() {
        let pattern = Pattern::new("aca", true, 100).unwrap();
        let mut prefix = 0;
        let mut count = 0;
        for bases in [b"AC".as_slice(), b"A", b"cAc", b"Ax"] {
            pattern.count(bases, &mut prefix, &mut count);
        }
        assert_eq!(count, 3);
    }
}
