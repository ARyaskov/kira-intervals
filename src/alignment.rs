//! Borrowed interval views over SAM, BAM, and CRAM records.

use std::{fs::File, io, path::Path};

use noodles_fasta as fasta;
use noodles_sam::header::record::value::map::reference_sequence::tag::MOLECULE_TOPOLOGY;
use noodles_sam::{
    Header,
    alignment::{
        RecordBuf,
        record::{
            Flags,
            cigar::{Op, op::Kind},
        },
    },
};

use crate::{
    Error, Hardware, Interval, Strand,
    blocks::Blocks,
    formats::{BlockPolicy, ReferenceBounds, alignment_interval, sam_tags},
};

/// A mapped alignment borrowing its reference name and CIGAR.
#[derive(Clone, Copy, Debug)]
pub struct Alignment<'a> {
    pub contig: &'a str,
    interval: Interval,
    pub strand: Strand,
    pub name: &'a str,
    pub read_group: Option<&'a str>,
    pub flags: Flags,
    pub mapping_quality: Option<u8>,
    cigar: &'a [Op],
}

impl<'a> Alignment<'a> {
    /// View a decoded record directly. Unmapped records return `None`.
    pub fn from_record(header: &'a Header, record: &'a RecordBuf) -> Result<Option<Self>, Error> {
        let flags = record.flags();
        if flags.is_unmapped() {
            return Ok(None);
        }
        let (contig, reference) = record
            .reference_sequence_id()
            .and_then(|id| header.reference_sequences().get_index(id))
            .ok_or_else(|| invalid("mapped alignment has no valid reference ID"))?;
        let contig = field(contig.as_ref(), "reference name")?;
        let name = record
            .name()
            .map_or(Ok("*"), |value| field(value.as_ref(), "read name"))?;
        let start = record
            .alignment_start()
            .map(|position| usize::from(position) as u64 - 1)
            .ok_or_else(|| invalid("mapped alignment has no start position"))?;
        let cigar = record.cigar().as_ref();
        let mut end = start;
        for operation in cigar {
            if operation.is_empty() {
                return Err(invalid("alignment CIGAR contains a zero-length operation"));
            }
            if operation.kind().consumes_reference() {
                end = end
                    .checked_add(operation.len() as u64)
                    .ok_or_else(|| invalid("alignment CIGAR span overflows u64"))?;
            }
        }
        let bounds = ReferenceBounds::new(
            reference.length().get() as u64,
            reference
                .other_fields()
                .get(&MOLECULE_TOPOLOGY)
                .map(AsRef::as_ref),
        )?;
        let interval = alignment_interval(start, end, Some(bounds))?;
        let strand = if flags.is_reverse_complemented() {
            Strand::Minus
        } else {
            Strand::Plus
        };
        use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};
        let read_group = match record.data().get(&Tag::READ_GROUP) {
            Some(Value::String(group)) => Some(
                std::str::from_utf8(group.as_ref())
                    .map_err(|_| invalid("invalid read group name"))?,
            ),
            Some(_) => return Err(invalid("invalid read group tag")),
            None => None,
        };
        let read_group = sam_tags::validate_group(read_group, |name| {
            let groups = header.read_groups();
            groups.is_empty() || groups.contains_key(name.as_bytes())
        })?;
        Ok(Some(Self {
            read_group,
            contig,
            interval,
            strand,
            name,
            flags,
            mapping_quality: record.mapping_quality().map(u8::from),
            cigar,
        }))
    }

    /// Return the decoded CIGAR operations.
    pub fn cigar(&self) -> &'a [Op] {
        self.cigar
    }

    /// Return the half-open extent of all reference-consuming operations.
    pub fn interval(&self) -> Interval {
        self.interval
    }

    /// Iterate over nonempty blocks separated by reference skips (`N`).
    ///
    /// With `split_deletions`, deletions (`D`) also separate blocks. Other
    /// reference-consuming operations contribute to the current block.
    pub fn blocks(&self, split_deletions: bool) -> impl Iterator<Item = Interval> + use<'a> {
        self.project(BlockPolicy {
            split_skips: true,
            split_deletions,
        })
    }

    /// Retain the ordered reference blocks under a caller's split policy.
    pub fn projected_blocks(&self, policy: BlockPolicy) -> Blocks {
        Blocks::decoded(self.project(policy).collect())
    }

    /// Project aligned blocks according to the caller's coverage semantics.
    pub fn project(&self, policy: BlockPolicy) -> impl Iterator<Item = Interval> + use<'a> {
        let mut rest = self.cigar;
        let mut start = self.interval.start();
        let mut cursor = start;
        std::iter::from_fn(move || {
            while let Some((operation, tail)) = rest.split_first() {
                rest = tail;
                let kind = operation.kind();
                if kind.consumes_reference() {
                    let before = cursor;
                    // The checked full span validates every intermediate coordinate.
                    cursor += operation.len() as u64;
                    if match kind {
                        Kind::Skip => policy.separates(b'N'),
                        Kind::Deletion => policy.separates(b'D'),
                        _ => false,
                    } {
                        let block_start = std::mem::replace(&mut start, cursor);
                        if block_start < before {
                            return Some(span(block_start, before));
                        }
                    }
                }
            }
            let block_start = std::mem::replace(&mut start, cursor);
            (block_start < cursor).then(|| span(block_start, cursor))
        })
    }
}

type Input = Box<dyn io::Read + Send>;
type Stream = io::BufReader<Input>;

enum Decoder {
    Sam(noodles_sam::io::Reader<Stream>),
    Bam(noodles_bam::io::Reader<Stream>),
    Cram(Box<noodles_cram::io::BufReader<Stream>>),
}

// Read across short reads, then replay the signature without seeking or reopening stdin.
fn probe(mut input: impl io::Read + Send + 'static) -> io::Result<([u8; 4], Input)> {
    use io::Read;
    let mut prefix = [0; 4];
    let mut bytes = Vec::with_capacity(4);
    input.by_ref().take(4).read_to_end(&mut bytes)?;
    prefix[..bytes.len()].copy_from_slice(&bytes);
    let replay = io::Cursor::new(bytes).chain(input);
    Ok((prefix, Box::new(replay)))
}

impl Decoder {
    fn open(
        input: impl io::Read + Send + 'static,
        reference: Option<&Path>,
    ) -> io::Result<(Self, Header)> {
        let (magic, stream) = probe(input)?;
        if &magic == b"CRAM" {
            let repository = reference
                .map(|path| fasta::io::indexed_reader::Builder::default().build_from_path(path))
                .transpose()?
                .map(fasta::repository::adapters::IndexedReader::new)
                .map(fasta::Repository::new)
                .unwrap_or_default();
            let mut reader = noodles_cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repository)
                .build_from_reader(io::BufReader::with_capacity(1 << 20, stream));
            let header = reader.read_header()?;
            return Ok((
                Self::Cram(Box::new(noodles_cram::io::BufReader::new(reader))),
                header,
            ));
        }
        let (magic, stream) = if magic.starts_with(&[0x1f, 0x8b]) {
            probe(noodles_bgzf::io::Reader::new(stream))?
        } else {
            (magic, stream)
        };
        let stream = io::BufReader::with_capacity(1 << 20, stream);
        if &magic == b"BAM\x01" {
            let mut reader = noodles_bam::io::Reader::from(stream);
            let header = reader.read_header()?;
            Ok((Self::Bam(reader), header))
        } else {
            let mut reader = noodles_sam::io::Reader::new(stream);
            let header = reader.read_header()?;
            Ok((Self::Sam(reader), header))
        }
    }
}

/// A reusable record buffer for streamed alignments decoded by noodles.
///
/// SAM, BGZF SAM, BAM, and CRAM are detected from their signatures. Reference
/// dependent CRAM requires an indexed FASTA passed as `reference`.
pub struct AlignmentReader {
    reader: Decoder,
    header: Header,
    record: RecordBuf,
}

impl AlignmentReader {
    /// Open a regular path or stdin (`-`).
    pub fn open(path: &Path, reference: Option<&Path>) -> Result<Self, Error> {
        if path == Path::new("-") {
            Self::from_reader(io::stdin(), reference)
        } else {
            let input = File::open(path)
                .map_err(|err| io::Error::new(err.kind(), format!("{}: {err}", path.display())))?;
            Self::from_reader(input, reference)
        }
    }

    /// Decode a possibly non-seekable input stream.
    pub fn from_reader(
        input: impl io::Read + Send + 'static,
        reference: Option<&Path>,
    ) -> Result<Self, Error> {
        Hardware::detect()?;
        let (reader, header) = Decoder::open(input, reference)
            .map_err(|err| invalid(format!("cannot open alignment stream: {err:#}")))?;
        for (name, sequence) in header.reference_sequences() {
            let name: &[u8] = name.as_ref();
            if name.is_empty() || !name.iter().all(u8::is_ascii_graphic) {
                return Err(invalid("SAM @SQ requires a valid SN reference name"));
            }
            ReferenceBounds::new(
                sequence.length().get() as u64,
                sequence
                    .other_fields()
                    .get(&MOLECULE_TOPOLOGY)
                    .map(AsRef::as_ref),
            )?;
        }
        Ok(Self {
            reader,
            header,
            record: RecordBuf::default(),
        })
    }

    /// Return the source header and reference dictionary.
    pub fn header(&self) -> &Header {
        &self.header
    }

    fn advance(&mut self) -> Result<bool, Error> {
        match &mut self.reader {
            Decoder::Sam(reader) => reader.read_record_buf(&self.header, &mut self.record),
            Decoder::Bam(reader) => reader.read_record_buf(&self.header, &mut self.record),
            Decoder::Cram(reader) => reader.read_record_buf(&self.header, &mut self.record),
        }
        .map(|n| n != 0)
        .map_err(|err| invalid(format!("cannot decode alignment record: {err:#}")))
    }

    /// Advance one record and borrow the decoded fields and their header.
    pub fn next_record(&mut self) -> Result<Option<(&Header, &RecordBuf)>, Error> {
        Ok(self.advance()?.then_some((&self.header, &self.record)))
    }

    /// Advance to the next mapped record and borrow its interval fields.
    pub fn next_mapped(&mut self) -> Result<Option<Alignment<'_>>, Error> {
        while self.advance()? {
            if !self.record.flags().is_unmapped() {
                return Alignment::from_record(&self.header, &self.record);
            }
        }
        Ok(None)
    }
}

fn field<'a>(value: &'a [u8], field: &str) -> Result<&'a str, Error> {
    let text = std::str::from_utf8(value)
        .map_err(|_| invalid(format!("alignment {field} is not valid UTF-8")))?;
    if text.is_empty()
        || text
            .bytes()
            .any(|byte| byte.is_ascii_control() || byte.is_ascii_whitespace())
    {
        return Err(invalid(format!(
            "alignment {field} is empty or contains a forbidden byte"
        )));
    }
    Ok(text)
}

fn span(start: u64, end: u64) -> Interval {
    Interval::new(start, end).expect("validated alignment block bounds")
}

fn invalid(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

#[cfg(test)]
#[path = "../tests/support/alignment.rs"]
mod fixture;

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const SAM: &[u8] = b"@SQ\tSN:ctg\tLN:100\n\
skip\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n\
r\t16\tctg\t8\t33\t2M3N3M1D2M\t*\t0\t0\tAAAAAAA\t*\n";

    struct ShortReads(Cursor<Vec<u8>>);

    impl io::Read for ShortReads {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = buf.len().min(1);
            self.0.read(&mut buf[..n])
        }
    }

    #[test]
    fn nonseekable_signature_detection_replays_every_byte() {
        use io::Write;

        let mut bgzf = noodles_bgzf::io::Writer::new(Vec::new());
        bgzf.write_all(&SAM[..2]).unwrap();
        bgzf.flush().unwrap();
        bgzf.write_all(&SAM[2..]).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("data.bam");
        fixture::transcode(SAM, &bam, None);
        for bytes in [
            SAM.to_vec(),
            bgzf.finish().unwrap(),
            std::fs::read(bam).unwrap(),
        ] {
            let mut reader =
                AlignmentReader::from_reader(ShortReads(Cursor::new(bytes)), None).unwrap();
            assert!(
                reader
                    .next_record()
                    .unwrap()
                    .unwrap()
                    .1
                    .flags()
                    .is_unmapped()
            );
            let mapped = reader.next_mapped().unwrap().unwrap();
            assert_eq!((mapped.name, mapped.interval()), ("r", span(7, 18)));
            assert!(reader.next_record().unwrap().is_none());
        }
    }

    #[test]
    fn bam_truncation_and_zero_length_records_are_not_clean_eof() {
        use io::Write;

        let encode = |raw: &[u8]| {
            let mut writer = noodles_bgzf::io::Writer::new(Vec::new());
            writer.write_all(raw).unwrap();
            writer.finish().unwrap()
        };
        let truncated = encode(b"BAM\x01\x08\0\0\0@SQ");
        assert!(AlignmentReader::from_reader(Cursor::new(truncated), None).is_err());
        let zero = encode(b"BAM\x01\0\0\0\0\0\0\0\0\0\0\0\0");
        let mut reader = AlignmentReader::from_reader(Cursor::new(zero), None).unwrap();
        assert!(reader.next_record().is_err());
    }

    #[test]
    fn projects_a_spliced_bam_round_trip_without_serializing_as_text() {
        let directory = tempfile::tempdir().unwrap();
        let bam = directory.path().join("records.bam");
        fixture::transcode(SAM, &bam, None);

        let mut bam = AlignmentReader::open(&bam, None).unwrap();
        let record = bam.next_mapped().unwrap().unwrap();
        assert_eq!(
            (
                record.contig,
                record.name,
                record.strand,
                record.mapping_quality
            ),
            ("ctg", "r", Strand::Minus, Some(33))
        );
        assert_eq!(record.interval, span(7, 18));
        assert_eq!(
            record.blocks(false).collect::<Vec<_>>(),
            [span(7, 9), span(12, 18)]
        );
        assert_eq!(
            record.blocks(true).collect::<Vec<_>>(),
            [span(7, 9), span(12, 15), span(16, 18)]
        );
        assert!(bam.next_mapped().unwrap().is_none());
    }

    #[test]
    fn rejects_an_alignment_past_the_end_of_the_reference() {
        let sam = b"@SQ\tSN:ctg\tLN:10\nr\t0\tctg\t10\t30\t2M\t*\t0\t0\tAA\t*\n";
        let mut input = AlignmentReader::from_reader(Cursor::new(sam), None).unwrap();
        assert!(
            matches!(input.next_mapped(), Err(Error::Invalid(message)) if message.contains("reference length"))
        );
    }

    #[test]
    fn opens_reference_encoded_cram_with_indexed_fasta() {
        let directory = tempfile::tempdir().unwrap();
        let fasta = directory.path().join("reference.fa");
        std::fs::write(&fasta, format!(">ctg\n{}\n", "A".repeat(100))).unwrap();
        std::fs::write(
            directory.path().join("reference.fa.fai"),
            "ctg\t100\t5\t100\t101\n",
        )
        .unwrap();
        let sam = b"@SQ\tSN:ctg\tLN:100\nr\t0\tctg\t11\t31\t3M\t*\t0\t0\tAAA\tIII\n";
        let path = directory.path().join("records.cram");
        fixture::transcode(sam, &path, Some(&fasta));

        let mut input = AlignmentReader::open(&path, Some(&fasta)).unwrap();
        let alignment = input.next_mapped().unwrap().unwrap();
        assert_eq!(
            (
                alignment.contig,
                alignment.interval(),
                alignment.mapping_quality
            ),
            ("ctg", span(10, 13), Some(31))
        );
        assert!(input.next_mapped().unwrap().is_none());
    }
}
