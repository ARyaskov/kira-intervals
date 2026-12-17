//! Interval entries from either decoded alignments or the text parser.

use super::*;
use kira_intervals::{
    blocks::{Blocks, Projected},
    formats::{TsvColumns, VariantOverlap},
};

type Item = Result<(Entry, Option<Blocks>), Error>;

pub(super) enum Reader {
    Text(Box<super::Reader>),
    #[cfg(feature = "alignment")]
    Alignment(Box<Aligned>),
}

impl Reader {
    pub(super) fn open(
        args: &Args,
        path: &str,
        format_option: &str,
        payload: bool,
    ) -> Result<(Self, Format), Error> {
        let backend = args.get("--alignment-backend").unwrap_or("auto");
        if !matches!(backend, "auto" | "native" | "external") {
            return Err(invalid(
                "expected --alignment-backend auto, native, or external",
            ));
        }
        let explicit = args.get(format_option).or_else(|| args.get("--format"));
        let binary = matches!(tracks_io::kind(path, explicit).as_str(), "bam" | "cram");
        if binary && backend != "external" {
            #[cfg(feature = "alignment")]
            return Ok((
                Self::Alignment(Box::new(Aligned::open(
                    args,
                    path,
                    payload,
                    format_option == "--a-format" && args.has("-header"),
                )?)),
                Format::Sam,
            ));
            #[cfg(not(feature = "alignment"))]
            if backend == "native" {
                return Err(invalid("native alignment requires the alignment feature"));
            }
        }
        let _ = payload;
        let (reader, format) = args.reader(path, format_option)?;
        Ok((Self::Text(Box::new(reader)), format))
    }

    /// IndexKeys has already rejected conflicting explicit options for B.
    pub(super) fn inherit_projection(mut self, index: &PersistentIndex, format: Format) -> Self {
        if let Some(policy) = index.projection() {
            if format == Format::Vcf
                && let Some(mode) = policy.variant_overlap
            {
                self = self.with_variant_overlap(mode);
            }
            if format == Format::Tsv
                && let Some(columns) = policy.columns
            {
                self = self.with_tsv_columns(columns);
            }
        }
        self
    }

    fn with_variant_overlap(self, mode: VariantOverlap) -> Self {
        match self {
            Self::Text(reader) => Self::Text(Box::new(reader.with_variant_overlap(mode))),
            #[cfg(feature = "alignment")]
            native => native,
        }
    }

    fn with_tsv_columns(self, columns: TsvColumns) -> Self {
        match self {
            Self::Text(reader) => Self::Text(Box::new(reader.with_tsv_columns(columns))),
            #[cfg(feature = "alignment")]
            native => native,
        }
    }

    pub(super) fn with_blocks(self, split: bool) -> impl Iterator<Item = Item> {
        let lines: Box<dyn Iterator<Item = Item>> = match self {
            Self::Text(reader) => Box::new(reader.with_blocks(split)),
            #[cfg(feature = "alignment")]
            Self::Alignment(mut native) => Box::new(std::iter::from_fn(move || {
                native.next_with_blocks(split).transpose()
            })),
        };
        lines
    }

    pub(super) fn projected(self, split: bool) -> impl Iterator<Item = Result<Projected, Error>> {
        self.with_blocks(split).filter_map(|entry| match entry {
            Ok((Entry::Record(record), blocks)) => Some(Ok((record, blocks))),
            Ok((Entry::Header(_), _)) => None,
            Err(error) => Some(Err(error)),
        })
    }

    pub(super) fn visit_views(
        self,
        visit: impl FnMut(EntryView<'_>) -> Result<(), Error>,
    ) -> Result<(), Error> {
        match self {
            Self::Text(reader) => reader.visit_views(visit),
            #[cfg(feature = "alignment")]
            Self::Alignment(mut native) => {
                let mut visit = visit;
                while native
                    .with_next(false, |entry, _| visit(entry))?
                    .transpose()?
                    .is_some()
                {}
                Ok(())
            }
        }
    }
}

impl Iterator for Reader {
    type Item = Result<Entry, Error>;

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Text(reader) => reader.next(),
            #[cfg(feature = "alignment")]
            Self::Alignment(native) => native
                .next_with_blocks(false)
                .map(|entry| entry.map(|(entry, _)| entry))
                .transpose(),
        }
    }
}

#[cfg(feature = "alignment")]
pub(super) struct Aligned {
    input: kira_intervals::alignment::AlignmentReader,
    names: Arc<kira_intervals::reference::ReferenceDictionary>,
    headers: std::vec::IntoIter<String>,
    sam_line: Vec<u8>,
    payload: bool,
    max_line: usize,
    done: bool,
}

#[cfg(feature = "alignment")]
impl Aligned {
    fn open(args: &Args, path: &str, payload: bool, include_header: bool) -> Result<Self, Error> {
        let input = alignment::alignment_input(path, args)?;
        let mut headers = Vec::new();
        if include_header {
            let mut raw = Vec::new();
            noodles_sam::io::Writer::new(&mut raw).write_header(input.header())?;
            for line in std::str::from_utf8(&raw)
                .map_err(|_| invalid("alignment header is not valid UTF-8"))?
                .lines()
            {
                headers.push(line.to_owned());
            }
        }
        Ok(Self {
            input,
            names: Arc::clone(&args.references),
            headers: headers.into_iter(),
            sam_line: Vec::new(),
            payload,
            max_line: args
                .budget
                .remaining
                .min(kira_intervals::formats::DEFAULT_MAX_LINE),
            done: false,
        })
    }

    fn with_next<T>(
        &mut self,
        split: bool,
        visit: impl FnOnce(EntryView<'_>, Option<Blocks>) -> T,
    ) -> Result<Option<T>, Error> {
        use kira_intervals::{
            alignment::Alignment,
            formats::{BlockPolicy, RecordView},
        };
        use noodles_sam::alignment::io::Write as _;
        if self.done {
            return Ok(None);
        }
        if let Some(line) = self.headers.next() {
            if line.len() > self.max_line {
                self.done = true;
                return Err(invalid("alignment header exceeds maximum line size"));
            }
            return Ok(Some(visit(EntryView::Header(&line), None)));
        }
        let result = (|| {
            while let Some((header, record)) = self.input.next_record()? {
                let Some(alignment) = Alignment::from_record(header, record)? else {
                    continue;
                };
                let payload = if self.payload {
                    self.sam_line.clear();
                    noodles_sam::io::Writer::new(&mut self.sam_line)
                        .write_alignment_record(header, record)?;
                    if self.sam_line.len() > self.max_line {
                        return Err(invalid("alignment record exceeds maximum line size"));
                    }
                    let bytes = self.sam_line.strip_suffix(b"\n").unwrap_or(&self.sam_line);
                    std::str::from_utf8(bytes)
                        .map_err(|_| invalid("alignment record is not valid UTF-8"))?
                } else {
                    ""
                };
                let entry = EntryView::Record(RecordView {
                    contig: self.names.canonical(alignment.contig),
                    interval: alignment.interval(),
                    strand: alignment.strand,
                    payload,
                });
                let blocks = split.then(|| alignment.projected_blocks(BlockPolicy::SPLICED));
                return Ok(Some(visit(entry, blocks)));
            }
            Ok(None)
        })();
        if !matches!(result, Ok(Some(_))) {
            self.done = true;
        }
        result
    }

    fn next_with_blocks(&mut self, split: bool) -> Result<Option<(Entry, Option<Blocks>)>, Error> {
        self.with_next(split, |entry, blocks| {
            let entry = match entry {
                EntryView::Header(line) => Entry::Header(line.to_owned()),
                EntryView::Record(view) => Entry::Record(view.into()),
            };
            (entry, blocks)
        })
    }
}
