#![no_main]

use kira_intervals::formats::{Entry, Format, IntervalReader, parse_bedpe, split_blocks};
use libfuzzer_sys::fuzz_target;
use std::io::{BufReader, Read};

fuzz_target!(|bytes: &[u8]| {
    let Some((&kind, input)) = bytes.split_first() else {
        return;
    };
    let formats = [
        Format::Bed,
        Format::BedGraph,
        Format::Gff,
        Format::Gtf,
        Format::Vcf,
        Format::Sam,
        Format::Tsv,
    ];
    let format = formats[usize::from(kind & 0x7f) % formats.len()];
    if let Ok(line) = std::str::from_utf8(input) {
        let _ = parse_bedpe(line);
    }
    let source: Box<dyn Read> = if kind & 0x80 != 0 {
        Box::new(flate2::read::MultiGzDecoder::new(input))
    } else {
        Box::new(input)
    };
    let mut reader = IntervalReader::new(BufReader::new(source.take(1 << 18)), format)
        .expect("fuzz runner requires AVX2 or NEON")
        .with_max_line(1 << 16);
    while let Some(Ok(entry)) = reader.next() {
        if let Entry::Record(record) = entry {
            let blocks = split_blocks(&record, format).expect("validated record must split");
            assert!(
                blocks
                    .windows(2)
                    .all(|pair| pair[0].end() <= pair[1].start())
            );
            assert!(
                blocks
                    .iter()
                    .all(|span| span.start() >= record.interval.start()
                        && span.end() <= record.interval.end())
            );
        }
    }
});
