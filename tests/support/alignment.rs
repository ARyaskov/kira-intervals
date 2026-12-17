use std::{fs::File, path::Path};

use noodles_fasta as fasta;
use noodles_sam::{self as sam, alignment::io::Write as _};

/// Encode the supplied SAM independently of the production stream reader.
pub fn transcode(sam: &[u8], path: &Path, reference: Option<&Path>) {
    let mut reader = sam::io::Reader::new(sam);
    let header = reader.read_header().unwrap();
    let file = File::create(path).unwrap();
    if let Some(reference) = reference {
        let fasta = fasta::io::indexed_reader::Builder::default()
            .build_from_path(reference)
            .unwrap();
        let repository =
            fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(fasta));
        let mut writer = noodles_cram::io::writer::Builder::default()
            .set_reference_sequence_repository(repository)
            .build_from_writer(file);
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.try_finish(&header).unwrap();
    } else {
        let mut writer = noodles_bam::io::Writer::new(file);
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.try_finish().unwrap();
    }
}
