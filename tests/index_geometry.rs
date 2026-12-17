use kira_intervals::{
    Interval, Record, Strand,
    formats::{Format, TsvColumns, VariantOverlap},
    persistent::{IndexBuilder, PersistentIndex},
    reference::ReferenceDictionary,
};
use std::fs;

#[test]
fn caches_block_geometry_and_finite_numeric_fields() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("model.kint");
    let refs = ReferenceDictionary::default();
    let rows = [
        Record {
            contig: "c".into(),
            interval: Interval::new(10, 30).unwrap(),
            strand: Strand::Plus,
            payload: "c\t10\t30\ttranscript\t25.5\t+\t10\t30\t0\t2\t5,4\t0,16".into(),
        },
        Record {
            contig: "c".into(),
            interval: Interval::new(31, 35).unwrap(),
            strand: Strand::Unknown,
            payload: "c\t31\t35\tmissing".into(),
        },
    ];
    let builder = IndexBuilder::new()
        .with_format(Format::Bed)
        .with_projection(VariantOverlap::RecordSpan, TsvColumns::default(), &refs)
        .with_geometry(true, Some(4));
    builder.build(&path, &rows).unwrap();
    let index = PersistentIndex::open(&path).unwrap();
    assert_eq!(index.version(), 5);
    assert!(index.has_blocks());
    assert!(index.projection().is_some());
    assert_eq!(index.numeric_column(), Some(4));
    let mut hits = index.overlapping("c", Interval::new(1, 50).unwrap());
    let first = hits.next().unwrap();
    assert_eq!(first.numeric(), Some(25.5));
    assert_eq!(first.block_length(), Some(9));
    let cached = first.block_view().unwrap();
    assert_eq!(cached.length(), 9);
    assert_eq!(cached.iter().len(), 2);
    assert_eq!(
        cached.iter_from(15).collect::<Vec<_>>(),
        [Interval::new(26, 30).unwrap()]
    );
    assert_eq!(cached.iter_from(30).len(), 0);
    assert_eq!(
        cached.iter().collect::<Vec<_>>(),
        first.blocks().unwrap().parts()
    );
    assert_eq!(
        first.blocks().unwrap().parts(),
        [
            Interval::new(10, 15).unwrap(),
            Interval::new(26, 30).unwrap()
        ]
    );
    let second = hits.next().unwrap();
    assert_eq!(second.numeric(), None);
    assert_eq!(second.block_length(), Some(4));
    assert_eq!(second.blocks().unwrap().parts(), [second.interval]);
    assert!(hits.next().is_none());

    // Reject a forged cache value even when the outer checksum is updated.
    let mut bytes = fs::read(&path).unwrap();
    let read = |at| u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap()) as usize;
    let offset = read(48) + read(56);
    let mut moved = bytes.clone();
    // Move the second block left by one, preserving length and sorted bounds.
    moved[offset + 80..offset + 88].copy_from_slice(&25u64.to_le_bytes());
    moved[offset + 88..offset + 96].copy_from_slice(&29u64.to_le_bytes());
    let mut hash = crc32fast::Hasher::new();
    hash.update(&moved[..92]);
    hash.update(&moved[96..]);
    moved[92..96].copy_from_slice(&hash.finalize().to_le_bytes());
    assert!(PersistentIndex::from_bytes(moved).is_err());
    bytes[offset + 24..offset + 32].copy_from_slice(&51.0f64.to_le_bytes());
    let mut hash = crc32fast::Hasher::new();
    hash.update(&bytes[..92]);
    hash.update(&bytes[96..]);
    bytes[92..96].copy_from_slice(&hash.finalize().to_le_bytes());
    assert!(PersistentIndex::from_bytes(bytes).is_err());
}

#[test]
fn old_indexes_open_and_numeric_only_geometry_does_not_allocate_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("records.kint");
    let row = Record {
        contig: "r".into(),
        interval: Interval::new(1, 4).unwrap(),
        strand: Strand::Unknown,
        payload: "r\t1\t4\tNaN".into(),
    };
    let query = Interval::new(0, 7).unwrap();
    IndexBuilder::new()
        .with_format(Format::Bed)
        .build(&path, std::slice::from_ref(&row))
        .unwrap();
    let old = PersistentIndex::open(&path).unwrap();
    assert_eq!(old.version(), 2);
    assert_eq!(old.count("r", query), 1);
    assert!(old.numeric_column().is_none());
    IndexBuilder::new()
        .with_format(Format::Bed)
        .with_geometry(false, Some(3))
        .build(&path, &[row])
        .unwrap();
    let index = PersistentIndex::open(&path).unwrap();
    assert!(!index.has_blocks());
    assert!(index.projection().is_none());
    assert_eq!(index.numeric_column(), Some(3));
    let hit = index.overlapping("r", query).next().unwrap();
    assert!(hit.numeric().is_none());
    assert!(hit.blocks().is_none());
    assert!(hit.block_view().is_none());
}

#[test]
fn unavailable_projection_layouts_fail_before_creating_output() {
    use kira_intervals::persistent::StagedIndex;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("result");
    let builder = IndexBuilder::new()
        .with_format(Format::Bed)
        .with_geometry(true, None);
    assert!(builder.build_sectioned(&path, &[]).is_err());
    let staged = StagedIndex::new(Some(dir.path()), Format::Bed, false, false, 4096).unwrap();
    assert!(staged.finish(&builder, &path).is_err());
    assert!(!path.exists());
}
