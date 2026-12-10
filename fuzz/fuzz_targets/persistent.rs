#![no_main]

use kira_intervals::{Interval, persistent::PersistentIndex};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|input: &[u8]| {
    if input.len() > 1 << 20 {
        return;
    }
    if let Ok(index) = PersistentIndex::from_bytes(input.to_vec()) {
        let query = Interval::new(0, u64::MAX).unwrap();
        let hits = index.query("chr1", query).count();
        assert!(hits <= index.record_count());
    }
    if input.len() >= 96 && input[0] == b'K' {
        // Exercise failures past the payload checksum on structurally plausible inputs.
        let mut input = input.to_vec();
        let mut crc = crc32fast::Hasher::new();
        crc.update(&input[..92]);
        crc.update(&input[96..]);
        input[92..96].copy_from_slice(&crc.finalize().to_le_bytes());
        let _ = PersistentIndex::from_bytes(input);
    }
});
