use crate::Error;
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Backend {
    Avx2,
    Neon,
}

impl fmt::Display for Backend {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Avx2 => "avx2",
            Self::Neon => "neon",
        })
    }
}

/// Proof that the current processor and OS meet the SIMD baseline.
#[derive(Clone, Copy, Debug)]
pub struct Hardware(Backend);

impl Hardware {
    pub fn detect() -> Result<Self, Error> {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            return Ok(Self(Backend::Avx2));
        }
        #[cfg(target_arch = "aarch64")]
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Ok(Self(Backend::Neon));
        }
        Err(Error::UnsupportedHardware)
    }

    pub const fn backend(self) -> Backend {
        self.0
    }

    pub(crate) fn find_byte(self, bytes: &[u8], needle: u8) -> Option<usize> {
        let _ = self;
        #[cfg(target_arch = "x86_64")]
        return kira_simd::x86::avx2::find_byte(bytes, needle);
        #[cfg(target_arch = "aarch64")]
        // SAFETY: Hardware can only be created after checking Advanced SIMD.
        return unsafe { find_byte_neon(bytes, needle) };
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        {
            let _ = (bytes, needle);
            unreachable!("Hardware::detect cannot succeed on this architecture")
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn find_byte_neon(bytes: &[u8], needle: u8) -> Option<usize> {
    use core::arch::aarch64::{vceqq_u8, vdupq_n_u8, vld1q_u8, vmaxvq_u8};
    let target = vdupq_n_u8(needle);
    let chunks = bytes.chunks_exact(16);
    let tail = chunks.remainder();
    for (index, chunk) in chunks.enumerate() {
        // SAFETY: chunks_exact yields at least 16 readable bytes at this address.
        let input = unsafe { vld1q_u8(chunk.as_ptr()) };
        if vmaxvq_u8(vceqq_u8(input, target)) != 0 {
            return chunk
                .iter()
                .position(|&byte| byte == needle)
                .map(|n| index * 16 + n);
        }
    }
    tail.iter()
        .position(|&byte| byte == needle)
        .map(|n| bytes.len() - tail.len() + n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn delimiter_search_matches_scalar_oracle_at_each_alignment() {
        let hardware = Hardware::detect().expect("CI requires AVX2 or NEON");
        for length in 0..=97 {
            for position in 0..=length {
                let mut buffer = vec![b'x'; length + 1];
                if position < length {
                    buffer[1 + position] = b'\t';
                }
                let slice = &buffer[1..];
                assert_eq!(
                    hardware.find_byte(slice, b'\t'),
                    slice.iter().position(|b| *b == b'\t')
                );
            }
        }
    }
}
