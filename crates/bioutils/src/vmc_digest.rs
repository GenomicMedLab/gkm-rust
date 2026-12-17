//! Truncated SHA-512 digests for VMC identifiers.

use std::fmt;

use sha2::{Digest as _, Sha512};

use crate::digest::Digest;

pub const DEFAULT_DIGEST_SIZE: i64 = 24;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VmcDigestError {
    NotMultipleOfThree,
    SizeOutOfRange,
}

impl fmt::Display for VmcDigestError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotMultipleOfThree => "digest_size must be a multiple of 3",
            Self::SizeOutOfRange => "digest_size must be between 0 and 63 (bytes)",
        })
    }
}

impl std::error::Error for VmcDigestError {}

/// Hash UTF-8 input and keep the requested number of bytes.
/// Use [DEFAULT_DIGEST_SIZE] for the Python default.
pub fn vmc_digest(data: &str, digest_size: i64) -> Result<Digest, VmcDigestError> {
    if digest_size % 3 != 0 {
        return Err(VmcDigestError::NotMultipleOfThree);
    }
    if !(0..=63).contains(&digest_size) {
        return Err(VmcDigestError::SizeOutOfRange);
    }
    Ok(truncate(data, digest_size as usize))
}

pub(crate) fn default_vmc_digest(data: &str) -> Digest {
    truncate(data, DEFAULT_DIGEST_SIZE as usize)
}

fn truncate(data: &str, size: usize) -> Digest {
    let hash = Sha512::digest(data.as_bytes());
    Digest::new(&hash[..size])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_digest_examples() {
        let digest = vmc_digest("", DEFAULT_DIGEST_SIZE).unwrap();
        assert_eq!(digest.len(), 24);
        assert_eq!(digest.to_string(), "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc");
        assert_eq!(digest.to_string().len(), 32);
        assert_eq!(vmc_digest("", 24), Ok(digest));
        assert_eq!(vmc_digest("", 17), Err(VmcDigestError::NotMultipleOfThree));
        assert_eq!(vmc_digest("", 66), Err(VmcDigestError::SizeOutOfRange));
        assert_eq!(vmc_digest("", -3), Err(VmcDigestError::SizeOutOfRange));
        assert!(vmc_digest("", 0).unwrap().is_empty());
        assert_eq!(vmc_digest("", 63).unwrap().len(), 63);
    }
}
