//! Sequence checksums and identifiers compatible with Python bioutils.

use std::{borrow::Cow, fmt};

use base64::{Engine, engine::general_purpose::STANDARD_NO_PAD};
use md5::Md5;
use sha1::Sha1;
use sha2::{Digest as _, Sha512};

use crate::{
    sequences::{SequenceError, normalize_sequence},
    vmc_digest::default_vmc_digest,
};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SequenceDigestError {
    Normalization(SequenceError),
    NonAsciiSequence,
}

impl fmt::Display for SequenceDigestError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Normalization(error) => error.fmt(f),
            Self::NonAsciiSequence => f.write_str("Sequence must contain only ASCII characters"),
        }
    }
}

impl std::error::Error for SequenceDigestError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Normalization(error) => Some(error),
            Self::NonAsciiSequence => None,
        }
    }
}

fn prepare(sequence: &str, normalize: bool) -> Result<Cow<'_, str>, SequenceDigestError> {
    if normalize {
        normalize_sequence(sequence)
            .map(Cow::Owned)
            .map_err(SequenceDigestError::Normalization)
    } else {
        Ok(Cow::Borrowed(sequence))
    }
}

fn prepare_ascii(sequence: &str, normalize: bool) -> Result<Cow<'_, str>, SequenceDigestError> {
    let sequence = prepare(sequence, normalize)?;
    if !sequence.is_ascii() {
        return Err(SequenceDigestError::NonAsciiSequence);
    }
    Ok(sequence)
}

/// Compute the URL-safe Base64 encoding of the first 24 bytes of SHA-512.
/// Pass `true` to normalize the sequence as in the Python default.
pub fn seq_seqhash(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    let sequence = prepare(sequence, normalize)?;
    Ok(default_vmc_digest(&sequence).as_base64url())
}

/// Compute a SEGUID using unpadded standard Base64.
pub fn seq_seguid(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    let sequence = prepare_ascii(sequence, normalize)?;
    Ok(STANDARD_NO_PAD.encode(Sha1::digest(sequence.as_bytes())))
}

/// Compute a lowercase MD5 checksum.
pub fn seq_md5(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    let sequence = prepare_ascii(sequence, normalize)?;
    Ok(hex::encode(Md5::digest(sequence.as_bytes())))
}

/// Compute a lowercase SHA-1 checksum.
pub fn seq_sha1(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    let sequence = prepare_ascii(sequence, normalize)?;
    Ok(hex::encode(Sha1::digest(sequence.as_bytes())))
}

/// Compute a lowercase SHA-512 checksum.
pub fn seq_sha512(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    let sequence = prepare_ascii(sequence, normalize)?;
    Ok(hex::encode(Sha512::digest(sequence.as_bytes())))
}

/// A sequence identifier in the VMC namespace.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VmcIdentifier {
    pub namespace: &'static str,
    pub accession: String,
}

impl fmt::Display for VmcIdentifier {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}", self.namespace, self.accession)
    }
}

/// Compute a structured VMC sequence identifier.
pub fn seq_vmc_identifier(
    sequence: &str,
    normalize: bool,
) -> Result<VmcIdentifier, SequenceDigestError> {
    Ok(VmcIdentifier {
        namespace: "VMC",
        accession: format!("GS_{}", seq_seqhash(sequence, normalize)?),
    })
}

/// Compute a VMC sequence identifier in `namespace:accession` form.
pub fn seq_vmc_id(sequence: &str, normalize: bool) -> Result<String, SequenceDigestError> {
    Ok(seq_vmc_identifier(sequence, normalize)?.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn python_examples() {
        assert_eq!(
            seq_seqhash("", true).unwrap(),
            "z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc"
        );
        assert_eq!(
            seq_seqhash("ACGT", true).unwrap(),
            "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
        );
        assert_eq!(
            seq_seqhash("acgt", true).unwrap(),
            "aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
        );
        assert_eq!(
            seq_seqhash("acgt", false).unwrap(),
            "eFwawHHdibaZBDcs9kW3gm31h1NNJcQe"
        );
        assert_eq!(seq_seguid("", true).unwrap(), "2jmj7l5rSw0yVb/vlWAYkK/YBwk");
        assert_eq!(
            seq_seguid("ACGT", true).unwrap(),
            "IQiZThf2zKn/I1KtqStlEdsHYDQ"
        );
        assert_eq!(
            seq_seguid("acgt", true).unwrap(),
            "IQiZThf2zKn/I1KtqStlEdsHYDQ"
        );
        assert_eq!(
            seq_seguid("acgt", false).unwrap(),
            "lII0AoG1/I8qKY271rgv5CFZtsU"
        );
        assert_eq!(
            seq_md5("", true).unwrap(),
            "d41d8cd98f00b204e9800998ecf8427e"
        );
        assert_eq!(
            seq_md5("ACGT", true).unwrap(),
            "f1f8f4bf413b16ad135722aa4591043e"
        );
        assert_eq!(
            seq_md5("ACGT*", true).unwrap(),
            "f1f8f4bf413b16ad135722aa4591043e"
        );
        assert_eq!(
            seq_md5(" A C G T ", true).unwrap(),
            "f1f8f4bf413b16ad135722aa4591043e"
        );
        assert_eq!(
            seq_md5("acgt", true).unwrap(),
            "f1f8f4bf413b16ad135722aa4591043e"
        );
        assert_eq!(
            seq_md5("acgt", false).unwrap(),
            "db516c3913e179338b162b2476d1c23f"
        );
        assert_eq!(
            seq_sha1("", true).unwrap(),
            "da39a3ee5e6b4b0d3255bfef95601890afd80709"
        );
        assert_eq!(
            seq_sha1("ACGT", true).unwrap(),
            "2108994e17f6cca9ff2352ada92b6511db076034"
        );
        assert_eq!(
            seq_sha1("acgt", true).unwrap(),
            "2108994e17f6cca9ff2352ada92b6511db076034"
        );
        assert_eq!(
            seq_sha1("acgt", false).unwrap(),
            "9482340281b5fc8f2a298dbbd6b82fe42159b6c5"
        );
        assert_eq!(
            seq_sha512("", true).unwrap(),
            "cf83e1357eefb8bdf1542850d66d8007d620e4050b5715dc83f4a921d36ce9ce47d0d13c5d85f2b0ff8318d2877eec2f63b931bd47417a81a538327af927da3e"
        );
        assert_eq!(
            seq_sha512("ACGT", true).unwrap(),
            "68a178f7c740c5c240aa67ba41843b119d3bf9f8b0f0ac36cf701d26672964efbd536d197f51ce634fc70634d1eefe575bec34c83247abc52010f6e2bbdb8253"
        );
        assert_eq!(
            seq_sha512("acgt", true).unwrap(),
            "68a178f7c740c5c240aa67ba41843b119d3bf9f8b0f0ac36cf701d26672964efbd536d197f51ce634fc70634d1eefe575bec34c83247abc52010f6e2bbdb8253"
        );
        assert_eq!(
            seq_sha512("acgt", false).unwrap(),
            "785c1ac071dd89b69904372cf645b7826df587534d25c41edb2862e54fb2940d697218f2883d2bf1a11cdaee658c7f7ab945a1cfd08eb26cbce57ee88790250a"
        );
        assert_eq!(
            seq_vmc_id("", true).unwrap(),
            "VMC:GS_z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc"
        );
        assert_eq!(
            seq_vmc_id("ACGT", true).unwrap(),
            "VMC:GS_aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
        );
        assert_eq!(
            seq_vmc_id("acgt", true).unwrap(),
            "VMC:GS_aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2"
        );
        assert_eq!(
            seq_vmc_id("acgt", false).unwrap(),
            "VMC:GS_eFwawHHdibaZBDcs9kW3gm31h1NNJcQe"
        );
        assert_eq!(
            seq_vmc_identifier("", true).unwrap(),
            VmcIdentifier {
                namespace: "VMC",
                accession: "GS_z4PhNX7vuL3xVChQ1m2AB9Yg5AULVxXc".into()
            }
        );
        assert_eq!(
            seq_vmc_identifier("ACGT", true).unwrap(),
            VmcIdentifier {
                namespace: "VMC",
                accession: "GS_aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2".into()
            }
        );
        assert_eq!(
            seq_vmc_identifier("acgt", true).unwrap(),
            VmcIdentifier {
                namespace: "VMC",
                accession: "GS_aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2".into()
            }
        );
        assert_eq!(
            seq_vmc_identifier("acgt", false).unwrap(),
            VmcIdentifier {
                namespace: "VMC",
                accession: "GS_eFwawHHdibaZBDcs9kW3gm31h1NNJcQe".into()
            }
        );
    }
}
