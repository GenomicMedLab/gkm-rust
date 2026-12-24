//! Fully justified normalization of literal VRS alleles.

use crate::{
    dataproxy::{DataProxy, DataProxyError},
    models::*,
};
use std::{error::Error, fmt};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NormalizationOptions {
    /// Maximum sequence length to include in a reference length expression.
    /// Zero omits the sequence and None removes the limit.
    pub rle_seq_limit: Option<usize>,
}

impl Default for NormalizationOptions {
    fn default() -> Self {
        Self {
            rle_seq_limit: Some(50),
        }
    }
}

use bioutils::normalize as bio;

#[derive(Debug)]
#[non_exhaustive]
pub enum NormalizationError {
    NotImplemented,
    MissingProvider,
    InvalidPosition,
    InvalidSequence,
    Provider(DataProxyError),
    Normalization(bio::NormalizationError),
}

impl From<DataProxyError> for NormalizationError {
    fn from(e: DataProxyError) -> Self {
        Self::Provider(e)
    }
}

impl fmt::Display for NormalizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotImplemented => f.write_str("VRS normalization branch is not implemented"),
            Self::MissingProvider => {
                f.write_str("allele normalization requires a sequence provider")
            }
            Self::InvalidPosition => f.write_str("invalid or missing allele coordinates"),
            Self::InvalidSequence => f.write_str("invalid or truncated reference sequence"),
            Self::Provider(e) => e.fmt(f),
            Self::Normalization(e) => e.fmt(f),
        }
    }
}
impl Error for NormalizationError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Provider(e) => Some(e),
            Self::Normalization(e) => Some(e),
            _ => None,
        }
    }
}

/// Normalize a copy. RLE creation and cis-phased blocks are not yet supported.
pub fn normalize(
    variation: &Variation,
    data_proxy: Option<&dyn DataProxy>,
    options: NormalizationOptions,
) -> Result<Variation, NormalizationError> {
    let mut result = variation.clone();
    match &mut result {
        Variation::Allele(a) => normalize_allele(a, data_proxy, options)?,
        Variation::CisPhasedBlock(block) => normalize_cis_phased_block(block)?,
        _ => {}
    }
    Ok(result)
}

fn normalize_cis_phased_block(_block: &mut CisPhasedBlock) -> Result<(), NormalizationError> {
    Err(NormalizationError::NotImplemented)
}

fn define_rle_allele(
    _allele: &mut Allele,
    _sequence: &str,
    _period: usize,
    _options: NormalizationOptions,
) -> Result<(), NormalizationError> {
    Err(NormalizationError::NotImplemented)
}

/// Expand a reference repeat to the alternate length (pending).
pub fn denormalize_reference_length_expression(
    _ref_seq: &str,
    _repeat_subunit_length: usize,
    _alt_length: usize,
) -> Result<String, NormalizationError> {
    Err(NormalizationError::NotImplemented)
}

// Keep the endpoint's original shape when moving its known coordinate.
fn representative(
    pos: &mut Option<IntegerOrRange>,
) -> Result<Option<&mut i64>, NormalizationError> {
    use IntegerOrRange::*;
    match pos {
        Some(Integer(n) | Range([Some(n), None] | [None, Some(n)])) => Ok(Some(n)),
        Some(Range([Some(a), Some(b)])) if *a <= *b => Ok(None),
        _ => Err(NormalizationError::InvalidPosition),
    }
}

fn normalize_allele(
    allele: &mut Allele,
    provider: Option<&dyn DataProxy>,
    options: NormalizationOptions,
) -> Result<(), NormalizationError> {
    use NormalizationError::*;
    let SequenceExpression::LiteralSequenceExpression(state) = &mut allele.state else {
        return Ok(());
    };
    let SequenceLocationOrIri::SequenceLocation(loc) = &mut allele.location else {
        return Ok(());
    };
    let Some(SequenceReferenceOrIri::SequenceReference(reference)) = &loc.sequence_reference else {
        return Ok(());
    };
    let provider = provider.ok_or(MissingProvider)?;
    let id = format!("ga4gh:{}", reference.refget_accession.as_str());
    let length = provider.validate_location_bounds(&id, loc.start, loc.end)?;
    let (Some(start), Some(end)) = (
        representative(&mut loc.start)?,
        representative(&mut loc.end)?,
    ) else {
        return Ok(());
    };
    if *start > *end {
        return Err(InvalidPosition);
    }
    let fetch = |lo: i64, hi: i64| -> Result<String, NormalizationError> {
        let seq = provider.get_sequence(&id, Some(lo), Some(hi))?;
        if seq.len() as i64 != hi - lo
            || !seq
                .bytes()
                .all(|b| b.is_ascii_uppercase() || matches!(b, b'*' | b'-'))
        {
            return Err(InvalidSequence);
        }
        Ok(seq)
    };
    let original = fetch(*start, *end)?;
    let alt = state.sequence.as_str();
    if original == alt {
        return define_rle_allele(allele, &original, original.len(), options);
    }
    // Trim in slice-local coordinates and translate back to the chromosome.
    let ((lo, hi), trimmed) = bio::normalize(
        &original,
        (0, original.len()),
        &[None, Some(alt)],
        bio::NormalizationOptions {
            mode: None,
            ..Default::default()
        },
    )
    .map_err(Normalization)?;
    *end = *start + hi as i64;
    *start += lo as i64;
    let (reference, alternate) = (&trimmed[0], &trimmed[1]);
    if !reference.is_empty() && !alternate.is_empty() {
        state.sequence = alternate.parse().map_err(|_| InvalidSequence)?;
        return Ok(());
    }

    // Only one trimmed allele is nonempty. Probe each flank until the
    // first mismatch, then fetch just the matching context.
    let seed = if reference.is_empty() {
        alternate
    } else {
        reference
    };
    let motif = [seed.chars().collect()];
    let residue = |i| fetch(i, i + 1).map(|s| s.as_bytes()[0] as char);
    let left = bio::try_roll((0..*start).rev().map(residue), &motif, true)? as i64;
    let right = bio::try_roll((*end..length).map(residue), &motif, false)? as i64;
    let prefix = fetch(*start - left, *start)?;
    let suffix = fetch(*end, *end + right)?;
    *start -= left;
    *end += right;
    let expanded_alt = format!("{prefix}{alternate}{suffix}");
    let expanded_ref = format!("{prefix}{reference}{suffix}");
    if expanded_alt.len() < expanded_ref.len() {
        return define_rle_allele(allele, &expanded_alt, seed.len(), options);
    }
    if let Some(period) = repeat_period(&expanded_ref, &expanded_alt, seed.len()) {
        return define_rle_allele(allele, &expanded_alt, period, options);
    }
    state.sequence = expanded_alt.parse().map_err(|_| InvalidSequence)?;
    Ok(())
}

// Test the longest eligible reference suffix first, allowing partial cycles.
fn repeat_period(reference: &str, alternate: &str, seed: usize) -> Option<usize> {
    (1..=seed.min(reference.len())).rev().find(|&period| {
        seed.is_multiple_of(period)
            && alternate[reference.len()..]
                .bytes()
                .zip(reference[reference.len() - period..].bytes().cycle())
                .all(|(a, b)| a == b)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{from_value, json, to_value};

    struct Reference;
    impl DataProxy for Reference {
        fn get_length(&self, _: &str) -> Result<i64, DataProxyError> {
            Ok(4)
        }
        fn get_aliases(&self, _: &str) -> Result<Vec<String>, DataProxyError> {
            unreachable!()
        }
        fn get_sequence(
            &self,
            _: &str,
            start: Option<i64>,
            end: Option<i64>,
        ) -> Result<String, DataProxyError> {
            let (Some(lo), Some(hi)) = (start, end) else {
                panic!("unbounded read")
            };
            Ok("ACGT"[lo as usize..hi as usize].into())
        }
    }

    fn input(start: i64, end: i64, sequence: &str) -> Variation {
        from_value(json!({"type":"Allele","location":{"type":"SequenceLocation",
            "sequenceReference":{"type":"SequenceReference","refgetAccession":"SQ.0iKlIQk2oZLoeOG9P1riRU6hvL5Ux8TV"},
            "start":[null,start],"end":[end,null]},
            "state":{"type":"LiteralSequenceExpression","sequence":sequence}})).unwrap()
    }

    #[test]
    fn trim_preserves_range_shape_and_input() {
        let original = input(0, 4, "ATGT");
        let result = normalize(&original, Some(&Reference), Default::default()).unwrap();
        assert_eq!(result, input(1, 2, "T"));
        assert_eq!(original, input(0, 4, "ATGT"));
    }

    #[test]
    fn insertion_at_either_boundary() {
        for pos in [0, 4] {
            let allele = input(pos, pos, "C");
            assert_eq!(
                normalize(&allele, Some(&Reference), Default::default()).unwrap(),
                allele
            );
        }
    }

    #[test]
    fn only_resolved_literal_alleles_need_a_provider() {
        let allele = input(0, 1, "T");
        assert!(matches!(
            normalize(&allele, None, Default::default()),
            Err(NormalizationError::MissingProvider)
        ));
        let mut value = to_value(allele).unwrap();
        value["state"] = json!({"type":"LengthExpression","length":1});
        let length = from_value(value).unwrap();
        assert_eq!(
            normalize(&length, None, Default::default()).unwrap(),
            length
        );
    }

    #[test]
    fn provider_errors_retain_their_source() {
        let err = normalize(&input(0, 5, "T"), Some(&Reference), Default::default()).unwrap_err();
        assert!(matches!(
            err.source().unwrap().downcast_ref::<DataProxyError>(),
            Some(DataProxyError::InvalidLocation(_))
        ));
    }
}
