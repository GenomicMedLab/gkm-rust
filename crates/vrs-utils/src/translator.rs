//! Translate gnomAD-style expressions and single VCF alleles to VRS.
use regex::Regex;
use std::sync::LazyLock;
use thiserror::Error;
use vrs::{
    dataproxy::{DataProxy, DataProxyError},
    ga4gh_digest,
    identifiers::Ga4ghIdentifiable,
    models::*,
    normalize::{NormalizationError, NormalizationOptions, normalize},
};

const BASES: &str = "ACGTURYKMSWBDHVN";

/// Full expression with named captures chr, pos, ref and alt.
pub static GNOMAD_RE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(&format!(
        r"\A(?P<chr>[^-]+)-(?P<pos>[0-9]+)-(?i-u:(?P<ref>[{BASES}]+)-(?P<alt>[{BASES}]+))\z"
    ))
    .unwrap()
});

#[derive(Debug, Error)]
#[non_exhaustive]
pub enum TranslationError {
    #[error("expected CHROM-POS-REF-ALT with a single IUPAC nucleotide allele")]
    InvalidExpression,
    #[error("invalid one-based VCF position or interval overflow")]
    InvalidPosition,
    #[error("no valid GA4GH refget accession for {0}")]
    MissingAccession(String),
    #[error("reference mismatch at {sequence}:{position}: supplied {supplied}, found {actual}")]
    ReferenceMismatch {
        sequence: String,
        position: i64,
        supplied: String,
        actual: String,
    },
    #[error(transparent)]
    Provider(#[from] DataProxyError),
    #[error(transparent)]
    Normalization(#[from] NormalizationError),
    #[error(transparent)]
    Validation(#[from] ValidationError),
}

/// Assembly aliases such as `GRCh38:19` must be supported by the provider.
pub struct AlleleTranslator<'a> {
    provider: &'a dyn DataProxy,
    pub assembly: &'a str,
    /// Require REF to match the assembly. Bounds are always checked.
    pub require_validation: bool,
    /// Set to None to keep VCF padding and original coordinates.
    pub normalization: Option<NormalizationOptions>,
    /// Populate both id and digest on the allele and its location.
    pub identify: bool,
}

impl<'a> AlleleTranslator<'a> {
    pub fn new(provider: &'a dyn DataProxy) -> Self {
        Self {
            provider,
            assembly: "GRCh38",
            require_validation: true,
            normalization: Some(Default::default()),
            identify: true,
        }
    }

    /// Translate a single expression such as `19-44908822-C-T`.
    pub fn from_gnomad(&self, expression: &str) -> Result<Allele, TranslationError> {
        let fields = GNOMAD_RE
            .captures(expression)
            .ok_or(TranslationError::InvalidExpression)?;
        let pos = fields["pos"]
            .parse()
            .map_err(|_| TranslationError::InvalidPosition)?;
        self.from_vcf_fields(&fields["chr"], pos, &fields["ref"], &fields["alt"])
    }

    /// Translate a one-based VCF position and one literal alternate allele.
    pub fn from_vcf_fields(
        &self,
        chrom: &str,
        position: i64,
        reference: &str,
        alternate: &str,
    ) -> Result<Allele, TranslationError> {
        let valid = |s: &str| {
            !s.is_empty()
                && s.bytes()
                    .all(|b| BASES.as_bytes().contains(&b.to_ascii_uppercase()))
        };
        if chrom.is_empty() || !valid(reference) || !valid(alternate) {
            return Err(TranslationError::InvalidExpression);
        }
        if position < 1 {
            return Err(TranslationError::InvalidPosition);
        }
        let start = position - 1;
        let end = start
            .checked_add(reference.len() as i64)
            .ok_or(TranslationError::InvalidPosition)?;
        let sequence = format!("{}:{chrom}", self.assembly);
        let accession = self
            .provider
            .get_aliases(&sequence)?
            .iter()
            .find_map(|alias| {
                let value = alias.strip_prefix("ga4gh:")?;
                value.strip_prefix("SQ.")?;
                value.parse::<RefgetAccession>().ok()
            })
            .ok_or_else(|| TranslationError::MissingAccession(sequence.clone()))?;
        let lo = Some(IntegerOrRange::Integer(start));
        let hi = Some(IntegerOrRange::Integer(end));
        self.provider.validate_location_bounds(&sequence, lo, hi)?;
        if self.require_validation {
            let actual = self
                .provider
                .get_sequence(&sequence, Some(start), Some(end))?;
            if !actual.eq_ignore_ascii_case(reference) {
                return Err(TranslationError::ReferenceMismatch {
                    sequence,
                    position,
                    supplied: reference.into(),
                    actual,
                });
            }
        }
        let seq_ref = SequenceReference {
            refget_accession: accession,
            id: None,
            name: None,
            description: None,
            aliases: None,
            extensions: None,
            residue_alphabet: None,
            sequence: None,
            molecule_type: None,
            circular: None,
        };
        let location = SequenceLocation {
            start: lo,
            end: hi,
            sequence_reference: Some(SequenceReferenceOrIri::SequenceReference(Box::new(seq_ref))),
            id: None,
            name: None,
            description: None,
            aliases: None,
            extensions: None,
            digest: None,
            sequence: None,
        };
        let state = LiteralSequenceExpression {
            sequence: alternate.to_ascii_uppercase().parse()?,
            id: None,
            name: None,
            description: None,
            aliases: None,
            extensions: None,
        };
        let mut allele = Allele {
            location: SequenceLocationOrIri::SequenceLocation(Box::new(location)),
            state: SequenceExpression::LiteralSequenceExpression(Box::new(state)),
            id: None,
            name: None,
            description: None,
            aliases: None,
            extensions: None,
            digest: None,
            expressions: None,
        };
        if let Some(options) = self.normalization {
            let Variation::Allele(normalized) = normalize(
                &Variation::Allele(Box::new(allele)),
                Some(self.provider),
                options,
            )?
            else {
                unreachable!("normalization preserves variation type")
            };
            allele = *normalized;
        }
        if self.identify {
            if let SequenceLocationOrIri::SequenceLocation(loc) = &mut allele.location {
                (loc.id, loc.digest) = identifiers(loc.as_ref())?;
            }
            (allele.id, allele.digest) = identifiers(&allele)?;
        }
        Ok(allele)
    }
}

fn identifiers(
    object: &impl Ga4ghIdentifiable,
) -> Result<(Option<String>, Option<Digest>), ValidationError> {
    let digest = ga4gh_digest(object);
    Ok((
        Some(format!("ga4gh:{}.{}", object.prefix(), digest)),
        Some(digest.parse()?),
    ))
}
