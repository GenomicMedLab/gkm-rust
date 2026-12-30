//! Import gnomAD and VCF alleles and translate between SPDI and VRS.
use bioutils::accessions::{AccessionError, coerce_namespace};
use regex::Regex;
use std::{collections::HashSet, sync::LazyLock};
use thiserror::Error;
use vrs::{
    dataproxy::{DataProxy, DataProxyError},
    ga4gh_digest,
    identifiers::Ga4ghIdentifiable,
    models::*,
    normalize::{
        NormalizationError, NormalizationOptions, denormalize_reference_length_expression,
        normalize,
    },
};

const BASES: &str = "ACGTURYKMSWBDHVN";

/// Full expression with named captures chr, pos, ref and alt.
pub static GNOMAD_RE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(&format!(
        r"\A(?P<chr>[^-]+)-(?P<pos>[0-9]+)-(?i-u:(?P<ref>[{BASES}]+)-(?P<alt>[{BASES}]+))\z"
    ))
    .unwrap()
});

/// Full SPDI expression with zero-based inter-residue position.
pub static SPDI_RE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"\A(?P<ac>[^:]+):(?P<pos>[0-9]+):(?P<del_len_or_seq>\w*):(?P<ins_seq>\w*)\z")
        .unwrap()
});

#[derive(Debug, Error)]
#[non_exhaustive]
pub enum TranslationError {
    #[error("expected CHROM-POS-REF-ALT with a single IUPAC nucleotide allele")]
    InvalidExpression,
    #[error("expected SPDI accession:position:deletion:insertion")]
    InvalidSpdi,
    #[error(transparent)]
    Accession(#[from] AccessionError),
    #[error("allele cannot be represented in SPDI")]
    UnsupportedSpdi,
    #[error("invalid position or interval overflow")]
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
    /// Require VCF REF to match the assembly. Bounds are always checked.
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
        self.build_allele(
            &sequence,
            start,
            end,
            &alternate.to_ascii_uppercase(),
            self.require_validation.then_some(reference),
        )
    }

    /// Import zero-based SPDI such as `NC_000019.10:44908821:1:T`.
    /// An empty deletion or `0` denotes an insertion. As in VRS-Python,
    /// a literal deletion supplies only its length, even with validation enabled.
    /// Bounds are always checked. Normalization and identification default to on.
    pub fn from_spdi(&self, expression: &str) -> Result<Allele, TranslationError> {
        let fields = SPDI_RE
            .captures(expression)
            .ok_or(TranslationError::InvalidSpdi)?;
        let start: i64 = fields["pos"]
            .parse()
            .map_err(|_| TranslationError::InvalidPosition)?;
        let deletion = &fields["del_len_or_seq"];
        let length = if !deletion.is_empty() && deletion.bytes().all(|b| b.is_ascii_digit()) {
            deletion
                .parse::<i64>()
                .map_err(|_| TranslationError::InvalidPosition)?
        } else {
            deletion.chars().count() as i64
        };
        let end = start
            .checked_add(length)
            .ok_or(TranslationError::InvalidPosition)?;
        let sequence = coerce_namespace(&fields["ac"])?;
        self.build_allele(&sequence, start, end, &fields["ins_seq"], None)
    }

    /// Export RefSeq SPDI expressions with numeric nonempty deletions.
    /// Insertions have an empty deletion field. The alternate sequence is
    /// reconstructed from the reference for reference-length expressions.
    pub fn to_spdi(&self, allele: &Allele) -> Result<Vec<String>, TranslationError> {
        self.to_spdi_with_options(allele, Some("refseq"), Some(0))
    }

    /// Export the allele as supplied. None selects all namespaces or unlimited
    /// reference sequence, respectively. Longer deletions use a numeric length.
    /// Unique qualified aliases retain provider order. No matches yield an empty list.
    pub fn to_spdi_with_options(
        &self,
        allele: &Allele,
        namespace: Option<&str>,
        ref_seq_limit: Option<usize>,
    ) -> Result<Vec<String>, TranslationError> {
        let unsupported = TranslationError::UnsupportedSpdi;
        let SequenceLocationOrIri::SequenceLocation(loc) = &allele.location else {
            return Err(unsupported);
        };
        let (
            Some(SequenceReferenceOrIri::SequenceReference(sr)),
            Some(IntegerOrRange::Integer(start)),
            Some(IntegerOrRange::Integer(end)),
        ) = (&loc.sequence_reference, loc.start, loc.end)
        else {
            return Err(unsupported);
        };
        let id = format!("ga4gh:{}", sr.refget_accession.as_str());
        let aliases = self.provider.get_aliases(&id)?;
        let mut seen = HashSet::new();
        let names: Vec<_> = aliases
            .iter()
            .filter_map(|alias| {
                if !seen.insert(alias) {
                    return None;
                }
                let (ns, name) = alias.split_once(':')?;
                namespace.is_none_or(|wanted| wanted == ns).then_some(name)
            })
            .collect();
        if names.is_empty() {
            return Ok(vec![]);
        }
        let reference = self.provider.get_sequence(&id, Some(start), Some(end))?;
        let alternate = match &allele.state {
            SequenceExpression::LiteralSequenceExpression(literal) => {
                literal.sequence.as_str().to_owned()
            }
            SequenceExpression::ReferenceLengthExpression(rle) => {
                let IntegerOrRange::Integer(length) = rle.length else {
                    return Err(unsupported);
                };
                denormalize_reference_length_expression(
                    &reference,
                    usize::try_from(rle.repeat_subunit_length)
                        .map_err(|_| TranslationError::UnsupportedSpdi)?,
                    usize::try_from(length).map_err(|_| TranslationError::UnsupportedSpdi)?,
                )?
            }
            SequenceExpression::LengthExpression(_) => return Err(unsupported),
        };
        let deletion = if ref_seq_limit.is_some_and(|limit| reference.len() > limit) {
            reference.len().to_string()
        } else {
            reference
        };
        Ok(names
            .into_iter()
            .map(|name| format!("{name}:{start}:{deletion}:{alternate}"))
            .collect())
    }

    fn build_allele(
        &self,
        sequence: &str,
        start: i64,
        end: i64,
        alternate: &str,
        validate_ref: Option<&str>,
    ) -> Result<Allele, TranslationError> {
        let accession = self
            .provider
            .get_aliases(sequence)?
            .iter()
            .find_map(|alias| {
                let value = alias.strip_prefix("ga4gh:")?;
                value.strip_prefix("SQ.")?;
                value.parse::<RefgetAccession>().ok()
            })
            .ok_or_else(|| TranslationError::MissingAccession(sequence.into()))?;
        let lo = Some(IntegerOrRange::Integer(start));
        let hi = Some(IntegerOrRange::Integer(end));
        self.provider.validate_location_bounds(sequence, lo, hi)?;
        if let Some(reference) = validate_ref {
            let actual = self
                .provider
                .get_sequence(sequence, Some(start), Some(end))?;
            if !actual.eq_ignore_ascii_case(reference) {
                return Err(TranslationError::ReferenceMismatch {
                    sequence: sequence.into(),
                    position: start + 1,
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
            sequence: alternate.parse()?,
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
