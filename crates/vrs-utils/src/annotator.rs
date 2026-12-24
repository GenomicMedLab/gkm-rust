//! Streaming VCF annotation with normalized VRS Allele identifiers.
use crate::translator::{AlleleTranslator, TranslationError};
use noodles_vcf::{
    self as vcf,
    header::record::value::{
        Map,
        map::{
            Info,
            info::{Number, Type},
        },
    },
};
use std::io::{self, BufRead, Write};
use thiserror::Error;
use vrs::{
    dataproxy::{DataProxy, DataProxyError},
    normalize::NormalizationError,
};

pub const IDS_FIELD: &str = "VRS_Allele_IDs";

#[derive(Debug, Error)]
pub enum AnnotationError {
    #[error(transparent)]
    Header(#[from] vcf::header::parser::ParseError),
    #[error(transparent)]
    Io(#[from] io::Error),
    #[error("invalid VCF record {0}")]
    InvalidRecord(usize),
    #[error("{chrom}:{position}: {source}")]
    Translation {
        chrom: String,
        position: i64,
        source: TranslationError,
    },
}

pub struct VcfAnnotator<'a> {
    provider: &'a dyn DataProxy,
    pub assembly: &'a str,
    pub include_ref: bool,
}

impl<'a> VcfAnnotator<'a> {
    pub fn new(provider: &'a dyn DataProxy) -> Self {
        Self {
            provider,
            assembly: "GRCh38",
            include_ref: true,
        }
    }

    /// Annotate a single site in allele order. Missing IDs occupy their original slots.
    pub fn annotate_record(
        &self,
        chrom: &str,
        position: i64,
        reference: &str,
        alts: &str,
        mut warn: impl FnMut(AnnotationError),
    ) -> Result<Vec<Option<String>>, AnnotationError> {
        let mut translator = AlleleTranslator::new(self.provider);
        translator.assembly = self.assembly;
        let mut ids = Vec::new();
        let mut failed_site = false;
        let alternates = alts.split(',').filter(|_| !matches!(alts, "" | "."));
        for alt in self
            .include_ref
            .then_some(reference)
            .into_iter()
            .chain(alternates)
        {
            if failed_site
                || matches!(alt, "*" | ".")
                || alt.starts_with('<')
                || alt.contains(['[', ']'])
            {
                ids.push(None);
                continue;
            }
            match translator.from_vcf_fields(chrom, position, reference, alt) {
                Ok(allele) => ids.push(allele.id),
                Err(source) => {
                    let fatal = matches!(
                        source,
                        TranslationError::Provider(DataProxyError::Backend { .. })
                            | TranslationError::Normalization(NormalizationError::Provider(
                                DataProxyError::Backend { .. }
                            ))
                    );
                    failed_site = matches!(
                        source,
                        TranslationError::ReferenceMismatch { .. }
                            | TranslationError::MissingAccession(_)
                            | TranslationError::Provider(_)
                    );
                    let error = AnnotationError::Translation {
                        chrom: chrom.into(),
                        position,
                        source,
                    };
                    if fatal {
                        return Err(error);
                    }
                    warn(error);
                    ids.push(None);
                }
            }
        }
        Ok(ids)
    }

    /// Read and write uncompressed VCF streams, retaining one record at a time.
    pub fn annotate(
        &self,
        mut input: impl BufRead,
        mut output: impl Write,
        mut warn: impl FnMut(AnnotationError),
    ) -> Result<(), AnnotationError> {
        let mut header = read_header(&mut input)?;
        let (number, label) = if self.include_ref {
            (Number::R, "REF and ALT")
        } else {
            (Number::A, "ALT")
        };
        header.infos_mut().insert(
            IDS_FIELD.into(),
            Map::<Info>::new(
                number,
                Type::String,
                format!("GA4GH VRS Allele identifiers for {label} alleles"),
            ),
        );
        vcf::io::Writer::new(&mut output).write_header(&header)?;
        let samples = header.sample_names().len();
        let columns = if samples == 0 { 8 } else { 9 + samples };
        let mut line = String::new();
        let mut record = vcf::Record::default();
        let mut index = 0;
        // Keep the raw line so unrelated INFO and genotype fields need no re-encoding.
        loop {
            line.clear();
            if input.read_line(&mut line)? == 0 {
                break;
            }
            index += 1;
            let raw = line.trim_end_matches(['\r', '\n']);
            let invalid = || AnnotationError::InvalidRecord(index);
            if raw.split('\t').count() != columns {
                return Err(invalid());
            }
            vcf::io::Reader::new(line.as_bytes()).read_record(&mut record)?;
            let pos = record.variant_start().transpose()?.ok_or_else(invalid)?;
            let pos = i64::try_from(usize::from(pos)).map_err(|_| invalid())?;
            let chrom = record.reference_sequence_name();
            let reference = record.reference_bases();
            if chrom.is_empty() || reference.is_empty() || reference == "." {
                return Err(invalid());
            }
            let ids = self.annotate_record(
                chrom,
                pos,
                reference,
                record.alternate_bases().as_ref(),
                &mut warn,
            )?;
            let info_start = raw.match_indices('\t').nth(6).ok_or_else(invalid)?.0 + 1;
            let rest = &raw[info_start..];
            let (info, tail) = rest.split_at(rest.find('\t').unwrap_or(rest.len()));
            let mut fields: Vec<_> = info
                .split(';')
                .filter(|s| !matches!(*s, "." | "") && s.split('=').next() != Some(IDS_FIELD))
                .collect();
            let annotation;
            if !ids.is_empty() {
                let values = ids
                    .iter()
                    .map(|v| v.as_deref().unwrap_or("."))
                    .collect::<Vec<_>>()
                    .join(",");
                annotation = format!("{IDS_FIELD}={values}");
                fields.push(&annotation);
            }
            if fields.is_empty() {
                fields.push(".")
            }
            writeln!(output, "{}{}{tail}", &raw[..info_start], fields.join(";"))?;
        }
        output.flush()?;
        Ok(())
    }
}

// Some 1000 Genomes files declare DP twice with different descriptions.
// Keep the first declaration only when both agree on how to decode values.
fn read_header(input: &mut impl BufRead) -> Result<vcf::Header, AnnotationError> {
    use vcf::header::{
        Parser,
        parser::{Entry, ParseError},
    };
    let mut parser = Parser::default();
    let mut format = String::new();
    let mut line = String::new();
    let mut duplicates = Vec::new();
    loop {
        line.clear();
        if input.read_line(&mut line)? == 0 {
            break;
        }
        let src = line.trim_end_matches(['\r', '\n']);
        match parser.parse_partial(src.as_bytes()) {
            Ok(Entry::FileFormat(_)) => format.push_str(src),
            Ok(Entry::Header) => break,
            Ok(_) => (),
            Err(ParseError::DuplicateInfoId(id)) => {
                let mut single = Parser::default();
                single.parse_partial(format.as_bytes())?;
                if let Entry::Info(_, info) = single.parse_partial(src.as_bytes())? {
                    duplicates.push((id, info.number(), info.ty()));
                }
            }
            Err(e) => return Err(e.into()),
        }
    }
    let header = parser.finish()?;
    for (id, number, ty) in duplicates {
        let first = &header.infos()[&id];
        if first.number() != number || first.ty() != ty {
            return Err(ParseError::DuplicateInfoId(id).into());
        }
    }
    Ok(header)
}
