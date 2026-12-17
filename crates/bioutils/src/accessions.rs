//! Accession namespace inference and chromosome name formatting.

// Copyright 2014 Bioutils Contributors (https://bitbucket.org/biocommons/bioutils)
// ##
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
// ##
// http://www.apache.org/licenses/LICENSE-2.0
// ##
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

use std::{borrow::Cow, fmt, sync::LazyLock};

use regex::Regex;

const ENSEMBL_SPECIES_PREFIXES: &str = "ENS ENSACA ENSAME ENSAMX
ENSANA ENSAPL ENSBTA ENSCAF ENSCAN ENSCAP ENSCAT ENSCCA ENSCEL ENSCGR
ENSCGR ENSCHI ENSCHO ENSCIN ENSCJA ENSCLA ENSCPO ENSCSA ENSCSAV ENSDAR
ENSDNO ENSDOR ENSEBU ENSECA ENSEEU ENSETE ENSFAL ENSFCA ENSFDA ENSGAC
ENSGAL ENSGGO ENSGMO ENSHGLF ENSHGLM ENSJJA ENSLAC ENSLAF ENSLOC
ENSMAU ENSMEU ENSMFA ENSMGA ENSMIC ENSMLE ENSMLU ENSMMU ENSMNE ENSMOC
ENSMOD ENSMPU ENSMUS ENSNGA ENSNLE ENSOAN ENSOAR ENSOCU ENSODE ENSOGA
ENSONI ENSOPR ENSORL ENSPAN ENSPCA ENSPCO ENSPEM ENSPFO ENSPMA ENSPPA
ENSPPR ENSPPY ENSPSI ENSPTI ENSPTR ENSPVA ENSRBI ENSRNO ENSRRO ENSSAR
ENSSBO ENSSCE ENSSHA ENSSSC ENSSTO ENSTBE ENSTGU ENSTNI ENSTRU ENSTSY
ENSTTR ENSVPA ENSXET ENSXMA FB MGP_129S1SvImJ_ MGP_AJ_ MGP_AKRJ_
MGP_BALBcJ_ MGP_C3HHeJ_ MGP_C57BL6NJ_ MGP_CAROLIEiJ_ MGP_CASTEiJ_
MGP_CBAJ_ MGP_DBA2J_ MGP_FVBNJ_ MGP_LPJ_ MGP_NODShiLtJ_ MGP_NZOHlLtJ_
MGP_PWKPhJ_ MGP_PahariEiJ_ MGP_SPRETEiJ_ MGP_WSBEiJ_";

static NAMESPACE_PATTERNS: LazyLock<[(Regex, &str); 4]> = LazyLock::new(|| {
    let prefixes = ENSEMBL_SPECIES_PREFIXES
        .split_whitespace()
        .collect::<Vec<_>>()
        .join("|");
    let ensembl = format!(r"^(?:{prefixes})(?:E|FM|G|GT|P|R|T)\d{{11}}(?:\.\d+)?$");
    [
        (ensembl.as_str(), "ensembl"),
        (
            r"^([A-Z]\d{5}|[A-Z]{2}\d{6}|[A-Z]{4}\d{8}|[A-J][A-Z]{2}\d{5})(\.\d+)?$",
            "insdc",
        ),
        (
            r"^((AC|AP|NC|NG|NM|NP|NR|NT|NW|XM|XP|XR|YP|ZP)_\d+|(NZ\_[A-Z]{4}\d+))(\.\d+)?$",
            "refseq",
        ),
        (
            r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$",
            "uniprot",
        ),
    ]
    .map(|(pattern, namespace)| {
        (
            Regex::new(pattern).expect("valid accession pattern"),
            namespace,
        )
    })
});

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AccessionError {
    UnknownNamespace(String),
    AmbiguousNamespace(String),
}

impl fmt::Display for AccessionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownNamespace(accession) => {
                write!(f, "Could not infer namespace for {accession}")
            }
            Self::AmbiguousNamespace(accession) => {
                write!(f, "Multiple namespaces possible for {accession}")
            }
        }
    }
}

impl std::error::Error for AccessionError {}

/// Return every namespace whose syntax matches the accession.
pub fn infer_namespaces(accession: &str) -> Vec<&'static str> {
    // Python's regex end anchor also matches before a single final newline.
    let accession = accession.strip_suffix('\n').unwrap_or(accession);
    NAMESPACE_PATTERNS
        .iter()
        .filter_map(|(pattern, namespace)| pattern.is_match(accession).then_some(*namespace))
        .collect()
}

/// Return the unique matching namespace, if any.
pub fn infer_namespace(accession: &str) -> Result<Option<&'static str>, AccessionError> {
    match infer_namespaces(accession).as_slice() {
        [] => Ok(None),
        [namespace] => Ok(Some(namespace)),
        _ => Err(AccessionError::AmbiguousNamespace(accession.to_owned())),
    }
}

/// Prefix a bare accession with its inferred namespace.
pub fn coerce_namespace(accession: &str) -> Result<Cow<'_, str>, AccessionError> {
    if accession.contains(':') {
        return Ok(Cow::Borrowed(accession));
    }
    let namespace = infer_namespace(accession)?
        .ok_or_else(|| AccessionError::UnknownNamespace(accession.to_owned()))?;
    Ok(Cow::Owned(format!("{namespace}:{accession}")))
}

/// Format a chromosome number or name with a `chr` prefix, mapping 23 and 24 to X and Y.
pub fn chr22xy(chromosome: impl fmt::Display) -> String {
    let chromosome = chromosome.to_string();
    let label = match strip_chr(&chromosome) {
        "23" => "X",
        "24" => "Y",
        label => label,
    };
    format!("chr{label}")
}

/// Add a lowercase `chr` prefix if absent.
pub fn prepend_chr(chromosome: &str) -> Cow<'_, str> {
    if chromosome.starts_with("chr") {
        Cow::Borrowed(chromosome)
    } else {
        Cow::Owned(format!("chr{chromosome}"))
    }
}

/// Remove one lowercase `chr` prefix if present.
pub fn strip_chr(chromosome: &str) -> &str {
    chromosome.strip_prefix("chr").unwrap_or(chromosome)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn namespace_patterns() {
        for (accession, expected) in [
            ("ENST00000530893.6", &["ensembl"][..]),
            ("ENST00000530893", &["ensembl"]),
            ("ENSMMUG00000000001", &["ensembl"]),
            ("MGP_C57BL6NJ_GT00000000001", &["ensembl"]),
            ("ENSQ00000530893", &[]),
            ("NM_01234", &["refseq"]),
            ("NM_01234.5", &["refseq"]),
            ("NZ_ABCD123.2", &["refseq"]),
            ("NQ_01234.5", &[]),
            ("A2BC19", &["uniprot"]),
            ("P12345", &["insdc", "uniprot"]),
            ("A0A022YWF9", &["uniprot"]),
            ("AB123456.1", &["insdc"]),
            ("NM_٠١٢٣٤.٥\n", &["refseq"]),
            ("NM_01234.5\n\n", &[]),
        ] {
            assert_eq!(infer_namespaces(accession), expected, "{accession:?}");
        }
    }

    #[test]
    fn unique_and_coerced_namespaces() {
        assert_eq!(infer_namespace("ENST00000530893.6"), Ok(Some("ensembl")));
        assert_eq!(infer_namespace("NM_01234.5"), Ok(Some("refseq")));
        assert_eq!(infer_namespace("A2BC19"), Ok(Some("uniprot")));
        assert_eq!(infer_namespace("BOGUS99"), Ok(None));
        let ambiguous = AccessionError::AmbiguousNamespace("P12345".into());
        assert_eq!(infer_namespace("P12345"), Err(ambiguous.clone()));
        assert_eq!(coerce_namespace("P12345"), Err(ambiguous));
        assert_eq!(
            coerce_namespace("refseq:NM_01234.5").unwrap(),
            "refseq:NM_01234.5"
        );
        assert_eq!(coerce_namespace("NM_01234.5").unwrap(), "refseq:NM_01234.5");
        assert_eq!(
            coerce_namespace("bogus:QQ_01234.5").unwrap(),
            "bogus:QQ_01234.5"
        );
        assert_eq!(
            coerce_namespace("QQ_01234.5"),
            Err(AccessionError::UnknownNamespace("QQ_01234.5".into()))
        );
    }

    #[test]
    fn chromosome_names() {
        for (input, expected) in [
            ("1", "chr1"),
            ("chr1", "chr1"),
            ("X", "chrX"),
            ("23", "chrX"),
            ("M", "chrM"),
        ] {
            assert_eq!(chr22xy(input), expected);
        }
        assert_eq!(chr22xy(1), "chr1");
        assert_eq!(chr22xy(23), "chrX");
        assert_eq!(chr22xy(24), "chrY");
        assert_eq!(prepend_chr("22"), "chr22");
        assert_eq!(prepend_chr("chr22"), "chr22");
        assert_eq!(strip_chr("22"), "22");
        assert_eq!(strip_chr("chr22"), "22");
    }
}
