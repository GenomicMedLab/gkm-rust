//! Sequence conversions, normalization, and translation.

// Copyright 2014 Bioutils Contributors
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

const AA_CODES: &[(&str, char)] = &[
    ("Ala", 'A'),
    ("Arg", 'R'),
    ("Asn", 'N'),
    ("Asp", 'D'),
    ("Asx", 'B'),
    ("Cys", 'C'),
    ("Gln", 'Q'),
    ("Glu", 'E'),
    ("Gly", 'G'),
    ("His", 'H'),
    ("Ile", 'I'),
    ("Xle", 'J'),
    ("Leu", 'L'),
    ("Lys", 'K'),
    ("Met", 'M'),
    ("Phe", 'F'),
    ("Pro", 'P'),
    ("Ser", 'S'),
    ("Thr", 'T'),
    ("Trp", 'W'),
    ("Tyr", 'Y'),
    ("Val", 'V'),
    ("Xaa", 'X'),
    ("Ter", '*'),
    ("Sec", 'U'),
    ("Glx", 'Z'),
];

fn standard_codon(codon: &[u8]) -> Option<char> {
    Some(match codon {
        b"AAA" | b"AAG" | b"AAR" => 'K',
        b"AAC" | b"AAT" | b"AAY" => 'N',
        b"ACA" | b"ACC" | b"ACG" | b"ACT" | b"ACB" | b"ACD" | b"ACH" | b"ACK" | b"ACM" | b"ACN"
        | b"ACR" | b"ACS" | b"ACV" | b"ACW" | b"ACY" => 'T',
        b"AGA" | b"AGG" | b"CGA" | b"CGC" | b"CGG" | b"CGT" | b"AGR" | b"CGB" | b"CGD" | b"CGH"
        | b"CGK" | b"CGM" | b"CGN" | b"CGR" | b"CGS" | b"CGV" | b"CGW" | b"CGY" | b"MGA"
        | b"MGG" | b"MGR" => 'R',
        b"AGC" | b"AGT" | b"TCA" | b"TCC" | b"TCG" | b"TCT" | b"AGY" | b"TCB" | b"TCD" | b"TCH"
        | b"TCK" | b"TCM" | b"TCN" | b"TCR" | b"TCS" | b"TCV" | b"TCW" | b"TCY" => 'S',
        b"ATA" | b"ATC" | b"ATT" | b"ATH" | b"ATM" | b"ATW" | b"ATY" => 'I',
        b"ATG" => 'M',
        b"CAA" | b"CAG" | b"CAR" => 'Q',
        b"CAC" | b"CAT" | b"CAY" => 'H',
        b"CCA" | b"CCC" | b"CCG" | b"CCT" | b"CCB" | b"CCD" | b"CCH" | b"CCK" | b"CCM" | b"CCN"
        | b"CCR" | b"CCS" | b"CCV" | b"CCW" | b"CCY" => 'P',
        b"CTA" | b"CTC" | b"CTG" | b"CTT" | b"TTA" | b"TTG" | b"CTB" | b"CTD" | b"CTH" | b"CTK"
        | b"CTM" | b"CTN" | b"CTR" | b"CTS" | b"CTV" | b"CTW" | b"CTY" | b"TTR" | b"YTA"
        | b"YTG" | b"YTR" => 'L',
        b"GAA" | b"GAG" | b"GAR" => 'E',
        b"GAC" | b"GAT" | b"GAY" => 'D',
        b"GCA" | b"GCC" | b"GCG" | b"GCT" | b"GCB" | b"GCD" | b"GCH" | b"GCK" | b"GCM" | b"GCN"
        | b"GCR" | b"GCS" | b"GCV" | b"GCW" | b"GCY" => 'A',
        b"GGA" | b"GGC" | b"GGG" | b"GGT" | b"GGB" | b"GGD" | b"GGH" | b"GGK" | b"GGM" | b"GGN"
        | b"GGR" | b"GGS" | b"GGV" | b"GGW" | b"GGY" => 'G',
        b"GTA" | b"GTC" | b"GTG" | b"GTT" | b"GTB" | b"GTD" | b"GTH" | b"GTK" | b"GTM" | b"GTN"
        | b"GTR" | b"GTS" | b"GTV" | b"GTW" | b"GTY" => 'V',
        b"TAA" | b"TAG" | b"TGA" | b"TAR" | b"TRA" => '*',
        b"TAC" | b"TAT" | b"TAY" => 'Y',
        b"TGC" | b"TGT" | b"TGY" => 'C',
        b"TGG" => 'W',
        b"TTC" | b"TTT" | b"TTY" => 'F',
        _ => return None,
    })
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SequenceError {
    UnknownAminoAcid(String),
    InvalidNormalizedSequence,
    IncompleteCodon,
    UndefinedCodon { codon: String, position: usize },
}

impl std::fmt::Display for SequenceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnknownAminoAcid(code) => write!(f, "Unknown amino acid {code:?}"),
            Self::InvalidNormalizedSequence => {
                f.write_str("Normalized sequence contains non-alphabetic characters")
            }
            Self::IncompleteCodon => f.write_str("Sequence length must be a multiple of three"),
            Self::UndefinedCodon { codon, position } => write!(
                f,
                "Codon {codon} at position {position}..{} is undefined in codon table",
                position + 2
            ),
        }
    }
}

impl std::error::Error for SequenceError {}

/// Check whether a sequence looks like a three-letter amino-acid sequence.
pub fn looks_like_aa3(sequence: Option<&str>) -> bool {
    sequence.is_some_and(|sequence| {
        sequence.chars().count().is_multiple_of(3)
            && sequence
                .chars()
                .nth(1)
                .is_none_or(|c| c.is_ascii_lowercase())
    })
}

pub fn aa1_to_aa3(sequence: Option<&str>) -> Result<Option<String>, SequenceError> {
    sequence
        .map(|sequence| {
            sequence
                .chars()
                .map(|code| {
                    AA_CODES
                        .iter()
                        .find(|&&(_, short)| short == code)
                        .map(|&(long, _)| long)
                        .ok_or_else(|| SequenceError::UnknownAminoAcid(code.to_string()))
                })
                .collect()
        })
        .transpose()
}

pub fn aa3_to_aa1(sequence: Option<&str>) -> Result<Option<String>, SequenceError> {
    sequence
        .map(|sequence| {
            let mut chars = sequence.chars().peekable();
            let mut result = String::new();
            while chars.peek().is_some() {
                let code: String = chars.by_ref().take(3).collect();
                let (_, short) = AA_CODES
                    .iter()
                    .find(|&&(long, _)| long == code)
                    .ok_or(SequenceError::UnknownAminoAcid(code))?;
                result.push(*short);
            }
            Ok(result)
        })
        .transpose()
}

pub fn aa_to_aa1(sequence: Option<&str>) -> Result<Option<String>, SequenceError> {
    if looks_like_aa3(sequence) {
        aa3_to_aa1(sequence)
    } else {
        Ok(sequence.map(str::to_owned))
    }
}

pub fn aa_to_aa3(sequence: Option<&str>) -> Result<Option<String>, SequenceError> {
    if looks_like_aa3(sequence) {
        Ok(sequence.map(str::to_owned))
    } else {
        aa1_to_aa3(sequence)
    }
}

fn complement_base(base: char) -> char {
    match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        other => other,
    }
}

pub fn complement(sequence: Option<&str>) -> Option<String> {
    sequence.map(|sequence| sequence.chars().map(complement_base).collect())
}

pub fn reverse_complement(sequence: Option<&str>) -> Option<String> {
    sequence.map(|sequence| sequence.chars().rev().map(complement_base).collect())
}

pub fn replace_t_to_u(sequence: Option<&str>) -> Option<String> {
    sequence.map(|sequence| sequence.replace('T', "U").replace('t', "u"))
}

pub fn replace_u_to_t(sequence: Option<&str>) -> Option<String> {
    sequence.map(|sequence| sequence.replace('U', "T").replace('u', "t"))
}

/// Replace the middle with a marker. The Python defaults are five characters and `"..."`.
pub fn elide_sequence(sequence: &str, flank: usize, marker: &str) -> String {
    let length = sequence.chars().count();
    if length
        <= flank
            .saturating_mul(2)
            .saturating_add(marker.chars().count())
    {
        return sequence.to_owned();
    }
    let mut result: String = sequence.chars().take(flank).collect();
    result.push_str(marker);
    // Python's [-0:] keeps the entire sequence.
    let right_start = if flank == 0 { 0 } else { length - flank };
    result.extend(sequence.chars().skip(right_start));
    result
}

/// Remove whitespace and asterisks, uppercase, and validate for hashing.
pub fn normalize_sequence(sequence: &str) -> Result<String, SequenceError> {
    let normalized: String = sequence
        .chars()
        .filter(|&c| !(c == '*' || c.is_whitespace() || matches!(c, '\u{1c}'..='\u{1f}')))
        .flat_map(char::to_uppercase)
        .collect();
    if normalized.bytes().all(|c| c.is_ascii_uppercase()) {
        Ok(normalized)
    } else {
        Err(SequenceError::InvalidNormalizedSequence)
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum TranslationTable {
    #[default]
    Standard,
    Selenocysteine,
    VertebrateMitochondrial,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TranslationOptions<'a> {
    pub full_codons: bool,
    pub ter_symbol: &'a str,
    pub translation_table: TranslationTable,
}

impl Default for TranslationOptions<'_> {
    fn default() -> Self {
        Self {
            full_codons: true,
            ter_symbol: "*",
            translation_table: TranslationTable::Standard,
        }
    }
}

/// Translate DNA or RNA using the selected genetic code.
pub fn translate_cds(
    sequence: Option<&str>,
    options: TranslationOptions<'_>,
) -> Result<Option<String>, SequenceError> {
    let Some(sequence) = sequence else {
        return Ok(None);
    };
    if options.full_codons && !sequence.chars().count().is_multiple_of(3) {
        return Err(SequenceError::IncompleteCodon);
    }

    let uppercase = sequence.replace(['U', 'u'], "T").to_uppercase();
    let mut chars = uppercase.chars().peekable();
    let mut protein = String::new();
    while chars.peek().is_some() {
        let mut codon = String::new();
        codon.extend(chars.by_ref().take(3));
        if codon.chars().count() < 3 {
            if !options.full_codons {
                protein.push_str(options.ter_symbol);
            }
            break;
        }
        let amino_acid = match (options.translation_table, codon.as_bytes()) {
            (TranslationTable::Selenocysteine, b"TGA") => Some('U'),
            (TranslationTable::VertebrateMitochondrial, b"AGA" | b"AGG") => Some('*'),
            (TranslationTable::VertebrateMitochondrial, b"ATA") => Some('M'),
            (TranslationTable::VertebrateMitochondrial, b"TGA") => Some('W'),
            (_, bases) => standard_codon(bases),
        };
        match amino_acid {
            Some(code) => protein.push(code),
            None if codon.bytes().any(|base| b"BDHVNUWSMKRYZ".contains(&base)) => protein.push('X'),
            None => {
                return Err(SequenceError::UndefinedCodon {
                    codon,
                    position: protein.len() * 3 + 1,
                });
            }
        }
    }
    Ok(Some(protein))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(sequence: &str, options: TranslationOptions<'_>, expected: &str) {
        assert_eq!(
            translate_cds(Some(sequence), options).unwrap().as_deref(),
            Some(expected),
            "{sequence}"
        );
    }

    #[test]
    fn standard_translation() {
        let standard = TranslationOptions::default();
        for (sequence, expected) in [
            ("ATGCGA", "MR"),
            ("AUGCGA", "MR"),
            ("augcga", "MR"),
            ("", ""),
            ("ATGTAN", "MX"),
            ("CCN", "P"),
            ("TRA", "*"),
            ("CTB", "L"),
            ("AGM", "X"),
            ("GAS", "X"),
            ("CUN", "L"),
            ("AUGTGATAA", "M**"),
        ] {
            check(sequence, standard, expected);
        }
        assert_eq!(translate_cds(None, standard), Ok(None));
        assert_eq!(
            translate_cds(Some("AUGCG"), standard),
            Err(SequenceError::IncompleteCodon)
        );
        assert_eq!(
            translate_cds(Some("AUGCGQ"), standard),
            Err(SequenceError::UndefinedCodon {
                codon: "CGQ".into(),
                position: 4
            })
        );
        let partial = TranslationOptions {
            full_codons: false,
            ..standard
        };
        check("AUGCG", partial, "M*");
        check("TTNTA", partial, "X*");
        check(
            "AUGCG",
            TranslationOptions {
                ter_symbol: "??",
                ..partial
            },
            "M??",
        );
    }

    #[test]
    fn alternate_translation_tables() {
        for (table, complete, incomplete, expected) in [
            (
                TranslationTable::Selenocysteine,
                "AUGTGATAA",
                "AUGTGATA",
                "MU*",
            ),
            (
                TranslationTable::VertebrateMitochondrial,
                "ATATGAAGGAGA",
                "ATAAG",
                "M*",
            ),
        ] {
            let options = TranslationOptions {
                translation_table: table,
                ..Default::default()
            };
            let complete_expected = if table == TranslationTable::Selenocysteine {
                "MU*"
            } else {
                "MW**"
            };
            check(complete, options, complete_expected);
            check(
                incomplete,
                TranslationOptions {
                    full_codons: false,
                    ..options
                },
                expected,
            );
            assert_eq!(
                translate_cds(Some(incomplete), options),
                Err(SequenceError::IncompleteCodon)
            );
        }
    }

    #[test]
    fn amino_acid_conversions() {
        const SHORT: &str = "CATSARELAME";
        const LONG: &str = "CysAlaThrSerAlaArgGluLeuAlaMetGlu";
        for sequence in [SHORT, LONG] {
            assert_eq!(aa_to_aa1(Some(sequence)).unwrap().as_deref(), Some(SHORT));
            assert_eq!(aa_to_aa3(Some(sequence)).unwrap().as_deref(), Some(LONG));
        }
        assert_eq!(aa1_to_aa3(Some(SHORT)).unwrap().as_deref(), Some(LONG));
        assert_eq!(aa3_to_aa1(Some(LONG)).unwrap().as_deref(), Some(SHORT));
        for convert in [aa_to_aa1, aa_to_aa3, aa1_to_aa3, aa3_to_aa1] {
            assert_eq!(convert(None), Ok(None));
        }
        assert_eq!(
            aa3_to_aa1(Some("AlaGl")),
            Err(SequenceError::UnknownAminoAcid("Gl".into()))
        );
        assert_eq!(
            aa1_to_aa3(Some("?")),
            Err(SequenceError::UnknownAminoAcid("?".into()))
        );
        assert!(looks_like_aa3(Some(LONG)));
        assert!(!looks_like_aa3(Some(SHORT)));
    }

    #[test]
    fn nucleotide_conversions() {
        assert_eq!(complement(Some("ATCG")).as_deref(), Some("TAGC"));
        assert_eq!(complement(Some("AcNT")).as_deref(), Some("TcNA"));
        assert_eq!(reverse_complement(Some("ATCG")).as_deref(), Some("CGAT"));
        assert_eq!(replace_t_to_u(Some("ACGT")).as_deref(), Some("ACGU"));
        assert_eq!(replace_u_to_t(Some("ACGU")).as_deref(), Some("ACGT"));
        for convert in [
            complement,
            reverse_complement,
            replace_t_to_u,
            replace_u_to_t,
        ] {
            assert_eq!(convert(None), None);
        }
    }

    #[test]
    fn elision_and_normalization() {
        let alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
        assert_eq!(elide_sequence(alphabet, 5, "..."), "ABCDE...VWXYZ");
        assert_eq!(elide_sequence(alphabet, 3, "..."), "ABC...XYZ");
        assert_eq!(elide_sequence(alphabet, 5, ".."), "ABCDE..VWXYZ");
        assert_eq!(elide_sequence(alphabet, 12, "..."), alphabet);
        assert_eq!(
            elide_sequence(alphabet, 12, "."),
            "ABCDEFGHIJKL.OPQRSTUVWXYZ"
        );
        assert_eq!(elide_sequence("éabcdλ", 1, "."), "é.λ");
        assert_eq!(elide_sequence("ACGT", 0, "."), ".ACGT");
        assert_eq!(normalize_sequence("ACGT").unwrap(), "ACGT");
        assert_eq!(normalize_sequence("  A C G T * ").unwrap(), "ACGT");
        assert_eq!(
            normalize_sequence("ACGT1"),
            Err(SequenceError::InvalidNormalizedSequence)
        );
    }
}
