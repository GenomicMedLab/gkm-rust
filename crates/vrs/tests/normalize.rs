use serde::Deserialize;
use serde_json::Value;
use vrs::{
    dataproxy::{DataProxy, DataProxyError},
    models::Variation,
    normalize,
    normalize::NormalizationOptions,
};

#[derive(Deserialize)]
struct Case {
    id: String,
    input: Variation,
    reference_length: Option<i64>,
    rle_seq_limit: Option<usize>,
    #[serde(flatten)]
    outcome: Outcome,
}

#[derive(Deserialize)]
#[serde(untagged)]
enum Outcome {
    Allele { expected: Variation },
    Bounds { expected_location: Value },
    Error { expected_error: String },
}

// Contiguous windows merged from the Python SeqRepo cassettes. The bounds
// windows come from NM_000551.3 in tests/data/seqrepo.
struct Reference {
    accession: String,
    length: i64,
    windows: &'static [(i64, &'static str)],
}

impl Reference {
    fn for_case(input: &Variation, reference_length: Option<i64>) -> Self {
        let value = serde_json::to_value(input).unwrap();
        let accession = value["location"]["sequenceReference"]["refgetAccession"]
            .as_str()
            .unwrap();
        let (length, windows): (_, &'static [(i64, &'static str)]) = match accession {
            "SQ.0iKlIQk2oZLoeOG9P1riRU6hvL5Ux8TV" => (170805979, &[(26090950, "C")]),
            "SQ.w0WZEvgJF0zf_P4yyTzjjv9oW1z61HHP" => (156040895, &[(155980372, "GGTTAA")]),
            "SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl" => (58617616, &[(289463, "TCAGCAC")]),
            "SQ.Ya6Rs7DHhDeg7YaOSg1EoNi3U_nQ9SvO" => (
                248956422,
                &[
                    (66925, "AGA"),
                    (766398, "GAATAAATAC"),
                    (930135, "TCTCCTCCTG"),
                    (939145, "GA"),
                    (1752907, "CCCTCCTCCTCCTCCTCCTCCTCCTCCTCG"),
                    (100210777, "AA"),
                    (236900412, "AA"),
                ],
            ),
            "SQ.v_QTc1p-MUYdgrRv4LMT6ByXIOsdw3C_" => (
                reference_length.unwrap(),
                &[
                    (0, "CCTCG"),
                    (
                        4399,
                        "CTGTAGCATGAATAATGTTTGTTTTTCATTTCGAATCTTGTGAATGTATTAAATATATCGCTCTTAAGAGACGGTGAAGTTCCTATTTCAAGTTTTTTTTTTT",
                    ),
                ],
            ),
            _ => panic!("missing reference {accession}"),
        };
        Self {
            accession: accession.to_owned(),
            length,
            windows,
        }
    }
}

impl DataProxy for Reference {
    fn get_length(&self, id: &str) -> Result<i64, DataProxyError> {
        if id.strip_prefix("ga4gh:").unwrap_or(id) == self.accession {
            Ok(self.length)
        } else {
            Err(DataProxyError::NotFound {
                sequence_id: id.into(),
            })
        }
    }

    fn get_aliases(&self, id: &str) -> Result<Vec<String>, DataProxyError> {
        self.get_length(id)?;
        Ok(vec![format!("ga4gh:{}", self.accession)])
    }

    fn get_sequence(
        &self,
        id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        let length = self.get_length(id)?;
        let (lo, hi) = (start.unwrap_or(0), end.unwrap_or(length));
        if lo < 0 || hi < lo || hi > length {
            return Err(DataProxyError::InvalidRange { start, end });
        }
        if lo == hi {
            return Ok(String::new());
        }
        for &(offset, bases) in self.windows {
            if lo >= offset && hi <= offset + bases.len() as i64 {
                return Ok(bases[(lo - offset) as usize..(hi - offset) as usize].into());
            }
        }
        panic!("unrecorded reference interval {id} [{lo}, {hi})")
    }
}

fn check(id: &str) {
    let cases: Vec<Case> = serde_json::from_str(include_str!("normalize.json")).unwrap();
    let case = cases
        .into_iter()
        .find(|case| case.id.replace('-', "_") == id)
        .unwrap();
    let reference = Reference::for_case(&case.input, case.reference_length);
    let mut options = NormalizationOptions::default();
    if let Some(limit) = case.rle_seq_limit {
        options.rle_seq_limit = Some(limit);
    }
    let result = normalize(&case.input, Some(&reference), options);
    match case.outcome {
        Outcome::Allele { expected } => assert_eq!(result.unwrap(), expected),
        Outcome::Bounds { expected_location } => {
            let actual = serde_json::to_value(result.unwrap()).unwrap();
            for key in ["start", "end"] {
                assert_eq!(actual["location"][key], expected_location[key], "{key}");
            }
        }
        Outcome::Error { expected_error } => {
            assert_eq!(result.unwrap_err().to_string(), expected_error)
        }
    }
}

macro_rules! cases {
    ($($name:ident),+ $(,)?) => {
        $(#[test]
        fn $name() {
            check(stringify!($name));
        })+
    }
}

cases!(
    allele_dict1,
    allele_dict2,
    allele_dict3,
    allele_dict4,
    allele_dict5,
    allele_dict6,
    clinvar_substitution_2bp,
    unambiguous_insertion_in_repeat,
    clinvar_deletion,
    clinvar_microsatellite,
    clinvar_tandem_repeat,
    clinvar_microsatellite_insertion,
    partial_repeat_insertion,
    middle_ins_4bp,
    tail_ins_2bp,
    tail_ins_4bp,
    deletion_spanning_boundary,
    middle_del_2bp,
    tail_del_2bp,
    tail_del_4bp,
    indefinite_ranges_open_outward,
    indefinite_start_range_from_zero,
    indefinite_end_range_from_zero,
    definite_range_end_past_end,
);
