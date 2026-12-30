use serde_json::{json, to_value};
use vrs::{
    dataproxy::{DataProxy, DataProxyError},
    ga4gh_identify,
    normalize::NormalizationOptions,
};
use vrs_utils::translator::{AlleleTranslator, GNOMAD_RE, TranslationError};

const ID: &str = "ga4gh:SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl";
struct Reference;
impl DataProxy for Reference {
    fn get_aliases(&self, id: &str) -> Result<Vec<String>, DataProxyError> {
        self.get_length(id)?;
        // Providers may repeat a qualified alias.
        Ok(vec![
            "refseq:NC_000019.10".into(),
            ID.into(),
            "refseq:NC_000019.10".into(),
        ])
    }
    fn get_length(&self, id: &str) -> Result<i64, DataProxyError> {
        match id {
            ID | "refseq:NC_000019.10" | "GRCh38:19" | "custom:MT" => Ok(44908822),
            _ => Err(DataProxyError::NotFound {
                sequence_id: id.into(),
            }),
        }
    }
    fn get_sequence(
        &self,
        id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        self.get_length(id)?;
        match (start, end) {
            (Some(44908821), Some(44908822)) => Ok("C".into()),
            (Some(a), Some(b)) if a >= 0 && b <= 5 && a <= b => {
                Ok("GAAAT"[a as usize..b as usize].into())
            }
            _ => Err(DataProxyError::InvalidRange { start, end }),
        }
    }
}

#[test]
fn python_snv() {
    let t = AlleleTranslator::new(&Reference);
    let a = t.from_gnomad("19-44908822-c-t").unwrap();
    assert_eq!(a, t.from_vcf_fields("19", 44908822, "C", "T").unwrap());
    assert_eq!(a.id.as_deref(), Some(ga4gh_identify(&a).as_str()));
    let value = to_value(a).unwrap();
    assert_eq!(value["id"], "ga4gh:VA.0AePZIWZUNsUlQTamyLrjm2HWUw2opLt");
    assert_eq!(
        value["location"]["id"],
        "ga4gh:SL.wIlaGykfwHIpPY2Fcxtbx4TINbbODFVz"
    );
    assert_eq!(
        value["location"]["sequenceReference"]["refgetAccession"],
        &ID[6..]
    );
    assert_eq!(value["state"]["sequence"], "T");
}

#[test]
fn padded_and_normalized_indels() {
    let mut t = AlleleTranslator::new(&Reference);
    t.identify = false;
    t.assembly = "custom";
    t.normalization = None;
    let raw = to_value(t.from_gnomad("MT-1-GA-G").unwrap()).unwrap();
    assert_eq!(raw["location"]["start"], 0);
    assert_eq!(raw["location"]["end"], 2);
    assert_eq!(raw["state"]["sequence"], "G");
    assert!(raw.get("id").is_none() && raw["location"].get("id").is_none());
    t.normalization = Some(NormalizationOptions {
        rle_seq_limit: Some(0),
    });
    for (expr, len) in [("MT-1-GA-G", 2), ("MT-1-G-GA", 4)] {
        let value = to_value(t.from_gnomad(expr).unwrap()).unwrap();
        assert_eq!(value["location"]["start"], 1);
        assert_eq!(value["location"]["end"], 4);
        assert_eq!(
            value["state"],
            json!({"type":"ReferenceLengthExpression","length":len,"repeatSubunitLength":1})
        );
    }
}

#[test]
fn validation_and_bounds() {
    let mut t = AlleleTranslator::new(&Reference);
    assert!(matches!(
        t.from_gnomad("19-1-A-C"),
        Err(TranslationError::ReferenceMismatch { .. })
    ));
    t.require_validation = false;
    t.normalization = None;
    assert!(t.from_gnomad("19-1-A-C").is_ok());
    assert!(matches!(
        t.from_gnomad("19-44908822-CC-T"),
        Err(TranslationError::Provider(DataProxyError::InvalidLocation(
            _
        )))
    ));
    assert!(matches!(
        t.from_gnomad("X-1-A-C"),
        Err(TranslationError::Provider(DataProxyError::NotFound { .. }))
    ));
    for expr in [
        "19-0-A-C",
        "19-9223372036854775807-AC-T",
        "19-999999999999999999999-A-T",
    ] {
        assert!(matches!(
            t.from_gnomad(expr),
            Err(TranslationError::InvalidPosition)
        ));
    }
}

#[test]
fn full_match_only() {
    assert!(GNOMAD_RE.is_match("chrX-1-acgturykmswbdhvn-N"));
    let t = AlleleTranslator::new(&Reference);
    for expr in [
        "1-55516888-G-GA,GT",
        "19-44908822-C-T;foo",
        "19-1-A-X",
        "19-1-A-*",
        "19-1--A",
        "19-1-A-C\n",
    ] {
        assert!(matches!(
            t.from_gnomad(expr),
            Err(TranslationError::InvalidExpression)
        ));
    }
}

#[test]
fn spdi_snv() {
    let t = AlleleTranslator::new(&Reference);
    let numeric = "NC_000019.10:44908821:1:T";
    let literal = "NC_000019.10:44908821:C:T";
    let mut a = t.from_spdi(numeric).unwrap();
    assert_eq!(a, t.from_spdi(literal).unwrap());
    assert_eq!(a, t.from_gnomad("19-44908822-C-T").unwrap());
    assert_eq!(t.to_spdi(&a).unwrap(), [numeric]);
    assert_eq!(
        t.to_spdi_with_options(&a, Some("refseq"), Some(1)).unwrap(),
        [literal]
    );
    assert_eq!(t.to_spdi_with_options(&a, None, None).unwrap().len(), 2);
    assert!(
        t.to_spdi_with_options(&a, Some("other"), None)
            .unwrap()
            .is_empty()
    );
    a.location = vrs::models::SequenceLocationOrIri::IriReference("example".parse().unwrap());
    assert!(matches!(
        t.to_spdi(&a),
        Err(TranslationError::UnsupportedSpdi)
    ));
}

#[test]
fn spdi_validation() {
    let mut t = AlleleTranslator::new(&Reference);
    t.normalization = None;
    for expr in [
        "NC_000019.10:44908821:1:T:extra",
        "NC_000019.10:-1::T",
        "NC_000019.10:0:1",
    ] {
        assert!(matches!(
            t.from_spdi(expr),
            Err(TranslationError::InvalidSpdi)
        ));
    }
    assert!(t.from_spdi("NC_000019.10:0::A").is_ok());
    assert!(t.from_spdi("NC_000019.10:44908822:0:A").is_ok());
    assert!(matches!(
        t.from_spdi("NC_000019.10:44908823::A"),
        Err(TranslationError::Provider(DataProxyError::InvalidLocation(
            _
        )))
    ));
    assert!(matches!(
        t.from_spdi("NC_000019.10:9223372036854775807:1:T"),
        Err(TranslationError::InvalidPosition)
    ));
    assert!(matches!(
        t.from_spdi("NC_000020.1:0::A"),
        Err(TranslationError::Provider(DataProxyError::NotFound { .. }))
    ));
}

// spdi.json copies test_allele_translator.py examples and flanking residues
// from its SeqRepo cassettes. Raw imports need only alias and bounds lookups.
struct Window {
    alias: String,
    assembly_alias: Option<String>,
    length: i64,
    id: String,
    offset: i64,
    bases: String,
}

impl DataProxy for Window {
    fn get_length(&self, id: &str) -> Result<i64, DataProxyError> {
        assert!(id == self.alias || id == self.id || self.assembly_alias.as_deref() == Some(id));
        Ok(self.length)
    }
    fn get_aliases(&self, id: &str) -> Result<Vec<String>, DataProxyError> {
        self.get_length(id)?;
        Ok(vec![self.alias.clone(), self.id.clone()])
    }
    fn get_sequence(
        &self,
        id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        self.get_length(id)?;
        let index = |p: Option<i64>| (p.unwrap() - self.offset) as usize;
        self.bases
            .get(index(start)..index(end))
            .map(String::from)
            .ok_or(DataProxyError::InvalidRange { start, end })
    }
}

#[test]
fn python_spdi_parity() {
    let cases: Vec<serde_json::Value> = serde_json::from_str(include_str!("spdi.json")).unwrap();
    for case in cases {
        let expected = &case["expected"];
        for input in case["inputs"].as_array().unwrap() {
            let expr = input.as_str().unwrap();
            let gnomad = case["gnomad"].as_str();
            let reference = Window {
                assembly_alias: gnomad.map(|g| format!("GRCh38:{}", g.split_once('-').unwrap().0)),
                length: 250_000_000,
                alias: format!("refseq:{}", expr.split_once(':').unwrap().0),
                id: format!(
                    "ga4gh:{}",
                    expected["location"]["sequenceReference"]["refgetAccession"]
                        .as_str()
                        .unwrap()
                ),
                offset: case["offset"].as_i64().unwrap_or_default(),
                bases: case["window"].as_str().unwrap_or_default().into(),
            };
            let mut t = AlleleTranslator::new(&reference);
            t.identify = false;
            if reference.bases.is_empty() {
                t.normalization = None;
                assert_eq!(
                    &to_value(t.from_spdi(expr).unwrap()).unwrap(),
                    expected,
                    "{expr}"
                );
                continue;
            }
            for limit in [None, Some(0), Some(1), Some(2), Some(50)] {
                t.normalization = Some(NormalizationOptions {
                    rle_seq_limit: limit,
                });
                let a = t.from_spdi(expr).unwrap();
                if let Some(g) = gnomad {
                    let from_gnomad = t.from_gnomad(g).unwrap();
                    assert_eq!(from_gnomad, a, "{g} at limit {limit:?}");
                    assert_eq!(
                        t.to_spdi_with_options(&from_gnomad, Some("refseq"), None)
                            .unwrap(),
                        [expr]
                    );
                }
                let mut want = expected.clone();
                if limit.is_some_and(|n| want["state"]["length"].as_u64().unwrap() > n as u64) {
                    want["state"].as_object_mut().unwrap().remove("sequence");
                }
                assert_eq!(to_value(&a).unwrap(), want, "{expr}");
                assert_eq!(
                    t.to_spdi_with_options(&a, Some("refseq"), None).unwrap(),
                    [expr]
                );
            }
        }
    }
}

// VRS-Python test_location_bounds.py and the spdi-insertion-at-end cassette.
#[test]
fn spdi_transcript_bounds() {
    let reference = Window {
        alias: "refseq:NM_000551.3".into(),
        assembly_alias: None,
        length: 4560,
        id: "ga4gh:SQ.v_QTc1p-MUYdgrRv4LMT6ByXIOsdw3C_".into(),
        offset: 4559,
        bases: "G".into(),
    };
    let t = AlleleTranslator::new(&reference);
    let a = t.from_spdi("NM_000551.3:4560:0:AAA").unwrap();
    let loc = to_value(&a.location).unwrap();
    assert_eq!(loc["start"], 4560);
    assert_eq!(loc["end"], 4560);
    assert_eq!(t.to_spdi(&a).unwrap(), ["NM_000551.3:4560::AAA"]);
    assert!(matches!(
        t.from_spdi("NM_000551.3:5000:0:AAA"),
        Err(TranslationError::Provider(DataProxyError::InvalidLocation(
            _
        )))
    ));
}
