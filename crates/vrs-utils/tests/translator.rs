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
        Ok(vec!["refseq:NC_000019.10".into(), ID.into()])
    }
    fn get_length(&self, id: &str) -> Result<i64, DataProxyError> {
        match id {
            ID | "GRCh38:19" | "custom:MT" => Ok(44908822),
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
