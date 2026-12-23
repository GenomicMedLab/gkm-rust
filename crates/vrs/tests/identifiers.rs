use serde_json::{Value, from_value, json};
use vrs::{ga4gh_digest, ga4gh_identify, ga4gh_serialize, models::*};

#[test]
fn vrs_validation_vectors() {
    // Input, canonical JSON and ID from ga4gh/vrs validation/models.yaml.
    // One SequenceReference type default is explicit for Rust deserialization.
    // The last two cases use the additional 2.0.1 schemas and Python hashlib.
    let cases: Vec<(Value, Option<String>, Option<String>)> =
        serde_json::from_str(include_str!("identifiers.json")).unwrap();
    for (input, canonical, id) in cases {
        let bytes = match input["type"].as_str().unwrap() {
            "SequenceReference" => {
                ga4gh_serialize(&from_value::<SequenceReference>(input).unwrap())
            }
            "LengthExpression" | "LiteralSequenceExpression" | "ReferenceLengthExpression" => {
                ga4gh_serialize(&from_value::<SequenceExpression>(input).unwrap())
            }
            "SequenceLocation" | "RelativeSequenceLocation" => {
                let location: Location = from_value(input).unwrap();
                assert_eq!(ga4gh_identify(&location), id.unwrap());
                ga4gh_serialize(&location)
            }
            _ => {
                let variation: Variation =
                    from_value(input).unwrap_or_else(|e| panic!("{id:?} {e}"));
                assert_eq!(ga4gh_identify(&variation), id.unwrap());
                ga4gh_serialize(&variation)
            }
        };
        if let Some(expected) = canonical {
            assert_eq!(String::from_utf8(bytes).unwrap(), expected);
        }
    }
}

#[test]
fn reference_and_inline_location_agree_even_with_stale_metadata() {
    let mut allele: Allele = from_value(json!({
        "type":"Allele", "location":{"type":"SequenceLocation","start":1,
            "digest":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA","name":"ignored"},
        "state":{"type":"LengthExpression"}
    }))
    .unwrap();
    let before = ga4gh_digest(&allele);
    let SequenceLocationOrIri::SequenceLocation(location) = &mut allele.location else {
        unreachable!()
    };
    location.start = None;
    let id = ga4gh_identify(location.as_ref());
    let after = ga4gh_digest(&allele);
    assert_ne!(before, after);
    allele.location = from_value(json!(id)).unwrap();
    assert_eq!(ga4gh_digest(&allele), after);
    allele.location = from_value(json!("example:loc")).unwrap();
    assert_eq!(ga4gh_serialize(&allele), br#"{"location":"example:loc","state":{"length":null,"type":"LengthExpression"},"type":"Allele"}"#);
}
