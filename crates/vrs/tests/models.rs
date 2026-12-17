use serde::{Serialize, de::DeserializeOwned};
use serde_json::{Value, from_str, json, to_value};
use vrs::models::*;

fn round_trip<T: DeserializeOwned + Serialize>(value: &Value) {
    let instance: T = from_str(&value.to_string()).unwrap();
    assert_eq!(&to_value(instance).unwrap(), value);
}

fn rejects<T: DeserializeOwned>(input: &str) {
    assert!(from_str::<T>(input).is_err(), "accepted {input}");
}

#[test]
fn round_trips_all_schema_definitions() {
    let expression = json!({"syntax":"hgvs.g","value":"example","syntax_version":"1"});
    let length = json!({"type":"LengthExpression","length":[null,2]});
    let literal = json!({"type":"LiteralSequenceExpression","sequence":"AC*-"});
    let reference_length =
        json!({"type":"ReferenceLengthExpression","length":5,"repeatSubunitLength":1});
    let reference = json!({
        "type":"SequenceReference","refgetAccession":format!("SQ.{}", "a".repeat(32)),
        "residueAlphabet":"na","moleculeType":"mRNA"
    });
    let location =
        json!({"type":"SequenceLocation","sequenceReference":reference,"start":1,"end":2});
    let offset = json!({"type":"SequenceOffsetLocation","sequenceReference":"#reference","anchor":3,"anchorOrientation":"right","offsetEnd":-1});
    let relative_location = json!({"type":"RelativeSequenceLocation","baseSequenceLocation":location,"mappedSequenceLocation":offset});
    let allele = json!({
        "type":"Allele","location":location,"state":literal,"expressions":[expression],
        "extensions":[{"name":"example","value":null}]
    });
    let relative_allele = json!({"type":"RelativeAllele","baseState":length,"mappedState":reference_length,"relativeLocation":relative_location});
    let adjacency = json!({"type":"Adjacency","adjoinedSequences":[relative_location,{"type":"SequenceLocation","end":2}]});
    let terminus = json!({"type":"Terminus","location":"#/location"});
    let traversal =
        json!({"type":"TraversalBlock","orientation":"reverse_complement","component":adjacency});
    let block =
        json!({"type":"CisPhasedBlock","members":[allele,"#allele"],"sequenceReference":reference});
    let derivative = json!({"type":"DerivativeMolecule","components":[allele,block,terminus,traversal,"#component"]});
    let change = json!({"type":"CopyNumberChange","location":"#location","copyChange":"regional base ploidy"});
    let count = json!({"type":"CopyNumberCount","location":location,"copies":[2,null]});

    round_trip::<Expression>(&expression);
    round_trip::<LengthExpression>(&length);
    round_trip::<LiteralSequenceExpression>(&literal);
    round_trip::<ReferenceLengthExpression>(&reference_length);
    round_trip::<SequenceReference>(&reference);
    round_trip::<SequenceLocation>(&location);
    round_trip::<SequenceOffsetLocation>(&offset);
    round_trip::<RelativeSequenceLocation>(&relative_location);
    round_trip::<Allele>(&allele);
    round_trip::<RelativeAllele>(&relative_allele);
    round_trip::<Adjacency>(&adjacency);
    round_trip::<Terminus>(&terminus);
    round_trip::<TraversalBlock>(&traversal);
    round_trip::<CisPhasedBlock>(&block);
    round_trip::<DerivativeMolecule>(&derivative);
    round_trip::<CopyNumberChange>(&change);
    round_trip::<CopyNumberCount>(&count);
    round_trip::<Range>(&json!([null, null]));
    round_trip::<Residue>(&json!("A"));
    round_trip::<SequenceString>(&json!(""));
    for value in [&location, &relative_location] {
        round_trip::<Location>(value);
    }
    for value in [&length, &literal, &reference_length] {
        round_trip::<SequenceExpression>(value);
    }
    for value in [
        &allele,
        &relative_allele,
        &adjacency,
        &terminus,
        &block,
        &derivative,
    ] {
        round_trip::<MolecularVariation>(value);
        round_trip::<Variation>(value);
    }
    for value in [&change, &count] {
        round_trip::<SystemicVariation>(value);
        round_trip::<Variation>(value);
    }
}

#[test]
fn rejects_invalid_wire_shapes_and_constraints() {
    for input in [
        r#"{}"#,
        r#"{"type":"Terminus"}"#,
        r#"{"type":"SequenceLocation","type":"SequenceLocation"}"#,
        r#"{"type":"SequenceLocation","sequenceReference":null}"#,
        r#"{"type":"SequenceLocation","start":[1]}"#,
        r#"{"type":"SequenceLocation","end":[1,2,3]}"#,
        r#"{"type":"SequenceLocation","end":0.5}"#,
        r#"{"type":"SequenceLocation","digest":"short"}"#,
        r#"["SequenceLocation"]"#,
    ] {
        rejects::<SequenceLocation>(input);
    }
    rejects::<SequenceExpression>(r#"{"type":"LengthExpression","sequence":""}"#);
    rejects::<Allele>(
        r#"{"type":"Allele","location":{"type":"SequenceLocation","start":1,"start":2},"state":{"type":"LengthExpression"}}"#,
    );
    rejects::<Expression>(r#"{"syntax":"hgvs.g","value":"a","syntaxVersion":"1"}"#);
    rejects::<Expression>(r#"["hgvs.g","a"]"#);
    rejects::<CisPhasedBlock>(r##"{"type":"CisPhasedBlock","members":["#one"]}"##);
    rejects::<DerivativeMolecule>(r#"{"type":"DerivativeMolecule","components":[]}"#);
    rejects::<Adjacency>(
        r#"{"type":"Adjacency","adjoinedSequences":[{"type":"SequenceLocation"}]}"#,
    );
    rejects::<Adjacency>(
        r#"{"type":"Adjacency","adjoinedSequences":[{"type":"SequenceLocation","start":1,"end":2},{"type":"SequenceLocation"}]}"#,
    );
    rejects::<Adjacency>(
        r##"{"type":"Adjacency","adjoinedSequences":["#one",{"type":"SequenceLocation"}]}"##,
    );
    rejects::<Variation>(r#"{"type":"TraversalBlock"}"#);
    rejects::<SequenceString>(r#""Aa""#);
    rejects::<Residue>(r#""a""#);
    rejects::<RefgetAccession>(r#""SQ.short""#);
}

#[test]
fn construction_preserves_collection_and_scalar_constraints() {
    assert!(AtLeastTwo::try_from(vec![1]).is_err());
    assert_eq!(
        AtLeastTwo::try_from(vec![1, 2]).unwrap().as_slice(),
        &[1, 2]
    );
    assert!("bad".parse::<SequenceString>().is_err());
    assert_eq!("AC".parse::<SequenceString>().unwrap().as_str(), "AC");
    let position: SequenceLocation =
        from_str(r#"{"type":"SequenceLocation","start":1,"end":2}"#).unwrap();
    assert!(AdjoinedLocation::try_from(position).is_err());
}
