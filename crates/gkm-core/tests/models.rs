use gkm_core::models::*;
use serde::{Serialize, de::DeserializeOwned};
use serde_json::{Value, from_str, json, to_value};

fn round_trip<T: DeserializeOwned + Serialize>(input: Value) {
    let model: T = from_str(&input.to_string()).unwrap();
    assert_eq!(to_value(model).unwrap(), input);
}

fn rejects<T: DeserializeOwned>(inputs: &[&str]) {
    for input in inputs {
        assert!(from_str::<T>(input).is_err(), "accepted {input}");
    }
}

#[test]
fn scalar_validation_and_round_trips() {
    round_trip::<Code>(json!("two words"));
    round_trip::<Date>(json!("2024-02-29"));
    round_trip::<DateTime>(json!("2024-02-29T01:02:03.400+05:30"));
    for iri in ["https://example.org/雪", "../雪", "#/concepts/0"] {
        round_trip::<IriReference>(json!(iri));
    }
    for (code, valid) in [
        ("two words", true),
        ("", false),
        (" trailing ", false),
        ("two  words", false),
        ("two\twords", false),
    ] {
        assert_eq!(code.parse::<Code>().is_ok(), valid);
        assert_eq!(from_str::<Code>(&json!(code).to_string()).is_ok(), valid);
    }
    for input in ["2023-02-29", "2024-2-09"] {
        assert!(input.parse::<Date>().is_err());
        rejects::<Date>(&[&json!(input).to_string()]);
    }
    for input in [
        "2024-02-29T01:02:03",
        "2024-02-29T01:02:03+24:00",
        "2024-02-29 01:02:03Z",
    ] {
        assert!(input.parse::<DateTime>().is_err());
        rejects::<DateTime>(&[&json!(input).to_string()]);
    }
    for input in ["/bad%zz", "with space"] {
        assert!(input.parse::<IriReference>().is_err());
        rejects::<IriReference>(&[&json!(input).to_string()]);
    }
}

#[test]
fn objects_round_trip() {
    let coding = json!({
        "id": "coding-1", "code": "abc", "system": "example terminology",
        "name": "example", "systemVersion": "1", "iris": ["#ref"],
        "extensions": [{"name": "source", "value": null}]
    });
    round_trip::<Coding>(coding.clone());
    for relation in [
        "closeMatch",
        "exactMatch",
        "broadMatch",
        "narrowMatch",
        "relatedMatch",
    ] {
        round_trip::<ConceptMapping>(json!({"coding": coding, "relation": relation}));
    }
    for value in [
        json!(null),
        json!(true),
        json!(1.25),
        json!("a"),
        json!([1]),
        json!({"a": 1}),
    ] {
        round_trip::<Extension>(json!({
            "name": "outer", "value": value,
            "extensions": [{"name": "inner", "value": null}]
        }));
    }
    round_trip::<MappableConcept>(json!({"name": "a", "primaryCoding": coding}));
    round_trip::<ConceptSet>(json!({
        "type": "ConceptSet", "membershipOperator": "AND",
        "concepts": [
            {"name": "a"},
            {"membershipOperator": "OR", "concepts": [{"name": "b"}, {"primaryCoding": coding}]}
        ]
    }));
    round_trip::<ConceptSet>(json!({
        "membershipOperator": "OR",
        "concepts": [
            {"name": "a"},
            {"type": "ConceptSet", "membershipOperator": "AND", "concepts": [{"name": "b"}, {"name": "c"}]}
        ]
    }));
}

#[test]
fn invalid_object_shapes_fail() {
    rejects::<Coding>(&[
        r#"{"code":"x"}"#,
        r#"{"code":"x","system":1}"#,
        r#"{"code":"x","system":"s","system_version":"1"}"#,
        r#"{"code":"x","system":"s","id":null}"#,
        r#"{"code":"x","system":"s","system":"other"}"#,
        r#"["x","s"]"#,
    ]);
    rejects::<Extension>(&[r#"{"name":"a"}"#, r#"{"name":"a","value":null,"extra":1}"#]);
    rejects::<ConceptMapping>(&[r#"{"coding":{"code":"x","system":"s"},"relation":"EXACTMATCH"}"#]);
    rejects::<MappableConcept>(&[
        r#"{}"#,
        r#"{"name":null}"#,
        r#"{"name":"a","primaryCoding":null}"#,
    ]);
    rejects::<ConceptSet>(&[
        r#"{"membershipOperator":"OR","concepts":[{"name":"a"}]}"#,
        r#"{"membershipOperator":"or","concepts":[{"name":"a"},{"name":"b"}]}"#,
        r#"{"type":null,"membershipOperator":"OR","concepts":[{"name":"a"},{"name":"b"}]}"#,
        r#"{"type":"Other","membershipOperator":"OR","concepts":[{"name":"a"},{"name":"b"}]}"#,
        r#"{"membershipOperator":"OR","concepts":[{"name":"a"},{"name":"b","name":"c"}]}"#,
        r#"{"membershipOperator":"OR","concepts":[{"name":"a"},{}]}"#,
        r#"{"membershipOperator":"OR","concepts":[{"name":"a"},["b"]]}"#,
    ]);
}

#[test]
fn rust_constructors_enforce_object_constraints() {
    assert!(MappableConcept::new(None, None).is_err());
    let concept = MappableConcept::new(Some("example".into()), None).unwrap();
    assert_eq!(concept.name(), Some("example"));
    assert!(concept.primary_coding().is_none());
    let member = ConceptMember::MappableConcept(concept);
    assert!(ConceptSet::new(MembershipOperator::And, vec![member.clone()]).is_err());
    let set = ConceptSet::new(MembershipOperator::Or, vec![member.clone(), member]).unwrap();
    assert_eq!(set.concepts().len(), 2);
    assert_eq!(to_value(set).unwrap()["type"], "ConceptSet");
}

#[test]
fn concept_set_with_typed_concept_and_reference() {
    round_trip::<ConceptSet>(json!({
        "type": "ConceptSet", "conceptSetType": "Gene", "membershipOperator": "OR",
        "concepts": [
            {"type": "MappableConcept", "name": "BRCA2", "aliases": ["FAD"], "description": "example"},
            "https://example.org/gene"
        ]
    }));
    rejects::<MappableConcept>(&[r#"{"name":"a","type":"Other"}"#]);
}
