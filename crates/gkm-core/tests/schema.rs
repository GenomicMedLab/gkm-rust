use gkm_core::models::*;
use gkm_test_utils::schema;

#[test]
fn schema_examples() {
    schema::run(schema::gkm_core(), |case| {
        match (case.namespace.as_str(), case.definition.as_str()) {
            ("gkm-core", "Coding") => case.check::<Coding>(),
            ("gkm-core", "ConceptMapping") => case.check::<ConceptMapping>(),
            ("gkm-core", "ConceptSet") => case.check::<ConceptSet>(),
            ("gkm-core", "Extension") => case.check::<Extension>(),
            ("gkm-core", "MappableConcept") => case.check::<MappableConcept>(),
            _ => Err("unregistered schema definition".into()),
        }
    });
}

#[test]
fn spec_version_matches_schema() {
    schema::assert_release("gkm-core", gkm_core::SPEC_VERSION);
}
