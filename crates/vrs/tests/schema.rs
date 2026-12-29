use gkm_test_utils::schema;
use vrs::models::*;

#[test]
fn schema_examples() {
    schema::run(schema::vrs(), |case| {
        match (case.namespace.as_str(), case.definition.as_str()) {
            ("vrs", "Adjacency") => case.check::<Adjacency>(),
            ("vrs", "Allele") => case.check::<Allele>(),
            ("vrs", "CisPhasedBlock") => case.check::<CisPhasedBlock>(),
            ("vrs", "CopyNumberChange") => case.check::<CopyNumberChange>(),
            ("vrs", "CopyNumberCount") => case.check::<CopyNumberCount>(),
            ("vrs", "DerivativeMolecule") => case.check::<DerivativeMolecule>(),
            ("vrs", "Extension") => case.check::<gkm_core::models::Extension>(),
            ("vrs", "LengthExpression") => case.check::<LengthExpression>(),
            ("vrs", "LiteralSequenceExpression") => case.check::<LiteralSequenceExpression>(),
            ("vrs", "ReferenceLengthExpression") => case.check::<ReferenceLengthExpression>(),
            ("vrs", "RelativeAllele") => case.check::<RelativeAllele>(),
            ("vrs", "RelativeSequenceLocation") => case.check::<RelativeSequenceLocation>(),
            ("vrs", "SequenceLocation") => case.check::<SequenceLocation>(),
            ("vrs", "SequenceOffsetLocation") => case.check::<SequenceOffsetLocation>(),
            ("vrs", "SequenceReference") => case.check::<SequenceReference>(),
            ("vrs", "Terminus") => case.check::<Terminus>(),
            ("vrs", "TraversalBlock") => case.check::<TraversalBlock>(),
            _ => Err("unregistered schema definition".into()),
        }
    });
}

#[test]
fn spec_version_matches_schema() {
    schema::assert_release("vrs", vrs::SPEC_VERSION);
}
