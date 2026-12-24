//! GA4GH VRS 2 computed identifiers.
use crate::models::*;
pub use gkm_core::identifiers::{
    Ga4ghIdentifiable, Ga4ghValue, ga4gh_digest, ga4gh_identify, ga4gh_serialize,
};
use serde_json::{Value, json};

// Each definition names only inherent fields. Using typed field access keeps
// annotations out of the serialization and makes model refactors compile-checked.
macro_rules! model {
    ($name:ident $(, $prefix:literal)?; $obj:ident => {$($fields:tt)*}) => {
        impl Ga4ghValue for $name {
            fn inherent(&self) -> Value {
                let $obj = self;
                json!({"type": stringify!($name), $($fields)*})
            }
        }
        $(impl Ga4ghIdentifiable for $name {
            fn prefix(&self) -> &'static str { $prefix }
        })?
    }
}

model!(LengthExpression; x => {"length": x.length});
model!(LiteralSequenceExpression; x => {"sequence": x.sequence});
model!(ReferenceLengthExpression; x => {
    "length": x.length, "repeatSubunitLength": x.repeat_subunit_length
});
model!(SequenceReference; x => {"refgetAccession": x.refget_accession});
model!(SequenceOffsetLocation; x => {
    "anchor": x.anchor, "anchorOrientation": x.anchor_orientation,
    "offsetStart": x.offset_start, "offsetEnd": x.offset_end,
    "sequenceReference": x.sequence_reference.inherent()
});
model!(TraversalBlock; x => {
    "component": x.component.as_deref().map(ga4gh_digest),
    "orientation": x.orientation
});
model!(SequenceLocation, "SL"; x => {
    "start": x.start, "end": x.end,
    "sequenceReference": x.sequence_reference.as_ref().map(Ga4ghValue::inherent)
});
model!(RelativeSequenceLocation, "RSL"; x => {
    "baseSequenceLocation": x.base_sequence_location.inherent(),
    "mappedSequenceLocation": x.mapped_sequence_location.inherent()
});
model!(Allele, "VA"; x => {
    "location": x.location.inherent(), "state": x.state.inherent()
});
model!(RelativeAllele, "RA"; x => {
    "baseState": x.base_state.inherent(), "mappedState": x.mapped_state.inherent(),
    "relativeLocation": x.relative_location.inherent()
});
model!(CopyNumberCount, "CN"; x => {
    "location": x.location.inherent(), "copies": x.copies
});
model!(CopyNumberChange, "CX"; x => {
    "location": x.location.inherent(), "copyChange": x.copy_change
});
model!(Terminus, "TM"; x => {"location": x.location.inherent()});
model!(Adjacency, "AJ"; x => {
    "adjoinedSequences": x.adjoined_sequences.each_ref().map(|a| ga4gh_digest(a.as_location())),
    "linker": x.linker.as_ref().map(Ga4ghValue::inherent)
});
model!(DerivativeMolecule, "DM"; x => {
    "components": x.components.as_slice().iter().map(Ga4ghValue::inherent).collect::<Vec<_>>()
});
model!(CisPhasedBlock, "CPB"; x => {"members": sorted_members(x)});

pub(crate) fn member_key(member: &AlleleOrIri) -> String {
    match member {
        AlleleOrIri::Allele(a) => ga4gh_digest(a.as_ref()),
        AlleleOrIri::IriReference(iri) => reference(iri).to_owned(),
    }
}

fn sorted_members(block: &CisPhasedBlock) -> Vec<String> {
    let mut members: Vec<_> = block.members.as_slice().iter().map(member_key).collect();
    members.sort_unstable();
    members
}

pub(crate) fn reference(iri: &IriReference) -> &str {
    let s = iri.as_str();
    if let Some((prefix, digest)) = s.strip_prefix("ga4gh:").and_then(|id| id.split_once('.'))
        && !prefix.is_empty()
        && digest.parse::<Digest>().is_ok()
    {
        return digest;
    }
    s
}

// In a reference field, digest identifiable children and inline value objects.
macro_rules! reference_union {
    ($name:ident; digest [$($id:ident),*], inline [$($value:ident),*]) => {
        impl Ga4ghValue for $name {
            fn inherent(&self) -> Value {
                match self {
                    $(Self::$id(x) => Value::String(ga4gh_digest(x.as_ref())),)*
                    $(Self::$value(x) => x.inherent(),)*
                    Self::IriReference(iri) => Value::String(reference(iri).to_owned()),
                }
            }
        }
    }
}
reference_union!(SequenceLocationOrIri; digest [SequenceLocation], inline []);
reference_union!(RelativeSequenceLocationOrIri; digest [RelativeSequenceLocation], inline []);
reference_union!(LocationOrIri; digest [SequenceLocation, RelativeSequenceLocation], inline []);
reference_union!(SequenceOffsetLocationOrIri; digest [], inline [SequenceOffsetLocation]);
reference_union!(SequenceReferenceOrIri; digest [], inline [SequenceReference]);
reference_union!(DerivativeComponent; digest [Allele, CisPhasedBlock, Terminus], inline [TraversalBlock]);

impl Ga4ghValue for SequenceExpression {
    fn inherent(&self) -> Value {
        match self {
            Self::LengthExpression(x) => x.inherent(),
            Self::LiteralSequenceExpression(x) => x.inherent(),
            Self::ReferenceLengthExpression(x) => x.inherent(),
        }
    }
}

macro_rules! identifiable_union {
    ($name:ident, $($variant:ident),+) => {
        impl Ga4ghValue for $name {
            fn inherent(&self) -> Value {
                match self { $(Self::$variant(x) => x.inherent(),)+ }
            }
        }
        impl Ga4ghIdentifiable for $name {
            fn prefix(&self) -> &'static str {
                match self { $(Self::$variant(x) => x.prefix(),)+ }
            }
        }
    }
}
identifiable_union!(Location, SequenceLocation, RelativeSequenceLocation);
identifiable_union!(SystemicVariation, CopyNumberChange, CopyNumberCount);
identifiable_union!(
    MolecularVariation,
    Adjacency,
    Allele,
    CisPhasedBlock,
    DerivativeMolecule,
    RelativeAllele,
    Terminus
);
identifiable_union!(
    Variation,
    Adjacency,
    Allele,
    CisPhasedBlock,
    CopyNumberChange,
    CopyNumberCount,
    DerivativeMolecule,
    RelativeAllele,
    Terminus
);
