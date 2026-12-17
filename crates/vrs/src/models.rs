//! VRS objects, scalar constraints, and unions with Serde support.

mod constraints;
pub use constraints::{
    AdjoinedLocation, AtLeastTwo, Digest, RefgetAccession, Residue, SequenceString, ValidationError,
};

pub use gkm_core::models::{Extension, IriReference};
use serde::de::{self, MapAccess, Visitor, value::MapAccessDeserializer};
use serde::{Deserialize, Deserializer, Serialize};
use std::{fmt, marker::PhantomData};

fn deserialize_object<'de, D, T>(deserializer: D) -> Result<T, D::Error>
where
    D: Deserializer<'de>,
    T: Deserialize<'de>,
{
    struct ObjectVisitor<T>(PhantomData<T>);
    impl<'de, T: Deserialize<'de>> Visitor<'de> for ObjectVisitor<T> {
        type Value = T;

        fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
            formatter.write_str("a VRS object")
        }

        fn visit_map<M: MapAccess<'de>>(self, map: M) -> Result<T, M::Error> {
            T::deserialize(MapAccessDeserializer::new(map))
        }
    }
    deserializer.deserialize_map(ObjectVisitor(PhantomData))
}

fn present<'de, D: Deserializer<'de>, T: Deserialize<'de>>(
    deserializer: D,
) -> Result<Option<T>, D::Error> {
    T::deserialize(deserializer).map(Some)
}

// Declare object fields once for both the public type and its strict wire representation.
macro_rules! object {
    (
        $name:ident, $rename:literal $(, $tag:literal)?;
        required { $($(#[$req_meta:meta])* $required:ident: $req_type:ty),* $(,)? }
        optional { $($(#[$opt_meta:meta])* $optional:ident: $opt_type:ty),* $(,)? }
    ) => {
        #[derive(Clone, Debug, PartialEq, Serialize)]
        #[serde(rename_all = $rename)]
        $(#[serde(tag = $tag)])?
        pub struct $name {
            $($(#[$req_meta])* pub $required: $req_type,)*
            $($(#[$opt_meta])* #[serde(skip_serializing_if = "Option::is_none")]
            pub $optional: Option<$opt_type>,)*
        }

        impl<'de> Deserialize<'de> for $name {
            fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
                #[derive(Deserialize)]
                #[serde(rename_all = $rename, deny_unknown_fields)]
                struct Fields {
                    $(#[serde(rename = $tag)] kind: String,)?
                    $($(#[$req_meta])* $required: $req_type,)*
                    $($(#[$opt_meta])* #[serde(default, deserialize_with = "present")]
                    $optional: Option<$opt_type>,)*
                }

                let fields: Fields = deserialize_object(deserializer)?;
                $(if fields.kind != stringify!($name) {
                    return Err(de::Error::invalid_value(
                        de::Unexpected::Str(&fields.kind),
                        &concat!("the ", $tag, " tag to be ", stringify!($name)),
                    ));
                })?
                Ok(Self {
                    $($required: fields.$required,)*
                    $($optional: fields.$optional,)*
                })
            }
        }
    };
}

object!(Adjacency, "camelCase", "type";
    required {
        adjoined_sequences: [AdjoinedLocation; 2],
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
        linker: SequenceExpression,
        homology: bool,
    }
);

object!(Allele, "camelCase", "type";
    required {
        location: SequenceLocationOrIri,
        state: SequenceExpression,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
    }
);

object!(CisPhasedBlock, "camelCase", "type";
    required {
        members: AtLeastTwo<AlleleOrIri>,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
        sequence_reference: SequenceReference,
    }
);

object!(CopyNumberChange, "camelCase", "type";
    required {
        location: SequenceLocationOrIri,
        copy_change: CopyChange,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
    }
);

object!(CopyNumberCount, "camelCase", "type";
    required {
        location: SequenceLocationOrIri,
        copies: IntegerOrRange,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
    }
);

object!(DerivativeMolecule, "camelCase", "type";
    required {
        components: AtLeastTwo<DerivativeComponent>,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
        circular: bool,
    }
);

object!(Expression, "snake_case";
    required {
        syntax: ExpressionSyntax,
        value: String,
    }
    optional {
        id: String,
        extensions: Vec<Extension>,
        syntax_version: String,
    }
);

object!(LengthExpression, "camelCase", "type";
    required {
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        length: IntegerOrRange,
    }
);

object!(LiteralSequenceExpression, "camelCase", "type";
    required {
        sequence: SequenceString,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
    }
);

object!(ReferenceLengthExpression, "camelCase", "type";
    required {
        length: IntegerOrRange,
        repeat_subunit_length: i64,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        sequence: SequenceString,
    }
);

object!(RelativeAllele, "camelCase", "type";
    required {
        mapped_state: SequenceExpression,
        base_state: SequenceExpression,
        relative_location: RelativeSequenceLocationOrIri,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
    }
);

object!(RelativeSequenceLocation, "camelCase", "type";
    required {
        base_sequence_location: SequenceLocationOrIri,
        mapped_sequence_location: SequenceOffsetLocationOrIri,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
    }
);

object!(SequenceLocation, "camelCase", "type";
    required {
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        sequence_reference: SequenceReferenceOrIri,
        start: IntegerOrRange,
        end: IntegerOrRange,
        sequence: SequenceString,
    }
);

object!(SequenceOffsetLocation, "camelCase", "type";
    required {
        sequence_reference: SequenceReferenceOrIri,
        anchor: i64,
        anchor_orientation: AnchorOrientation,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        offset_start: IntegerOrRange,
        offset_end: IntegerOrRange,
    }
);

object!(SequenceReference, "camelCase", "type";
    required {
        refget_accession: RefgetAccession,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        residue_alphabet: ResidueAlphabet,
        sequence: SequenceString,
        molecule_type: MoleculeType,
        circular: bool,
    }
);

object!(Terminus, "camelCase", "type";
    required {
        location: LocationOrIri,
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        digest: Digest,
        expressions: Vec<Expression>,
    }
);

object!(TraversalBlock, "camelCase", "type";
    required {
    }
    optional {
        id: String,
        name: String,
        description: String,
        aliases: Vec<String>,
        extensions: Vec<Extension>,
        component: Box<Adjacency>,
        orientation: TraversalOrientation,
    }
);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum CopyChange {
    #[serde(rename = "complete genomic loss")]
    CompleteGenomicLoss,
    #[serde(rename = "high-level loss")]
    HighLevelLoss,
    #[serde(rename = "low-level loss")]
    LowLevelLoss,
    #[serde(rename = "loss")]
    Loss,
    #[serde(rename = "regional base ploidy")]
    RegionalBasePloidy,
    #[serde(rename = "gain")]
    Gain,
    #[serde(rename = "low-level gain")]
    LowLevelGain,
    #[serde(rename = "high-level gain")]
    HighLevelGain,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ExpressionSyntax {
    #[serde(rename = "hgvs.c")]
    HgvsC,
    #[serde(rename = "hgvs.p")]
    HgvsP,
    #[serde(rename = "hgvs.g")]
    HgvsG,
    #[serde(rename = "hgvs.m")]
    HgvsM,
    #[serde(rename = "hgvs.n")]
    HgvsN,
    #[serde(rename = "hgvs.r")]
    HgvsR,
    #[serde(rename = "iscn")]
    Iscn,
    #[serde(rename = "gnomad")]
    Gnomad,
    #[serde(rename = "spdi")]
    Spdi,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum AnchorOrientation {
    #[serde(rename = "left")]
    Left,
    #[serde(rename = "right")]
    Right,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum ResidueAlphabet {
    #[serde(rename = "aa")]
    Aa,
    #[serde(rename = "na")]
    Na,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum MoleculeType {
    #[serde(rename = "genomic")]
    Genomic,
    #[serde(rename = "RNA")]
    RNA,
    #[serde(rename = "mRNA")]
    MRNA,
    #[serde(rename = "protein")]
    Protein,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum TraversalOrientation {
    #[serde(rename = "forward")]
    Forward,
    #[serde(rename = "reverse_complement")]
    ReverseComplement,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum AlleleOrIri {
    Allele(Box<Allele>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum DerivativeComponent {
    Allele(Box<Allele>),
    CisPhasedBlock(Box<CisPhasedBlock>),
    Terminus(Box<Terminus>),
    TraversalBlock(Box<TraversalBlock>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Location {
    RelativeSequenceLocation(Box<RelativeSequenceLocation>),
    SequenceLocation(Box<SequenceLocation>),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum LocationOrIri {
    RelativeSequenceLocation(Box<RelativeSequenceLocation>),
    SequenceLocation(Box<SequenceLocation>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum MolecularVariation {
    Adjacency(Box<Adjacency>),
    Allele(Box<Allele>),
    CisPhasedBlock(Box<CisPhasedBlock>),
    DerivativeMolecule(Box<DerivativeMolecule>),
    RelativeAllele(Box<RelativeAllele>),
    Terminus(Box<Terminus>),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum RelativeSequenceLocationOrIri {
    RelativeSequenceLocation(Box<RelativeSequenceLocation>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SequenceExpression {
    LengthExpression(Box<LengthExpression>),
    LiteralSequenceExpression(Box<LiteralSequenceExpression>),
    ReferenceLengthExpression(Box<ReferenceLengthExpression>),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SequenceLocationOrIri {
    SequenceLocation(Box<SequenceLocation>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SequenceOffsetLocationOrIri {
    SequenceOffsetLocation(Box<SequenceOffsetLocation>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SequenceReferenceOrIri {
    SequenceReference(Box<SequenceReference>),
    IriReference(IriReference),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum SystemicVariation {
    CopyNumberChange(Box<CopyNumberChange>),
    CopyNumberCount(Box<CopyNumberCount>),
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Variation {
    Adjacency(Box<Adjacency>),
    Allele(Box<Allele>),
    CisPhasedBlock(Box<CisPhasedBlock>),
    CopyNumberChange(Box<CopyNumberChange>),
    CopyNumberCount(Box<CopyNumberCount>),
    DerivativeMolecule(Box<DerivativeMolecule>),
    RelativeAllele(Box<RelativeAllele>),
    Terminus(Box<Terminus>),
}

/// The two bounds of a VRS range. Either bound may be open.
pub type Range = [Option<i64>; 2];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum IntegerOrRange {
    Integer(i64),
    Range(Range),
}
