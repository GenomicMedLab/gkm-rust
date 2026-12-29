//! GKS Core objects and scalar types with schema-aware Serde implementations.

mod scalars;

pub use scalars::{Code, Date, DateTime, IriReference};

use serde::de::{self, MapAccess, Visitor, value::MapAccessDeserializer};
use serde::{Deserialize, Deserializer, Serialize};
use serde_json::Value;
use std::fmt;
use std::marker::PhantomData;

/// A violation of a model or scalar constraint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ValidationError(&'static str);

impl fmt::Display for ValidationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.0)
    }
}

impl std::error::Error for ValidationError {}

fn deserialize_object<'de, D, T>(deserializer: D) -> Result<T, D::Error>
where
    D: Deserializer<'de>,
    T: Deserialize<'de>,
{
    struct ObjectVisitor<T>(PhantomData<T>);

    impl<'de, T: Deserialize<'de>> Visitor<'de> for ObjectVisitor<T> {
        type Value = T;

        fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
            formatter.write_str("a GKS Core object")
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

// Define wire fields once so serialization and deserialization use the same names.
macro_rules! object {
    (
        $(#[$meta:meta])* $name:ident, $wire:ident, $convert:expr;
        needed { $($required_vis:vis $required:ident: $required_type:ty),* $(,)? }
        optional { $($optional_vis:vis $optional:ident: $optional_type:ty),* $(,)? }
    ) => {
        $(#[$meta])*
        #[derive(Clone, Debug, PartialEq, Serialize)]
        #[serde(rename_all = "camelCase")]
        pub struct $name {
            $($required_vis $required: $required_type,)*
            $(#[serde(skip_serializing_if = "Option::is_none")]
            $optional_vis $optional: Option<$optional_type>,)*
        }

        #[derive(Deserialize)]
        #[serde(rename_all = "camelCase", deny_unknown_fields)]
        struct $wire {
            $($required: $required_type,)*
            $(#[serde(default, deserialize_with = "present")]
            $optional: Option<$optional_type>,)*
        }

        impl<'de> Deserialize<'de> for $name {
            fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
                let wire: $wire = deserialize_object(deserializer)?;
                let convert = $convert;
                convert(wire).map_err(de::Error::custom)
            }
        }
    };
}

macro_rules! plain_object {
    ($name:ident, $wire:ident;
     needed { $($required:ident: $required_type:ty),* $(,)? }
     optional { $($optional:ident: $optional_type:ty),* $(,)? }) => {
        object!(
            $name, $wire, |wire: $wire| -> Result<$name, ValidationError> {
                Ok($name {
                    $($required: wire.$required,)*
                    $($optional: wire.$optional,)*
                })
            };
            needed { $(pub $required: $required_type),* }
            optional { $(pub $optional: $optional_type),* }
        );
    };
}

plain_object!(
    Coding, CodingFields;
    needed { code: Code, system: String }
    optional {
        id: String, extensions: Vec<Extension>, name: String,
        system_version: String, iris: Vec<IriReference>,
    }
);

plain_object!(
    ConceptMapping, ConceptMappingFields;
    needed { coding: Coding, relation: MappingRelation }
    optional { id: String, extensions: Vec<Extension> }
);

plain_object!(
    Extension, ExtensionFields;
    needed { name: String, value: Value }
    optional { id: String, extensions: Vec<Extension>, description: String }
);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum MappingRelation {
    CloseMatch,
    ExactMatch,
    BroadMatch,
    NarrowMatch,
    RelatedMatch,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "UPPERCASE")]
pub enum MembershipOperator {
    And,
    Or,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
enum MappableConceptType {
    MappableConcept,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
enum ConceptSetType {
    ConceptSet,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
#[expect(
    clippy::large_enum_variant,
    reason = "Boxing MappableConcept would change the public constructor"
)]
pub enum ConceptMember {
    IriReference(IriReference),
    ConceptSet(ConceptSet),
    MappableConcept(MappableConcept),
}

object!(
    ConceptSet, ConceptSetFields, |wire: ConceptSetFields| {
        let mut set = ConceptSet::new(wire.membership_operator, wire.concepts)?;
        set.id = wire.id;
        set.concept_set_type = wire.concept_set_type;
        set.extensions = wire.extensions;
        set.r#type = wire.r#type;
        Ok::<_, ValidationError>(set)
    };
    needed { pub membership_operator: MembershipOperator, concepts: Vec<ConceptMember> }
    optional { pub id: String, pub extensions: Vec<Extension>, r#type: ConceptSetType, pub concept_set_type: String }
);

impl ConceptSet {
    pub fn new(
        membership_operator: MembershipOperator,
        concepts: Vec<ConceptMember>,
    ) -> Result<Self, ValidationError> {
        if concepts.len() < 2 {
            return Err(ValidationError(
                "concepts must contain at least two members",
            ));
        }
        Ok(Self {
            membership_operator,
            concepts,
            id: None,
            extensions: None,
            concept_set_type: None,
            r#type: Some(ConceptSetType::ConceptSet),
        })
    }

    pub fn concepts(&self) -> &[ConceptMember] {
        &self.concepts
    }
}

object!(
    MappableConcept, MappableConceptFields, |wire: MappableConceptFields| {
        let mut concept = MappableConcept::new(wire.name, wire.primary_coding)?;
        concept.id = wire.id;
        concept.r#type = wire.r#type;
        concept.aliases = wire.aliases;
        concept.description = wire.description;
        concept.extensions = wire.extensions;
        concept.concept_type = wire.concept_type;
        concept.mappings = wire.mappings;
        Ok::<_, ValidationError>(concept)
    };
    needed {}
    optional {
        pub id: String, pub extensions: Vec<Extension>, pub concept_type: String,
        r#type: MappableConceptType, pub aliases: Vec<String>, pub description: String,
        name: String, primary_coding: Coding, pub mappings: Vec<ConceptMapping>,
    }
);

impl MappableConcept {
    pub fn new(
        name: Option<String>,
        primary_coding: Option<Coding>,
    ) -> Result<Self, ValidationError> {
        if name.is_none() && primary_coding.is_none() {
            return Err(ValidationError("name or primaryCoding is required"));
        }
        Ok(Self {
            id: None,
            extensions: None,
            concept_type: None,
            r#type: None,
            aliases: None,
            description: None,
            name,
            primary_coding,
            mappings: None,
        })
    }

    pub fn name(&self) -> Option<&str> {
        self.name.as_deref()
    }

    pub fn primary_coding(&self) -> Option<&Coding> {
        self.primary_coding.as_ref()
    }
}
