//! Convert between inline VRS objects and GA4GH references.
//! Only fields whose types permit both an identifiable object and an IRI
//! are replaced. Other IRIs, annotations and list order are preserved.

use crate::{
    ga4gh_identify,
    identifiers::{Ga4ghIdentifiable, reference},
    models::*,
};
use std::{collections::HashMap, fmt};

/// Referenced objects keyed by full computed identifiers. The last copy
/// stored for an identifier wins, even if annotations differ.
pub type ObjectStore = HashMap<String, StoredObject>;

#[derive(Clone, Debug, PartialEq)]
pub enum StoredObject {
    Variation(Variation),
    Location(Location),
}

#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum EnderefError {
    InvalidIdentifier(String),
    MissingReference(String),
    IncompatibleType(String),
}

impl fmt::Display for EnderefError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidIdentifier(id) => write!(f, "invalid GA4GH identifier: {id}"),
            Self::MissingReference(id) => write!(f, "no stored object for {id}"),
            Self::IncompatibleType(id) => write!(f, "incompatible object type for reference {id}"),
        }
    }
}
impl std::error::Error for EnderefError {}

// Keep traversal internal while allowing generic callers to name the bound.
mod private {
    use super::*;
    pub enum Mode<'a> {
        Enref(Option<&'a mut ObjectStore>),
        Deref(&'a ObjectStore),
    }

    pub trait Walk {
        fn walk(&mut self, mode: &mut Mode<'_>) -> Result<(), EnderefError>;
        fn stored(&self) -> StoredObject;
    }
}
use private::{Mode, Walk};

/// A VRS model or union that can be the root of an enref/deref operation.
pub trait Referable: Ga4ghIdentifiable + Clone + Walk {}
impl<T: Ga4ghIdentifiable + Clone + Walk> Referable for T {}

/// Replace inline children on a copy, optionally storing them and the root.
pub fn enref<T: Referable>(object: &T, store: Option<&mut ObjectStore>) -> Result<T, EnderefError> {
    enref_with_id(object, store).map(|(_, result)| result)
}

/// Like [enref], also returning the freshly computed root identifier.
/// Stored id and digest annotations are neither trusted nor overwritten.
pub fn enref_with_id<T: Referable>(
    object: &T,
    store: Option<&mut ObjectStore>,
) -> Result<(String, T), EnderefError> {
    let mut result = object.clone();
    let mut mode = Mode::Enref(store);
    result.walk(&mut mode)?;
    let id = mode.record(&result);
    Ok((id, result))
}

/// Resolve GA4GH references recursively without changing the input or store.
pub fn deref<T: Referable>(object: &T, store: &ObjectStore) -> Result<T, EnderefError> {
    let mut result = object.clone();
    result.walk(&mut Mode::Deref(store))?;
    Ok(result)
}

impl Mode<'_> {
    fn record(&mut self, object: &impl Referable) -> String {
        let id = ga4gh_identify(object);
        if let Self::Enref(Some(store)) = self {
            store.insert(id.clone(), object.stored());
        }
        id
    }
}

fn lookup<'a>(
    mode: &'a Mode<'_>,
    iri: &IriReference,
) -> Result<Option<&'a StoredObject>, EnderefError> {
    let id = iri.as_str();
    if !id.starts_with("ga4gh:") {
        return Ok(None);
    }
    if reference(iri) == id {
        return Err(EnderefError::InvalidIdentifier(id.into()));
    }
    let Mode::Deref(store) = mode else {
        return Ok(None);
    };
    let stored = store
        .get(id)
        .ok_or_else(|| EnderefError::MissingReference(id.into()))?;
    let prefix = match stored {
        StoredObject::Location(x) => x.prefix(),
        StoredObject::Variation(x) => x.prefix(),
    };
    if !id.starts_with(&format!("ga4gh:{prefix}.")) {
        return Err(EnderefError::IncompatibleType(id.into()));
    }
    Ok(Some(stored))
}

// Resolve only into variants permitted by the destination field. Checking
// the variant before descending keeps traversal within the acyclic VRS graph.
macro_rules! reference_field {
    ($field:ident, $kind:ident, [$($variant:ident),+] $(, inline $inline:ident)?) => {
        impl $field {
            fn visit(&mut self, mode: &mut Mode<'_>) -> Result<(), EnderefError> {
                if let Self::IriReference(iri) = self {
                    let Some(stored) = lookup(mode, iri)? else { return Ok(()) };
                    *self = match stored {
                        $(StoredObject::$kind($kind::$variant(child)) => Self::$variant(child.clone()),)+
                        _ => return Err(EnderefError::IncompatibleType(iri.as_str().into())),
                    };
                }
                match self {
                    $(Self::$variant(child) => {
                        child.walk(mode)?;
                        if matches!(mode, Mode::Enref(_)) {
                            let id = mode.record(child.as_ref());
                            let iri = id.parse().map_err(|_| EnderefError::InvalidIdentifier(id))?;
                            *self = Self::IriReference(iri);
                        }
                    },)+
                    $(Self::$inline(block) => {
                        if let Some(component) = &mut block.component {
                            component.walk(mode)?;
                        }
                    },)?
                    Self::IriReference(_) => unreachable!("references handled above"),
                }
                Ok(())
            }
        }
    };
}
reference_field!(SequenceLocationOrIri, Location, [SequenceLocation]);
reference_field!(
    RelativeSequenceLocationOrIri,
    Location,
    [RelativeSequenceLocation]
);
reference_field!(
    LocationOrIri,
    Location,
    [SequenceLocation, RelativeSequenceLocation]
);
reference_field!(AlleleOrIri, Variation, [Allele]);
reference_field!(DerivativeComponent, Variation, [Allele, CisPhasedBlock, Terminus], inline TraversalBlock);

macro_rules! model {
    ($kind:ident, $name:ident, |$obj:ident,$mode:ident| $body:expr) => {
        impl Walk for $name {
            fn walk(&mut self, mode: &mut Mode<'_>) -> Result<(), EnderefError> {
                let ($obj, $mode) = (self, mode);
                $body
            }
            fn stored(&self) -> StoredObject {
                StoredObject::$kind($kind::$name(Box::new(self.clone())))
            }
        }
    };
}
model!(Location, SequenceLocation, |_x, _m| Ok(()));
model!(Location, RelativeSequenceLocation, |x, m| x
    .base_sequence_location
    .visit(m));
model!(Variation, RelativeAllele, |x, m| x
    .relative_location
    .visit(m));
model!(Variation, Allele, |x, m| x.location.visit(m));
model!(Variation, CopyNumberChange, |x, m| x.location.visit(m));
model!(Variation, CopyNumberCount, |x, m| x.location.visit(m));
model!(Variation, Terminus, |x, m| x.location.visit(m));
model!(Variation, CisPhasedBlock, |x, m| {
    for member in x.members.as_mut_slice() {
        member.visit(m)?;
    }
    Ok(())
});
model!(Variation, DerivativeMolecule, |x, m| {
    for component in x.components.as_mut_slice() {
        component.visit(m)?;
    }
    Ok(())
});
model!(Variation, Adjacency, |x, m| {
    for endpoint in &mut x.adjoined_sequences {
        if let Some(relative) = endpoint.relative_mut() {
            relative.walk(m)?;
        }
    }
    Ok(())
});

macro_rules! union {
    ($name:ident, $($variant:ident),+) => {
        impl Walk for $name {
            fn walk(&mut self, mode: &mut Mode<'_>) -> Result<(), EnderefError> {
                match self { $(Self::$variant(x) => x.walk(mode),)+ }
            }
            fn stored(&self) -> StoredObject {
                match self { $(Self::$variant(x) => x.stored(),)+ }
            }
        }
    }
}
union!(Location, SequenceLocation, RelativeSequenceLocation);
union!(SystemicVariation, CopyNumberChange, CopyNumberCount);
union!(
    MolecularVariation,
    Adjacency,
    Allele,
    CisPhasedBlock,
    DerivativeMolecule,
    RelativeAllele,
    Terminus
);
union!(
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
