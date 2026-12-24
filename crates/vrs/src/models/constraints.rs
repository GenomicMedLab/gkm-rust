use super::{Location, RelativeSequenceLocation, SequenceLocation};
use regex::Regex;
use serde::{Deserialize, Deserializer, Serialize, de};
use std::{fmt, str::FromStr, sync::LazyLock};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ValidationError(&'static str);

impl fmt::Display for ValidationError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(self.0)
    }
}

impl std::error::Error for ValidationError {}

macro_rules! scalar {
    ($(#[$doc:meta])* $name:ident, $pattern:literal) => {
        $(#[$doc])*
        #[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize)]
        #[serde(transparent)]
        pub struct $name(String);

        impl $name {
            pub fn as_str(&self) -> &str {
                &self.0
            }
        }

        impl FromStr for $name {
            type Err = ValidationError;

            fn from_str(value: &str) -> Result<Self, Self::Err> {
                static PATTERN: LazyLock<Regex> =
                    LazyLock::new(|| Regex::new($pattern).expect("valid schema pattern"));
                PATTERN.is_match(value)
                    .then(|| Self(value.to_owned()))
                    .ok_or(ValidationError(concat!("invalid ", stringify!($name))))
            }
        }

        impl<'de> Deserialize<'de> for $name {
            fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
                String::deserialize(deserializer)?.parse().map_err(de::Error::custom)
            }
        }
    };
}

scalar!(
    /// A VRS digest string.
    Digest,
    r"^[0-9A-Za-z_-]{32}$"
);
scalar!(
    /// A refget accession matching the checked-in schema pattern.
    RefgetAccession,
    r"^SQ.[0-9A-Za-z_-]{32}$"
);
scalar!(
    /// A string matching the schema's unanchored residue pattern.
    Residue,
    r"[A-Z*\-]"
);
scalar!(
    /// A sequence string in the VRS residue alphabet.
    SequenceString,
    r"^[A-Z*\-]*$"
);

/// An ordered collection with at least two elements.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[serde(transparent)]
pub struct AtLeastTwo<T>(Vec<T>);

impl<T> AtLeastTwo<T> {
    pub fn as_slice(&self) -> &[T] {
        &self.0
    }

    pub(crate) fn as_mut_slice(&mut self) -> &mut [T] {
        &mut self.0
    }

    pub fn into_vec(self) -> Vec<T> {
        self.0
    }
}

impl<T> TryFrom<Vec<T>> for AtLeastTwo<T> {
    type Error = ValidationError;

    fn try_from(values: Vec<T>) -> Result<Self, Self::Error> {
        if values.len() < 2 {
            return Err(ValidationError("expected at least two elements"));
        }
        Ok(Self(values))
    }
}

impl<'de, T: Deserialize<'de>> Deserialize<'de> for AtLeastTwo<T> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        Self::try_from(Vec::deserialize(deserializer)?).map_err(de::Error::custom)
    }
}

/// An adjacency endpoint. A sequence location can specify at most one boundary.
///
/// The schema's negated `required` also excludes string references because
/// `required` applies only to objects.
#[derive(Clone, Debug, PartialEq, Serialize)]
#[serde(transparent)]
pub struct AdjoinedLocation(Location);

impl AdjoinedLocation {
    pub(crate) fn relative_mut(&mut self) -> Option<&mut RelativeSequenceLocation> {
        match &mut self.0 {
            Location::RelativeSequenceLocation(loc) => Some(loc),
            Location::SequenceLocation(_) => None,
        }
    }

    pub fn as_location(&self) -> &Location {
        &self.0
    }
}

impl TryFrom<Location> for AdjoinedLocation {
    type Error = ValidationError;

    fn try_from(location: Location) -> Result<Self, Self::Error> {
        if let Location::SequenceLocation(sequence) = &location
            && sequence.start.is_some()
            && sequence.end.is_some()
        {
            return Err(ValidationError(
                "adjacency endpoint cannot have both start and end",
            ));
        }
        Ok(Self(location))
    }
}

impl From<RelativeSequenceLocation> for AdjoinedLocation {
    fn from(location: RelativeSequenceLocation) -> Self {
        Self(Location::RelativeSequenceLocation(Box::new(location)))
    }
}

impl TryFrom<SequenceLocation> for AdjoinedLocation {
    type Error = ValidationError;

    fn try_from(location: SequenceLocation) -> Result<Self, Self::Error> {
        Self::try_from(Location::SequenceLocation(Box::new(location)))
    }
}

impl<'de> Deserialize<'de> for AdjoinedLocation {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        Self::try_from(Location::deserialize(deserializer)?).map_err(de::Error::custom)
    }
}
