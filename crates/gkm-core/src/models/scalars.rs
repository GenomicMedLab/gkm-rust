use super::ValidationError;
use chrono::NaiveDate;
use iri_string::types::IriReferenceStr;
use serde::{Deserialize, Deserializer, Serialize, de};
use std::str::FromStr;

macro_rules! scalar {
    ($(#[$meta:meta])* $name:ident, $validate:ident, $error:literal) => {
        $(#[$meta])*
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
                $validate(value)
                    .then(|| Self(value.to_owned()))
                    .ok_or(ValidationError($error))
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
    /// A nonempty code with single ASCII spaces between words.
    Code,
    valid_code,
    "invalid code whitespace"
);
scalar!(
    /// An absolute or relative IRI reference.
    IriReference,
    valid_iri,
    "invalid IRI reference"
);
scalar!(
    /// A calendar date in YYYY-MM-DD form.
    Date,
    valid_date,
    "invalid calendar date"
);
scalar!(
    /// An RFC 3339 date-time with its original offset and spelling.
    DateTime,
    valid_datetime,
    "invalid RFC 3339 date-time"
);

fn valid_code(value: &str) -> bool {
    value
        .split(' ')
        .all(|word| !word.is_empty() && !word.chars().any(char::is_whitespace))
}

fn valid_iri(value: &str) -> bool {
    IriReferenceStr::new(value).is_ok()
}

fn valid_date(value: &str) -> bool {
    let bytes = value.as_bytes();
    bytes.len() == 10
        && bytes.iter().enumerate().all(|(index, byte)| match index {
            4 | 7 => *byte == b'-',
            _ => byte.is_ascii_digit(),
        })
        && NaiveDate::parse_from_str(value, "%Y-%m-%d").is_ok()
}

fn valid_datetime(value: &str) -> bool {
    let bytes = value.as_bytes();
    matches!(bytes.get(10), Some(b'T' | b't'))
        && chrono::DateTime::parse_from_rfc3339(value).is_ok()
}
