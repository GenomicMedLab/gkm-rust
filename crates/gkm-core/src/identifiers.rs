//! Computed GA4GH identifiers, independent of the model's wire serialization.
use base64::{Engine, engine::general_purpose::URL_SAFE_NO_PAD};
use serde_json::Value;
use sha2::{Digest, Sha512};

/// Project a value onto its inherent fields, including absent fields as null.
/// Nested identifiable objects contribute their digest.
pub trait Ga4ghValue {
    fn inherent(&self) -> Value;
}

/// Only objects with a GA4GH type prefix can be identified.
pub trait Ga4ghIdentifiable: Ga4ghValue {
    fn prefix(&self) -> &'static str;
}

/// Canonical UTF-8 JSON for GKS values with integer numbers and ASCII field names.
pub fn ga4gh_serialize(object: &(impl Ga4ghValue + ?Sized)) -> Vec<u8> {
    let mut value = object.inherent();
    value.sort_all_objects();
    serde_json::to_vec(&value).expect("JSON values are serializable")
}

/// SHA-512 truncated to 24 bytes and encoded as unpadded URL-safe Base64.
pub fn sha512t24u(data: &[u8]) -> String {
    URL_SAFE_NO_PAD.encode(&Sha512::digest(data)[..24])
}

/// Compute from the current fields without trusting a stored digest.
pub fn ga4gh_digest(object: &(impl Ga4ghIdentifiable + ?Sized)) -> String {
    sha512t24u(&ga4gh_serialize(object))
}

/// Compute a CURIE without modifying the object.
pub fn ga4gh_identify(object: &(impl Ga4ghIdentifiable + ?Sized)) -> String {
    format!("ga4gh:{}.{}", object.prefix(), ga4gh_digest(object))
}
