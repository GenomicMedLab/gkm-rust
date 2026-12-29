//! Validated models for GA4GH VRS.

/// Version of the VRS specification targeted by this crate.
pub const SPEC_VERSION: &str = "2.1.1";

pub mod dataproxy;
pub mod enderef;
pub mod identifiers;
pub mod models;
pub use identifiers::{ga4gh_digest, ga4gh_identify, ga4gh_serialize};
pub mod normalize;
pub use enderef::{deref, enref, enref_with_id};
pub use normalize::normalize;
