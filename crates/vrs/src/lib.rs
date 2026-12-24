//! Validated models for GA4GH Variant Representation Specification 2.0.1.

pub mod dataproxy;
pub mod enderef;
pub mod identifiers;
pub mod models;
pub use identifiers::{ga4gh_digest, ga4gh_identify, ga4gh_serialize};
pub mod normalize;
pub use enderef::{deref, enref, enref_with_id};
pub use normalize::normalize;
