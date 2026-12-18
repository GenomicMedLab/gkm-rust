//! Data proxy backed by a gtars refget sequence store.

use std::sync::Arc;

use gtars_refget::{digest::SequenceMetadata, store::ReadonlyRefgetStore};

use super::{DataProxy, DataProxyError};

const GA4GH_PREFIX: &str = "ga4gh:SQ.";

fn bare_digest(digest: &str) -> &str {
    digest.strip_prefix("SQ.").unwrap_or(digest)
}

/// A synchronous data proxy over an open gtars refget store.
///
/// Accepts GA4GH sequence IDs, digests recognized by the store, and registered
/// `namespace:alias` identifiers. The `ga4gh:SQ.` prefix is reserved for
/// canonical sequence digests.
#[derive(Clone)]
pub struct RefgetDataProxy {
    store: Arc<ReadonlyRefgetStore>,
}

impl RefgetDataProxy {
    /// Wraps an existing read-only store or shares one through an `Arc`.
    ///
    /// Call `RefgetStore::into_readonly()` on an open store to obtain the
    /// read-only handle. Keep its sequence metadata available for lookups.
    pub fn new(store: impl Into<Arc<ReadonlyRefgetStore>>) -> Self {
        Self {
            store: store.into(),
        }
    }

    fn resolve(&self, sequence_id: &str) -> Result<SequenceMetadata, DataProxyError> {
        let metadata = if let Some(digest) = sequence_id.strip_prefix(GA4GH_PREFIX) {
            self.store
                .get_sequence_metadata(digest)
                .filter(|metadata| bare_digest(&metadata.sha512t24u) == digest)
        } else if let Some((namespace, alias)) = sequence_id.split_once(':') {
            self.store.get_sequence_metadata_by_alias(namespace, alias)
        } else {
            self.store.get_sequence_metadata(sequence_id)
        };

        metadata.ok_or_else(|| DataProxyError::NotFound {
            sequence_id: sequence_id.to_owned(),
        })
    }
}

impl DataProxy for RefgetDataProxy {
    fn get_sequence(
        &self,
        sequence_id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        let metadata = self.resolve(sequence_id)?;
        let invalid_range = || DataProxyError::InvalidRange { start, end };
        let from = usize::try_from(start.unwrap_or(0)).map_err(|_| invalid_range())?;
        let to = match end {
            Some(end) => usize::try_from(end).map_err(|_| invalid_range())?,
            None => metadata.length,
        };

        if from > to || to > metadata.length {
            return Err(invalid_range());
        }
        if from == to {
            return Ok(String::new());
        }

        self.store
            .get_substring(&metadata.sha512t24u, from, to)
            .map_err(|error| DataProxyError::Backend {
                source: error.into_boxed_dyn_error(),
            })
    }

    fn get_length(&self, sequence_id: &str) -> Result<i64, DataProxyError> {
        i64::try_from(self.resolve(sequence_id)?.length).map_err(|error| DataProxyError::Backend {
            source: Box::new(error),
        })
    }

    fn get_aliases(&self, sequence_id: &str) -> Result<Vec<String>, DataProxyError> {
        let metadata = self.resolve(sequence_id)?;
        let digest = bare_digest(&metadata.sha512t24u);
        let mut aliases: Vec<_> = self
            .store
            .get_aliases_for_sequence(digest)
            .into_iter()
            .map(|(namespace, alias)| format!("{namespace}:{alias}"))
            .filter(|alias| !alias.starts_with(GA4GH_PREFIX))
            .collect();
        aliases.push(format!("{GA4GH_PREFIX}{digest}"));
        aliases.sort_unstable();
        aliases.dedup();
        Ok(aliases)
    }
}
