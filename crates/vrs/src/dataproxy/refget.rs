//! Data proxy backed by a gtars refget sequence store.

use std::sync::{Arc, Mutex};

use gtars_refget::{digest::SequenceMetadata, store::ReadonlyRefgetStore};

use super::{DataProxy, DataProxyError};

const GA4GH_PREFIX: &str = "ga4gh:SQ.";

fn bare_digest(digest: &str) -> &str {
    digest.strip_prefix("SQ.").unwrap_or(digest)
}

struct Window {
    digest: String,
    start: usize,
    bases: String,
}

struct WindowCache {
    size: usize,
    window: Mutex<Option<Window>>,
}

/// A synchronous data proxy over an open gtars refget store.
///
/// Accepts GA4GH sequence IDs, digests recognized by the store, and registered
/// `namespace:alias` identifiers. The `ga4gh:SQ.` prefix is reserved for
/// canonical sequence digests.
#[derive(Clone)]
pub struct RefgetDataProxy {
    store: Arc<ReadonlyRefgetStore>,
    cache: Option<Arc<WindowCache>>,
}

impl RefgetDataProxy {
    /// Wraps an existing read-only store or shares one through an `Arc`.
    ///
    /// Call `RefgetStore::into_readonly()` on an open store to obtain the
    /// read-only handle. Keep its sequence metadata available for lookups.
    pub fn new(store: impl Into<Arc<ReadonlyRefgetStore>>) -> Self {
        Self {
            store: store.into(),
            cache: None,
        }
    }

    /// Cache one forward window of decoded bases, shared by clones.
    /// A miss starts a new window at the requested position. Larger reads
    /// bypass the cache. Zero disables caching, the default.
    pub fn with_window_cache(mut self, bases: usize) -> Self {
        self.cache = (bases > 0).then(|| {
            Arc::new(WindowCache {
                size: bases,
                window: Mutex::new(None),
            })
        });
        self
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

        let digest = metadata.sha512t24u;
        let fetch = |end| {
            self.store
                .get_substring(&digest, from, end)
                .map_err(|error| DataProxyError::Backend {
                    source: error.into_boxed_dyn_error(),
                })
        };
        let len = to - from;
        let Some(cache) = self.cache.as_ref().filter(|cache| len <= cache.size) else {
            return fetch(to);
        };
        {
            let guard = cache.window.lock().unwrap_or_else(|err| err.into_inner());
            if let Some(window) = guard.as_ref()
                && window.digest == digest
                && from >= window.start
                && let Some(hit) = window.bases.get(from - window.start..to - window.start)
            {
                return Ok(hit.to_owned());
            }
        }

        // Keep storage reads outside the lock so other readers can still hit.
        let bases = fetch(from.saturating_add(cache.size).min(metadata.length))?;
        let result = bases[..len].to_owned();
        *cache.window.lock().unwrap_or_else(|err| err.into_inner()) = Some(Window {
            digest,
            start: from,
            bases,
        });
        Ok(result)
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

#[cfg(test)]
mod tests {
    use super::*;
    use gtars_refget::{digest::types::digest_sequence, store::RefgetStore};

    #[test]
    fn window_reuses_bases_and_tracks_sequence_and_bounds() {
        let mut store = RefgetStore::in_memory();
        for (name, bases) in [("a", b"ACGTGCTA"), ("b", b"TTTTAAAA")] {
            let record = digest_sequence(name, bases);
            let digest = record.metadata().sha512t24u.clone();
            store.add_sequence_record(record, false).unwrap();
            store
                .add_sequence_alias("test", name, bare_digest(&digest))
                .unwrap();
        }
        let proxy = RefgetDataProxy::new(store.into_readonly());
        assert!(proxy.cache.is_none());
        let proxy = proxy.with_window_cache(4);
        let cache = proxy.cache.as_ref().unwrap();
        let window = || {
            let guard = cache.window.lock().unwrap();
            let w = guard.as_ref().unwrap();
            (w.start, w.bases.clone())
        };
        let read = |id, start, end| proxy.get_sequence(id, Some(start), Some(end)).unwrap();
        assert_eq!(read("test:a", 1, 2), "C");
        assert_eq!(window(), (1, "CGTG".into()));
        let id = proxy
            .get_aliases("test:a")
            .unwrap()
            .into_iter()
            .find(|id| id.starts_with(GA4GH_PREFIX))
            .unwrap();
        assert_eq!(
            proxy.clone().get_sequence(&id, Some(3), Some(5)).unwrap(),
            "TG"
        );
        assert_eq!(read("test:a", 0, 8), "ACGTGCTA");
        assert_eq!(window(), (1, "CGTG".into()));
        assert_eq!(read("test:a", 4, 6), "GC");
        assert_eq!(window(), (4, "GCTA".into()));
        assert_eq!(read("test:b", 6, 8), "AA");
        assert_eq!(window(), (6, "AA".into()));
        assert_eq!(read("test:b", 2, 5), "TTA");
        assert!(proxy.clone().with_window_cache(0).cache.is_none());
    }
}
