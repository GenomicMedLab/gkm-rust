//! Provider interface for sequence retrieval and identifier lookup.

#[cfg(feature = "refget")]
pub mod refget;

use crate::models::IntegerOrRange;
use std::{error::Error, fmt};

/// Synchronous access to reference sequences.
///
/// Providers must accept `ga4gh:SQ.…` identifiers. They may also support other
/// namespaces and bare accessions. A supported identifier resolves to the same
/// sequence through all three methods. Unknown identifiers return
/// [`DataProxyError::NotFound`].
pub trait DataProxy {
    /// Validate all known inter-residue bounds and return the reference length.
    fn validate_location_bounds(
        &self,
        id: &str,
        start: Option<IntegerOrRange>,
        end: Option<IntegerOrRange>,
    ) -> Result<i64, DataProxyError> {
        use IntegerOrRange::*;
        let length = self.get_length(id)?;
        let bounds = |pos| match pos {
            Some(Integer(n)) => [Some(n), Some(n)],
            Some(Range(pair)) => pair,
            None => [None, None],
        };
        let mut bad = Vec::new();
        for (name, pos) in [("start", start), ("end", end)] {
            let pair = bounds(pos);
            if pair
                .into_iter()
                .flatten()
                .any(|n| !(0..=length).contains(&n))
            {
                let show = |v: Option<i64>| v.map_or_else(|| "None".into(), |n| n.to_string());
                let text = match pos {
                    Some(Integer(n)) => n.to_string(),
                    _ => format!("[{}, {}]", show(pair[0]), show(pair[1])),
                };
                bad.push(format!("{name}={text}"));
            }
        }
        if !bad.is_empty() {
            return Err(DataProxyError::InvalidLocation(format!(
                "Location out of bounds on {id}: {} not within [0, {length}]",
                bad.join(", ")
            )));
        }
        if let (Some(a), Some(b)) = (bounds(start)[0], bounds(end)[1])
            && a > b
        {
            return Err(DataProxyError::InvalidLocation(format!(
                "Interval start must not be after end on {id}: start={a}, end={b}"
            )));
        }
        Ok(length)
    }

    /// Returns the requested sequence or subsequence.
    ///
    /// Coordinates are zero-based, half-open inter-residue positions. An
    /// omitted start defaults to zero and an omitted end defaults to the
    /// sequence length. Omit both for the whole sequence.
    ///
    /// Equal endpoints within bounds return an empty string, including when
    /// both endpoints equal the sequence length. Negative, reversed, and
    /// out-of-bounds intervals return [`DataProxyError::InvalidRange`].
    /// Providers must reject invalid intervals without clipping or wrapping.
    fn get_sequence(
        &self,
        sequence_id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError>;

    /// Returns the nonnegative length of the sequence in residues.
    fn get_length(&self, sequence_id: &str) -> Result<i64, DataProxyError>;

    /// Returns unique namespace-qualified aliases in unspecified order.
    ///
    /// The list must include the corresponding `ga4gh:SQ.…` identifier.
    fn get_aliases(&self, sequence_id: &str) -> Result<Vec<String>, DataProxyError>;
}

/// A failure while looking up or retrieving a sequence.
#[derive(Debug)]
#[non_exhaustive]
pub enum DataProxyError {
    InvalidLocation(String),
    /// The provider could not resolve the identifier.
    NotFound {
        sequence_id: String,
    },
    /// The requested endpoints do not describe a valid slice of the sequence.
    InvalidRange {
        start: Option<i64>,
        end: Option<i64>,
    },
    /// The provider failed while servicing the request.
    Backend {
        source: Box<dyn Error + Send + Sync>,
    },
}

impl fmt::Display for DataProxyError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidLocation(msg) => formatter.write_str(msg),
            Self::NotFound { sequence_id } => {
                write!(formatter, "sequence {sequence_id:?} not found")
            }
            Self::InvalidRange { start, end } => {
                write!(
                    formatter,
                    "invalid sequence range (start={start:?}, end={end:?})"
                )
            }
            Self::Backend { source } => write!(formatter, "sequence provider failed: {source}"),
        }
    }
}

impl Error for DataProxyError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Backend { source } => Some(source.as_ref()),
            Self::InvalidLocation(_) | Self::NotFound { .. } | Self::InvalidRange { .. } => None,
        }
    }
}
