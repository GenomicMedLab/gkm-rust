//! Fetch reference sequences from NCBI E-utilities and Ensembl REST.

use std::{env, fmt, sync::LazyLock, thread, time::Duration};

use regex::Regex;
use serde::Deserialize;
use url::Url;

pub const ENST_DEFAULT_SEQ_TYPE: &str = "cdna";

pub struct FetchOptions<'a> {
    pub start_i: Option<i64>,
    pub end_i: Option<i64>,
    pub seq_type: Option<&'a str>,
    pub ncbi_tool: &'a str,
    pub ncbi_email: &'a str,
    pub retry_limit: usize,
}

impl Default for FetchOptions<'_> {
    fn default() -> Self {
        Self {
            start_i: None,
            end_i: None,
            seq_type: None,
            ncbi_tool: "bioutils",
            ncbi_email: "biocommons-dev@googlegroups.com",
            retry_limit: 3,
        }
    }
}

#[derive(Debug)]
pub enum FetchError {
    UnsupportedAccession(String),
    InvalidNcbiRequest,
    HttpStatus(u16),
    Transport,
    ResponseBody(std::io::Error),
    InvalidEnsemblResponse(serde_json::Error),
    VersionMismatch {
        requested: String,
        received: Option<u64>,
    },
}

impl fmt::Display for FetchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedAccession(ac) => write!(f, "No sequence fetcher for {ac}"),
            Self::InvalidNcbiRequest => {
                f.write_str("Fetching sequence failed, invalid sequence or start or end position")
            }
            Self::HttpStatus(status) => write!(f, "Sequence service returned HTTP {status}"),
            Self::Transport => f.write_str("Could not connect to the sequence service"),
            Self::ResponseBody(error) => write!(f, "Could not read sequence response: {error}"),
            Self::InvalidEnsemblResponse(error) => {
                write!(f, "Could not decode Ensembl response: {error}")
            }
            Self::VersionMismatch {
                requested,
                received,
            } => write!(
                f,
                "Requested Ensembl version {requested}, received {received:?}"
            ),
        }
    }
}

impl std::error::Error for FetchError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::ResponseBody(error) => Some(error),
            Self::InvalidEnsemblResponse(error) => Some(error),
            _ => None,
        }
    }
}

static NCBI: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^(?:(?:AC|N[CGMPRTW])_|[A-L]\w\d|U\d)").unwrap());
static ENSEMBL: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"^ENS[TP]\d+").unwrap());
static TRANSCRIPT_VERSION: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^(ENST\d+)\.([0-9]+)$").unwrap());
static AGENT: LazyLock<ureq::Agent> = LazyLock::new(|| {
    ureq::AgentBuilder::new()
        .timeout(Duration::from_secs(60))
        .build()
});

/// Fetch a reference sequence. Supply both interbase endpoints to request a slice.
///
/// NCBI credentials and the default Ensembl transcript type are read from
/// `NCBI_API_KEY` and `ENST_DEFAULT_SEQ_TYPE`, respectively.
pub fn fetch_seq(accession: &str, options: FetchOptions<'_>) -> Result<String, FetchError> {
    fetch(
        accession,
        &options,
        env::var("NCBI_API_KEY").ok().as_deref(),
        env::var("ENST_DEFAULT_SEQ_TYPE").ok().as_deref(),
        |url, json| {
            let mut request = AGENT.get(url.as_str());
            if json {
                request = request
                    .set("Content-Type", "application/json")
                    .set("Accept", "application/json");
            }
            match request.call() {
                Ok(response) => {
                    let mut body = String::new();
                    response
                        .into_reader()
                        .read_to_string(&mut body)
                        .map_err(FetchError::ResponseBody)?;
                    Ok(body)
                }
                Err(ureq::Error::Status(status, _)) => Err(FetchError::HttpStatus(status)),
                Err(ureq::Error::Transport(_)) => Err(FetchError::Transport),
            }
        },
        |attempt| thread::sleep(Duration::from_secs(1 << attempt.min(3))),
    )
}

fn fetch(
    accession: &str,
    options: &FetchOptions<'_>,
    api_key: Option<&str>,
    default_seq_type: Option<&str>,
    mut get: impl FnMut(&Url, bool) -> Result<String, FetchError>,
    mut wait: impl FnMut(usize),
) -> Result<String, FetchError> {
    let interval = options.start_i.zip(options.end_i);
    if NCBI.is_match(accession) {
        let mut url =
            Url::parse("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi").unwrap();
        let database = if accession.as_bytes().get(1) == Some(&b'P') {
            "protein"
        } else {
            "nucleotide"
        };
        {
            let mut query = url.query_pairs_mut();
            query.extend_pairs([("db", database), ("id", accession), ("rettype", "fasta")]);
            if let Some((start, end)) = interval {
                let start = start.checked_add(1).ok_or(FetchError::InvalidNcbiRequest)?;
                query
                    .append_pair("seq_start", &start.to_string())
                    .append_pair("seq_stop", &end.to_string());
            }
            query.extend_pairs([("tool", options.ncbi_tool), ("email", options.ncbi_email)]);
            if let Some(key) = api_key.filter(|key| !key.is_empty()) {
                query.append_pair("api_key", key);
            }
        }

        for attempt in 0.. {
            match get(&url, false) {
                Ok(body) => return Ok(body.lines().skip(1).collect()),
                Err(FetchError::HttpStatus(400)) => return Err(FetchError::InvalidNcbiRequest),
                Err(FetchError::HttpStatus(_)) if attempt < options.retry_limit => wait(attempt),
                Err(error) => return Err(error),
            }
        }
    } else if ENSEMBL.is_match(accession) {
        let versioned = TRANSCRIPT_VERSION.captures(accession);
        let id = versioned
            .as_ref()
            .map_or(accession, |parts| parts.get(1).unwrap().as_str());
        let seq_type = options.seq_type.or_else(|| {
            id.starts_with("ENST")
                .then_some(default_seq_type.unwrap_or(ENST_DEFAULT_SEQ_TYPE))
        });
        let mut url = Url::parse("https://rest.ensembl.org/sequence/id/").unwrap();
        url.path_segments_mut().unwrap().pop_if_empty().push(id);
        if let Some(seq_type) = seq_type.filter(|value| !value.is_empty()) {
            url.query_pairs_mut().append_pair("type", seq_type);
        }

        #[derive(Deserialize)]
        struct SequenceResponse {
            seq: String,
            version: Option<u64>,
        }

        let data: SequenceResponse =
            serde_json::from_str(&get(&url, true)?).map_err(FetchError::InvalidEnsemblResponse)?;
        if let Some(parts) = versioned {
            let requested = &parts[2];
            if requested
                .parse::<u64>()
                .ok()
                .zip(data.version)
                .is_none_or(|(a, b)| a != b)
            {
                return Err(FetchError::VersionMismatch {
                    requested: requested.to_owned(),
                    received: data.version,
                });
            }
        }

        return Ok(match interval {
            Some((start, end)) => {
                let length = data.seq.chars().count() as i64;
                let offset = |index: i64| {
                    let index = if index < 0 { length + index } else { index };
                    index.clamp(0, length) as usize
                };
                let start = offset(start);
                data.seq
                    .chars()
                    .skip(start)
                    .take(offset(end).saturating_sub(start))
                    .collect()
            }
            None => data.seq,
        });
    }
    Err(FetchError::UnsupportedAccession(accession.to_owned()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ncbi_encodes_intervals_and_retries_without_exposing_the_key() {
        let options = FetchOptions {
            start_i: Some(0),
            end_i: Some(10),
            ..Default::default()
        };
        let mut attempts = 0;
        let mut waits = Vec::new();
        let sequence = fetch(
            "NP_056374.2",
            &options,
            Some("key+&"),
            None,
            |url, json| {
                assert!(!json);
                assert_eq!(
                    url.query_pairs().collect::<Vec<_>>(),
                    [
                        ("db".into(), "protein".into()),
                        ("id".into(), "NP_056374.2".into()),
                        ("rettype".into(), "fasta".into()),
                        ("seq_start".into(), "1".into()),
                        ("seq_stop".into(), "10".into()),
                        ("tool".into(), "bioutils".into()),
                        ("email".into(), "biocommons-dev@googlegroups.com".into()),
                        ("api_key".into(), "key+&".into()),
                    ]
                );
                attempts += 1;
                if attempts == 1 {
                    Err(FetchError::HttpStatus(500))
                } else {
                    Ok(">NP_056374.2\r\nMESRE\r\nTLSSS\r\n".into())
                }
            },
            |attempt| waits.push(attempt),
        )
        .unwrap();
        assert_eq!(sequence, "MESRETLSSS");
        assert_eq!(waits, [0]);
    }

    #[test]
    fn ensembl_resolves_transcript_versions_and_slices_locally() {
        for (explicit, default, expected) in [
            (None, None, "cdna"),
            (None, Some("cds"), "cds"),
            (Some("genomic"), Some("cds"), "genomic"),
        ] {
            let options = FetchOptions {
                start_i: Some(1),
                end_i: Some(-1),
                seq_type: explicit,
                ..Default::default()
            };
            let sequence = fetch(
                "ENST00000288602.11",
                &options,
                None,
                default,
                |url, json| {
                    assert!(json);
                    assert_eq!(url.path(), "/sequence/id/ENST00000288602");
                    assert_eq!(url.query(), Some(format!("type={expected}").as_str()));
                    Ok(r#"{"seq":"ACGT","version":11}"#.into())
                },
                |_| panic!("unexpected retry"),
            )
            .unwrap();
            assert_eq!(sequence, "CG");
        }
        assert!(matches!(
            fetch(
                "ENST00000288602.11",
                &Default::default(),
                None,
                None,
                |_, _| Ok(r#"{"seq":"ACGT","version":12}"#.into()),
                |_| unreachable!()
            ),
            Err(FetchError::VersionMismatch {
                received: Some(12),
                ..
            })
        ));
    }

    #[test]
    fn unsupported_and_invalid_requests_do_not_retry() {
        let options = FetchOptions::default();
        assert!(matches!(
            fetch(
                "QQ01234",
                &options,
                None,
                None,
                |_, _| unreachable!(),
                |_| unreachable!()
            ),
            Err(FetchError::UnsupportedAccession(_))
        ));
        assert!(matches!(
            fetch(
                "NM_9.9",
                &options,
                None,
                None,
                |url, _| {
                    assert!(
                        !url.query_pairs()
                            .any(|(key, _)| key == "api_key" || key == "seq_start")
                    );
                    Err(FetchError::HttpStatus(400))
                },
                |_| unreachable!()
            ),
            Err(FetchError::InvalidNcbiRequest)
        ));
    }
}
