use std::{error::Error, io};
use vrs::dataproxy::{DataProxy, DataProxyError};

const ACCESSION: &str = "example:sequence";
const GA4GH_ID: &str = "ga4gh:SQ.aKF498dAxcJAqme6QYQ7EZ07-fiw8Kw2";

struct TestProvider;

impl TestProvider {
    fn resolve(sequence_id: &str) -> Result<&'static str, DataProxyError> {
        match sequence_id {
            ACCESSION | GA4GH_ID => Ok("ACGT"),
            _ => Err(DataProxyError::NotFound {
                sequence_id: sequence_id.to_owned(),
            }),
        }
    }
}

impl DataProxy for TestProvider {
    fn get_sequence(
        &self,
        sequence_id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        let sequence = Self::resolve(sequence_id)?;
        let length = sequence.len() as i64;
        let from = start.unwrap_or(0);
        let to = end.unwrap_or(length);
        if from < 0 || from > to || to > length {
            return Err(DataProxyError::InvalidRange { start, end });
        }
        Ok(sequence[from as usize..to as usize].to_owned())
    }

    fn get_length(&self, sequence_id: &str) -> Result<i64, DataProxyError> {
        Ok(Self::resolve(sequence_id)?.len() as i64)
    }

    fn get_aliases(&self, sequence_id: &str) -> Result<Vec<String>, DataProxyError> {
        Self::resolve(sequence_id)?;
        Ok(vec![ACCESSION.to_owned(), GA4GH_ID.to_owned()])
    }
}

#[test]
fn fetches_through_a_trait_object() {
    let provider: &dyn DataProxy = &TestProvider;
    for (start, end, expected) in [
        (None, None, "ACGT"),
        (None, Some(2), "AC"),
        (Some(2), None, "GT"),
        (Some(1), Some(3), "CG"),
        (Some(2), Some(2), ""),
        (Some(4), Some(4), ""),
    ] {
        assert_eq!(
            provider.get_sequence(ACCESSION, start, end).unwrap(),
            expected
        );
    }
    assert_eq!(provider.get_length(ACCESSION).unwrap(), 4);

    let aliases = provider.get_aliases(ACCESSION).unwrap();
    assert!(aliases.iter().any(|alias| alias == GA4GH_ID));
    assert_eq!(provider.get_sequence(GA4GH_ID, None, None).unwrap(), "ACGT");
    assert_eq!(provider.get_length(GA4GH_ID).unwrap(), 4);
    assert_eq!(provider.get_aliases(GA4GH_ID).unwrap(), aliases);
}

#[test]
fn distinguishes_invalid_ranges_and_unknown_identifiers() {
    let provider: &dyn DataProxy = &TestProvider;
    for (start, end) in [
        (Some(-1), None),
        (None, Some(-1)),
        (Some(3), Some(2)),
        (Some(5), None),
        (None, Some(5)),
    ] {
        let error = provider.get_sequence(ACCESSION, start, end).unwrap_err();
        assert!(matches!(
            error,
            DataProxyError::InvalidRange { start: actual_start, end: actual_end }
                if actual_start == start && actual_end == end
        ));
    }

    for error in [
        provider.get_sequence("unknown", None, None).unwrap_err(),
        provider.get_length("unknown").unwrap_err(),
        provider.get_aliases("unknown").unwrap_err(),
    ] {
        assert!(matches!(
            error,
            DataProxyError::NotFound { sequence_id } if sequence_id == "unknown"
        ));
    }
}

#[test]
fn backend_errors_preserve_the_source() {
    let error = DataProxyError::Backend {
        source: Box::new(io::Error::other("unavailable")),
    };
    assert!(error.source().unwrap().is::<io::Error>());
}
