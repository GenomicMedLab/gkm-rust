#![cfg(feature = "refget")]

use gtars_refget::{
    digest::{SequenceRecord, types::digest_sequence},
    store::RefgetStore,
};
use vrs::dataproxy::{DataProxy, DataProxyError, refget::RefgetDataProxy};

#[test]
fn resolves_digests_and_registered_aliases() {
    let sequence = "ACGTAC";
    let record = digest_sequence("example", sequence.as_bytes());
    let digest = record.metadata().sha512t24u.clone();
    let digest = digest.strip_prefix("SQ.").unwrap_or(&digest);
    let ga4gh_id = format!("ga4gh:SQ.{digest}");

    let mut store = RefgetStore::in_memory();
    store.add_sequence_record(record, false).unwrap();
    store
        .add_sequence_alias("refseq", "example:1", digest)
        .unwrap();
    store
        .add_sequence_alias("ga4gh", &format!("SQ.{digest}"), digest)
        .unwrap();

    let proxy = RefgetDataProxy::new(store.into_readonly());
    let provider: &dyn DataProxy = &proxy;
    for id in [
        &ga4gh_id,
        &format!("SQ.{digest}"),
        digest,
        "refseq:example:1",
    ] {
        assert_eq!(provider.get_length(id).unwrap(), 6);
        assert_eq!(provider.get_sequence(id, None, None).unwrap(), sequence);
        assert_eq!(
            provider.get_aliases(id).unwrap(),
            [ga4gh_id.as_str(), "refseq:example:1"],
        );
    }

    for (start, end, expected) in [
        (None, Some(2), "AC"),
        (Some(4), None, "AC"),
        (Some(1), Some(4), "CGT"),
        (Some(6), Some(6), ""),
    ] {
        assert_eq!(
            provider.get_sequence(&ga4gh_id, start, end).unwrap(),
            expected
        );
    }
    for (start, end) in [
        (Some(-1), None),
        (None, Some(-1)),
        (Some(4), Some(3)),
        (None, Some(7)),
        (Some(7), Some(7)),
    ] {
        assert!(matches!(
            provider.get_sequence(&ga4gh_id, start, end),
            Err(DataProxyError::InvalidRange { .. })
        ));
    }
}

#[test]
fn distinguishes_unknown_sequences_from_missing_sequence_data() {
    let record = digest_sequence("metadata-only", b"ACGT");
    let metadata = record.metadata().clone();
    let ga4gh_id = format!(
        "ga4gh:SQ.{}",
        metadata
            .sha512t24u
            .strip_prefix("SQ.")
            .unwrap_or(&metadata.sha512t24u)
    );
    let mut store = RefgetStore::in_memory();
    store
        .add_sequence_record(SequenceRecord::Stub(metadata), false)
        .unwrap();
    let proxy = RefgetDataProxy::new(store.into_readonly());

    assert_eq!(proxy.get_length(&ga4gh_id).unwrap(), 4);
    assert_eq!(proxy.get_aliases(&ga4gh_id).unwrap(), [ga4gh_id.as_str()]);
    assert_eq!(proxy.get_sequence(&ga4gh_id, Some(4), None).unwrap(), "");
    assert!(matches!(
        proxy.get_sequence(&ga4gh_id, None, None),
        Err(DataProxyError::Backend { .. })
    ));
    for error in [
        proxy.get_length("refseq:unknown").unwrap_err(),
        proxy.get_aliases("refseq:unknown").unwrap_err(),
        proxy
            .get_sequence("refseq:unknown", None, None)
            .unwrap_err(),
    ] {
        assert!(matches!(
            error,
            DataProxyError::NotFound { sequence_id } if sequence_id == "refseq:unknown"
        ));
    }
}
