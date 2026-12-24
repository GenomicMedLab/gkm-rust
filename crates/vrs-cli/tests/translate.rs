use gtars_refget::{digest::types::digest_sequence, store::RefgetStore};
use std::process::Command;
use vrs::{ga4gh_identify, models::Allele};

#[test]
fn translates_using_local_assembly_aliases() {
    let dir = tempfile::tempdir().unwrap();
    let mut store = RefgetStore::on_disk(dir.path()).unwrap();
    let record = digest_sequence("example", b"GAAAT");
    let digest = record.metadata().sha512t24u.clone();
    store.add_sequence_record(record, false).unwrap();
    for (assembly, name) in [("GRCh38", "1"), ("GRCh37", "chr1")] {
        store
            .add_sequence_alias(assembly, name, digest.trim_start_matches("SQ."))
            .unwrap();
    }
    store.write().unwrap();
    drop(store);
    let translate = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_vrs"))
            .args(["translate", "--store"])
            .arg(dir.path())
            .args(args)
            .output()
            .unwrap()
    };
    let result = translate(&["1-1-G-GA"]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(result.stderr.is_empty());
    let allele: Allele = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(allele.id.as_deref(), Some(ga4gh_identify(&allele).as_str()));
    let json = serde_json::to_value(allele).unwrap();
    assert_eq!(json["location"]["start"], 1);
    assert_eq!(json["location"]["end"], 4);
    assert_eq!(json["state"]["type"], "ReferenceLengthExpression");
    let custom = translate(&["--assembly", "GRCh37", "chr1-1-G-GA"]);
    assert!(custom.status.success());
    assert_eq!(custom.stdout, result.stdout);
    for (expr, error) in [
        ("invalid", "CHROM-POS-REF-ALT"),
        ("1-1-C-T", "reference mismatch"),
        ("X-1-C-T", "not found"),
    ] {
        let result = translate(&[expr]);
        assert!(!result.status.success());
        assert!(result.stdout.is_empty());
        assert!(String::from_utf8_lossy(&result.stderr).contains(error));
    }
}
