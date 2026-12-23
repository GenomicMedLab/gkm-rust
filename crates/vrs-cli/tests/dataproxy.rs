use std::{
    path::Path,
    process::{Command, Output},
};

use gtars_refget::{digest::types::digest_sequence, store::RefgetStore};
use tempfile::tempdir;

fn command() -> Command {
    Command::new(env!("CARGO_BIN_EXE_vrs"))
}

fn lookup(store: &Path, args: &[&str]) -> Output {
    command()
        .args(["dataproxy", "--store"])
        .arg(store)
        .args(args)
        .output()
        .unwrap()
}

fn assert_output(output: Output, expected: &str) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(output.stdout, expected.as_bytes());
    assert!(output.stderr.is_empty());
}

fn assert_error(output: Output, message: &str) {
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(message), "{stderr}");
}

#[test]
fn queries_an_existing_refget_store() {
    let directory = tempdir().unwrap();
    let path = directory.path();
    let record = digest_sequence("example", b"ACGTAC");
    let digest = record.metadata().sha512t24u.clone();
    let digest = digest.strip_prefix("SQ.").unwrap_or(&digest);
    let ga4gh_id = format!("ga4gh:SQ.{digest}");
    let alias = "refseq:example";

    let mut store = RefgetStore::on_disk(path).unwrap();
    store.add_sequence_record(record, false).unwrap();
    store
        .add_sequence_alias("refseq", "example", digest)
        .unwrap();
    store.write().unwrap();
    drop(store);

    for (args, expected) in [
        (&["sequence", alias][..], "ACGTAC\n"),
        (
            &["sequence", &ga4gh_id, "--start", "1", "--end", "4"][..],
            "CGT\n",
        ),
        (&["sequence", alias, "--end", "2"][..], "AC\n"),
        (&["sequence", alias, "--start", "4"][..], "AC\n"),
        (&["sequence", alias, "--start", "6", "--end", "6"][..], "\n"),
        (&["length", &ga4gh_id][..], "6\n"),
    ] {
        assert_output(lookup(path, args), expected);
    }
    assert_output(
        lookup(path, &["aliases", alias]),
        &format!("{ga4gh_id}\n{alias}\n"),
    );

    assert_error(lookup(path, &["length", "refseq:unknown"]), "not found");
    assert_error(
        lookup(path, &["sequence", alias, "--start", "-1"]),
        "invalid sequence range",
    );
    assert_error(
        lookup(path, &["sequence", alias, "--end", "7"]),
        "invalid sequence range",
    );
    assert_error(
        lookup(&path.join("missing"), &["length", alias]),
        "sequence provider failed",
    );
}

#[test]
fn top_level_help_lists_dataproxy_without_a_store() {
    let output = command().arg("--help").output().unwrap();
    assert!(output.status.success());
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("dataproxy"));
    assert!(!stdout.contains("--store"));
}

#[test]
fn quiet_fetch_still_reports_invalid_accessions() {
    let directory = tempdir().unwrap();
    for flag in ["-q", "--quiet"] {
        let output = lookup(directory.path(), &["fetch", "invalid", flag]);
        assert!(output.stdout.is_empty());
        assert_error(output, "expected a versioned nucleotide RefSeq accession");
    }
}

#[cfg(unix)]
#[test]
fn default_store_uses_home_unless_overridden() {
    let home = tempdir().unwrap();
    let path = home.path().join(".cache/vrs/refget");
    let mut store = RefgetStore::on_disk(&path).unwrap();
    let record = digest_sequence("example", b"ACGT");
    let id = format!(
        "ga4gh:SQ.{}",
        record.metadata().sha512t24u.trim_start_matches("SQ.")
    );
    store.add_sequence_record(record, false).unwrap();
    store.write().unwrap();
    let query = |options: &[&str]| {
        command()
            .env("HOME", home.path())
            .arg("dataproxy")
            .args(options)
            .args(["length", &id])
            .output()
            .unwrap()
    };
    assert_output(query(&[]), "4\n");
    assert_error(
        query(&["--store", home.path().to_str().unwrap()]),
        "sequence provider failed",
    );
}
