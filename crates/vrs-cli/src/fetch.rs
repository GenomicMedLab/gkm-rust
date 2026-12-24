use gtars_refget::{digest::types::digest_sequence, store::RefgetStore};
use indicatif::{ProgressBar, ProgressStyle};
use std::{
    io::{BufRead, BufReader},
    path::Path,
    time::Duration,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub fn ncbi(path: &Path, id: &str, quiet: bool) -> Result<String> {
    let id = id.strip_prefix("refseq:").unwrap_or(id);
    let valid = id.split_once('.').is_some_and(|(name, version)| {
        name.split_once('_').is_some_and(|(prefix, code)| {
            matches!(
                prefix,
                "NC" | "NG" | "NM" | "NR" | "NT" | "NW" | "NZ" | "XM" | "XR" | "AC"
            ) && !code.is_empty()
                && code
                    .bytes()
                    .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit())
        }) && !version.is_empty()
            && version.bytes().all(|b| b.is_ascii_digit())
    });
    if !valid {
        return Err("expected a versioned nucleotide RefSeq accession, e.g. NC_012920.1".into());
    }
    let progress = if quiet {
        ProgressBar::hidden()
    } else {
        ProgressBar::new_spinner()
    }
    .with_prefix(id.to_owned())
    .with_style(ProgressStyle::with_template(
        "{spinner} {prefix} {msg} [{elapsed_precise}]",
    )?)
    .with_message("Connecting to NCBI");
    progress.enable_steady_tick(Duration::from_millis(100));
    let response = ureq::get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi")
        .query("db", "nuccore")
        .query("id", id)
        .query("rettype", "fasta")
        .query("retmode", "text")
        .timeout(Duration::from_secs(300))
        .call()?;
    // Count decoded bytes. A compressed Content-Length would give a false ETA.
    let total = response
        .header("Content-Length")
        .and_then(|value| value.parse::<u64>().ok())
        .filter(|&size| size > 0 && response.header("Content-Encoding").is_none());
    let template = if let Some(size) = total {
        progress.set_length(size);
        "{prefix} {percent:>3}% [{wide_bar:.cyan/blue}] {bytes}/{total_bytes} [{elapsed_precise}<{eta_precise}, {bytes_per_sec}]"
    } else {
        "{spinner} {prefix} {bytes} [{elapsed_precise}, {bytes_per_sec}]"
    };
    progress.set_style(ProgressStyle::with_template(template)?);
    let reader = progress.wrap_read(response.into_reader());
    let digest = import(path, id, BufReader::new(reader))?;
    progress.set_style(ProgressStyle::with_template(
        "{prefix} saved {bytes} [{elapsed_precise}, {bytes_per_sec}]",
    )?);
    progress.finish();
    Ok(digest)
}

fn import(path: &Path, id: &str, mut fasta: impl BufRead) -> Result<String> {
    let mut line = String::new();
    fasta.read_line(&mut line)?;
    if line
        .strip_prefix('>')
        .and_then(|h| h.split_whitespace().next())
        != Some(id)
    {
        return Err(format!("expected a FASTA record for {id}").into());
    }
    let mut bases = Vec::new();
    line.clear();
    while fasta.read_line(&mut line)? != 0 {
        line.make_ascii_uppercase();
        let chunk = line.trim().as_bytes();
        if !chunk.iter().all(|base| b"ACGTRYSWKMBDHVN".contains(base)) {
            return Err("expected one nucleotide FASTA record".into());
        }
        bases.extend_from_slice(chunk);
        line.clear();
    }
    if bases.is_empty() {
        return Err("empty FASTA sequence".into());
    }
    let record = digest_sequence(id, &bases);
    let digest = record.metadata().sha512t24u.clone();
    let digest = digest.strip_prefix("SQ.").unwrap_or(&digest);
    let mut store = RefgetStore::on_disk(path)?;
    store.add_sequence_record(record, false)?;
    store.add_sequence_alias("refseq", id, digest)?;
    for assembly in ["GRCh37", "GRCh38"] {
        crate::aliases::register(&mut store, assembly, id, digest)?;
    }
    store.write()?;
    Ok(format!("ga4gh:SQ.{digest}"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use vrs::dataproxy::{DataProxy, refget::RefgetDataProxy};

    #[test]
    fn imports_into_new_and_existing_stores() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        let id = import(path, "NM_1.1", ">NM_1.1 test\nacg\nTNN\n".as_bytes()).unwrap();
        import(path, "NM_2.1", ">NM_2.1\nGATTACA\n".as_bytes()).unwrap();
        assert_eq!(
            import(path, "NM_1.1", ">NM_1.1\nACGTNN\n".as_bytes()).unwrap(),
            id
        );
        let proxy = RefgetDataProxy::new(RefgetStore::open_local(path).unwrap().into_readonly());
        for key in [id.as_str(), "refseq:NM_1.1"] {
            assert_eq!(proxy.get_sequence(key, None, None).unwrap(), "ACGTNN");
        }
        assert_eq!(proxy.get_length("refseq:NM_2.1").unwrap(), 7);
    }

    #[test]
    fn registers_matching_assembly_versions() {
        let dir = tempfile::tempdir().unwrap();
        for (ac, seq) in [
            ("NC_000019.9", "AC"),
            ("NC_000019.10", "GT"),
            ("NC_012920.1", "AAAA"),
        ] {
            import(dir.path(), ac, format!(">{ac}\n{seq}\n").as_bytes()).unwrap();
        }
        let proxy =
            RefgetDataProxy::new(RefgetStore::open_local(dir.path()).unwrap().into_readonly());
        for (key, seq) in [
            ("GRCh37:19", "AC"),
            ("GRCh38:19", "GT"),
            ("GRCh38:chr19", "GT"),
            ("GRCh38:MT", "AAAA"),
            ("GRCh38:chrM", "AAAA"),
        ] {
            assert_eq!(proxy.get_sequence(key, None, None).unwrap(), seq);
        }
    }

    #[test]
    fn rejects_bad_responses_before_writing() {
        let dir = tempfile::tempdir().unwrap();
        for data in [
            "error",
            ">wrong\nAC",
            ">NM_1.1\n",
            ">NM_1.1\nAC\n>extra\nGT",
            ">NM_1.1\nAC!",
        ] {
            assert!(import(dir.path(), "NM_1.1", data.as_bytes()).is_err());
        }
        assert!(dir.path().read_dir().unwrap().next().is_none());
    }
}
