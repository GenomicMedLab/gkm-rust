//! Cytoband coordinates and staining from bundled UCSC tables.

use std::{collections::BTreeMap, fmt};

use flate2::read::GzDecoder;
use serde::Deserialize;

/// A zero-based, half-open interval with its UCSC stain label.
#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
#[serde(from = "(u64, u64, String)")]
pub struct Cytoband {
    pub start: u64,
    pub end: u64,
    pub stain: String,
}

impl From<(u64, u64, String)> for Cytoband {
    fn from((start, end, stain): (u64, u64, String)) -> Self {
        Self { start, end, stain }
    }
}

/// Cytobands indexed by chromosome and then by band name.
pub type CytobandMap = BTreeMap<String, BTreeMap<String, Cytoband>>;

#[derive(Debug)]
pub enum CytobandError {
    UnknownTable(String),
    InvalidData {
        name: String,
        source: serde_json::Error,
    },
}

impl fmt::Display for CytobandError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownTable(name) => write!(f, "Unknown cytoband table {name:?}"),
            Self::InvalidData { name, source } => {
                write!(f, "Could not read cytoband table {name:?}: {source}")
            }
        }
    }
}

impl std::error::Error for CytobandError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::UnknownTable(_) => None,
            Self::InvalidData { source, .. } => Some(source),
        }
    }
}

const TABLES: &[(&str, &[u8])] = &[
    (
        "ucsc-hg19",
        include_bytes!("../data/cytobands/ucsc-hg19.json.gz"),
    ),
    (
        "ucsc-hg38",
        include_bytes!("../data/cytobands/ucsc-hg38.json.gz"),
    ),
];

/// Return the names of all bundled cytoband tables.
pub fn get_cytoband_names() -> Vec<&'static str> {
    TABLES.iter().map(|&(name, _)| name).collect()
}

/// Load a bundled cytoband table by its exact name.
pub fn get_cytoband_map(name: &str) -> Result<CytobandMap, CytobandError> {
    let (_, data) = TABLES
        .iter()
        .find(|&&(table, _)| table == name)
        .ok_or_else(|| CytobandError::UnknownTable(name.to_owned()))?;
    serde_json::from_reader(GzDecoder::new(*data)).map_err(|source| CytobandError::InvalidData {
        name: name.to_owned(),
        source,
    })
}

/// Load the selected tables. Pass an empty slice to load all bundled tables.
pub fn get_cytoband_maps(names: &[&str]) -> Result<BTreeMap<String, CytobandMap>, CytobandError> {
    let all_names;
    let names = if names.is_empty() {
        all_names = get_cytoband_names();
        &all_names
    } else {
        names
    };
    names
        .iter()
        .map(|&name| Ok((name.to_owned(), get_cytoband_map(name)?)))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_bundled_tables() {
        assert_eq!(get_cytoband_names(), ["ucsc-hg19", "ucsc-hg38"]);
        let maps = get_cytoband_maps(&[]).unwrap();
        for (name, start, end) in [
            ("ucsc-hg19", 56_100_000, 59_000_000),
            ("ucsc-hg38", 55_600_000, 58_500_000),
        ] {
            assert_eq!(
                maps[name]["1"]["p32.2"],
                Cytoband {
                    start,
                    end,
                    stain: "gpos50".into()
                }
            );
        }
        assert_eq!(get_cytoband_map("ucsc-hg38").unwrap(), maps["ucsc-hg38"]);
    }

    #[test]
    fn selects_tables_by_name() {
        let maps = get_cytoband_maps(&["ucsc-hg38"]).unwrap();
        assert_eq!(
            maps.keys().map(String::as_str).collect::<Vec<_>>(),
            ["ucsc-hg38"]
        );
        assert!(
            matches!(get_cytoband_maps(&["ucsc-hg38", "missing"]), Err(CytobandError::UnknownTable(name)) if name == "missing")
        );
    }
}
