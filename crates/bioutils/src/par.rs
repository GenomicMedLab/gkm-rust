//! Pseudoautosomal regions on human reference assemblies.
//!
//! All coordinates are zero-based and half-open. Subtract one from a VCF
//! position before looking up its region.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
    sync::{Arc, LazyLock},
};

use flate2::read::GzDecoder;
use regex::Regex;
use serde::Deserialize;

use crate::assemblies::{AssemblyError, get_assemblies};

pub type ParRegions = BTreeMap<String, [i64; 2]>;
pub type ParMap = BTreeMap<String, ParRegions>;

#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct ParMeta {
    pub assembly: String,
    pub refseq_ac: String,
    pub accessions: BTreeMap<String, String>,
    pub coordinates: String,
    pub source: String,
    pub source_url: String,
}

#[derive(Deserialize)]
struct Dataset {
    #[serde(flatten)]
    meta: ParMeta,
    regions: ParMap,
}

#[derive(Debug, Clone)]
pub enum ParError {
    UnknownAssembly(String),
    InvalidAccession(String),
    MissingSequenceData(String),
    InvalidDataset {
        build: &'static str,
        source: Arc<serde_json::Error>,
    },
    AssemblyData(Arc<AssemblyError>),
}

impl fmt::Display for ParError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownAssembly(name) => write!(
                f,
                "no PAR data for assembly {name:?}; available builds: {BUILDS:?}"
            ),
            Self::InvalidAccession(ac) => write!(
                f,
                "expected a versioned sequence accession such as 'NC_000023.11', got {ac:?}"
            ),
            Self::MissingSequenceData(ac) => write!(
                f,
                "no PAR data for sequence {ac:?}; available builds: {BUILDS:?}"
            ),
            Self::InvalidDataset { build, source } => {
                write!(f, "Could not read PAR data for {build}: {source}")
            }
            Self::AssemblyData(source) => source.fmt(f),
        }
    }
}

impl std::error::Error for ParError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::InvalidDataset { source, .. } => Some(source.as_ref()),
            Self::AssemblyData(source) => Some(source.as_ref()),
            _ => None,
        }
    }
}

const BUILDS: &[&str] = &["GRCh37", "GRCh38", "T2T-CHM13v2.0"];

static PATCH_SUFFIX: LazyLock<Regex> = LazyLock::new(|| Regex::new(r"\.p\d+\z").unwrap());
static VERSIONED_ACCESSION: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"\A[A-Z]{2}_\d+\.\d+\z").unwrap());

fn read_dataset(build: &'static str, bytes: &[u8]) -> Result<Dataset, ParError> {
    serde_json::from_reader(GzDecoder::new(bytes)).map_err(|source| ParError::InvalidDataset {
        build,
        source: Arc::new(source),
    })
}

static DATASETS: LazyLock<[Result<Dataset, ParError>; 3]> = LazyLock::new(|| {
    [
        read_dataset("GRCh37", include_bytes!("../data/par/GRCh37.json.gz")),
        read_dataset("GRCh38", include_bytes!("../data/par/GRCh38.json.gz")),
        read_dataset(
            "T2T-CHM13v2.0",
            include_bytes!("../data/par/T2T-CHM13v2.0.json.gz"),
        ),
    ]
});

static SEX_CHROMOSOME_ACCESSIONS: LazyLock<Result<BTreeSet<String>, ParError>> =
    LazyLock::new(|| {
        let assemblies =
            get_assemblies(&[]).map_err(|source| ParError::AssemblyData(Arc::new(source)))?;
        Ok(assemblies
            .into_values()
            .flat_map(|assembly| assembly.sequences)
            .filter(|sequence| matches!(sequence.name.as_str(), "X" | "Y"))
            .map(|sequence| sequence.refseq_ac)
            .collect())
    });

/// List the reference builds with bundled PAR data.
pub fn get_par_names() -> &'static [&'static str] {
    BUILDS
}

fn dataset(assembly: &str) -> Result<&'static Dataset, ParError> {
    let build = PATCH_SUFFIX.replace(assembly, "");
    let index = BUILDS
        .iter()
        .position(|&name| name == build)
        .ok_or_else(|| ParError::UnknownAssembly(assembly.to_owned()))?;
    DATASETS[index].as_ref().map_err(Clone::clone)
}

/// Retrieve regions by chromosome and label for a build or patch release.
pub fn get_par_map(assembly: &str) -> Result<&'static ParMap, ParError> {
    Ok(&dataset(assembly)?.regions)
}

/// Retrieve provenance for a build or patch release.
pub fn get_par_meta(assembly: &str) -> Result<&'static ParMeta, ParError> {
    Ok(&dataset(assembly)?.meta)
}

/// Retrieve the requested maps. `None` selects every build.
pub fn get_par_maps<'a>(
    assemblies: Option<&[&'a str]>,
) -> Result<BTreeMap<&'a str, &'static ParMap>, ParError> {
    assemblies
        .unwrap_or(BUILDS)
        .iter()
        .map(|&name| Ok((name, get_par_map(name)?)))
        .collect()
}

/// Retrieve PAR intervals for a versioned RefSeq accession.
///
/// A sequence with no PARs has an empty map. Known sex chromosomes without
/// bundled PAR coordinates produce a missing-data error.
pub fn get_par_regions(accession: &str) -> Result<&'static ParRegions, ParError> {
    static EMPTY: ParRegions = BTreeMap::new();
    if !VERSIONED_ACCESSION.is_match(accession) {
        return Err(ParError::InvalidAccession(accession.to_owned()));
    }
    for dataset in DATASETS.iter() {
        let dataset = dataset.as_ref().map_err(Clone::clone)?;
        for (chromosome, ac) in &dataset.meta.accessions {
            if accession == ac {
                return Ok(&dataset.regions[chromosome]);
            }
        }
    }
    if SEX_CHROMOSOME_ACCESSIONS
        .as_ref()
        .map_err(Clone::clone)?
        .contains(accession)
    {
        return Err(ParError::MissingSequenceData(accession.to_owned()));
    }
    Ok(&EMPTY)
}

/// Find the label of the PAR containing a zero-based position.
pub fn get_par_label(accession: &str, pos_i: i64) -> Result<Option<&'static str>, ParError> {
    Ok(get_par_regions(accession)?
        .iter()
        .find_map(|(label, &[start, end])| {
            (start <= pos_i && pos_i < end).then_some(label.as_str())
        }))
}

/// Test whether a zero-based position falls inside a PAR.
pub fn in_par(accession: &str, pos_i: i64) -> Result<bool, ParError> {
    Ok(get_par_label(accession, pos_i)?.is_some())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assemblies::get_assembly;

    #[test]
    fn source_coordinates_metadata_and_boundaries() {
        let maps = get_par_maps(None).unwrap();
        assert_eq!(get_par_names(), ["GRCh37", "GRCh38", "T2T-CHM13v2.0"]);
        assert_eq!(maps.len(), 3);
        for (build, chrom, ac, par1, par2) in [
            (
                "GRCh37",
                "X",
                "NC_000023.10",
                [60001, 2699520],
                [154931044, 155260560],
            ),
            (
                "GRCh37",
                "Y",
                "NC_000024.9",
                [10001, 2649520],
                [59034050, 59363566],
            ),
            (
                "GRCh38",
                "X",
                "NC_000023.11",
                [10001, 2781479],
                [155701383, 156030895],
            ),
            (
                "GRCh38",
                "Y",
                "NC_000024.10",
                [10001, 2781479],
                [56887903, 57217415],
            ),
            (
                "T2T-CHM13v2.0",
                "X",
                "NC_060947.1",
                [1, 2394410],
                [153925835, 154259566],
            ),
            (
                "T2T-CHM13v2.0",
                "Y",
                "NC_060948.1",
                [1, 2458320],
                [62122810, 62460029],
            ),
        ] {
            let meta = get_par_meta(build).unwrap();
            let assembly = get_assembly(&meta.assembly).unwrap();
            assert_eq!(meta.refseq_ac, assembly.refseq_ac);
            assert_eq!(meta.accessions[chrom], ac);
            let sequence = assembly
                .sequences
                .iter()
                .find(|s| s.name == chrom && s.refseq_ac == ac)
                .unwrap();
            assert_eq!(
                meta.coordinates,
                "interbase (0-based, left-closed, right-open)"
            );
            assert!(meta.source_url.ends_with("_assembly_regions.txt"));
            assert!(meta.source_url.contains(&meta.assembly));
            assert!(meta.source_url.contains(&meta.refseq_ac));
            let regions = &maps[build][chrom];
            assert_eq!(regions, get_par_regions(ac).unwrap());
            for (label, [start_1, end_1]) in [("PAR1", par1), ("PAR2", par2)] {
                let [start, end] = regions[label];
                assert_eq!([start + 1, end], [start_1, end_1]);
                assert_eq!(get_par_label(ac, start).unwrap(), Some(label));
                assert_eq!(get_par_label(ac, end - 1).unwrap(), Some(label));
                assert!(!in_par(ac, start - 1).unwrap());
                assert!(!in_par(ac, end).unwrap());
            }
            if build == "T2T-CHM13v2.0" {
                assert_eq!(u64::try_from(regions["PAR2"][1]).unwrap(), sequence.length);
            }
        }
    }

    #[test]
    fn patch_selection_and_lookup_errors() {
        for (patch, build) in [
            ("GRCh37.p13", "GRCh37"),
            ("GRCh37.p2", "GRCh37"),
            ("GRCh38.p14", "GRCh38"),
            ("GRCh38.p1", "GRCh38"),
        ] {
            assert_eq!(get_par_map(patch).unwrap(), get_par_map(build).unwrap());
            assert_eq!(get_par_meta(patch).unwrap(), get_par_meta(build).unwrap());
        }
        assert_eq!(get_par_maps(Some(&["GRCh38"])).unwrap().len(), 1);
        assert!(get_par_maps(Some(&[])).unwrap().is_empty());
        for name in ["hg38", "GRCh39", "GRCh38.p14x", "NCBI36"] {
            assert!(matches!(
                get_par_map(name),
                Err(ParError::UnknownAssembly(_))
            ));
        }
        for ac in [
            "X",
            "chrX",
            "chrx",
            "NC_000023",
            "nc_000023.11",
            "NC_000023.11 ",
        ] {
            assert!(matches!(
                in_par(ac, 1000000),
                Err(ParError::InvalidAccession(_))
            ));
        }
        for ac in ["NC_000023.9", "NC_000024.7"] {
            assert!(matches!(
                in_par(ac, 1000000),
                Err(ParError::MissingSequenceData(_))
            ));
        }
        for ac in ["NC_000001.11", "NC_000022.10", "NC_012920.1", "NC_060925.1"] {
            assert!(get_par_regions(ac).unwrap().is_empty());
            assert_eq!(get_par_label(ac, 1000000).unwrap(), None);
            assert!(!in_par(ac, 1000000).unwrap());
        }
        assert!(!in_par("NC_000023.11", 100000000).unwrap());
        assert!(in_par("NC_000024.9", 10000).unwrap());
        assert!(!in_par("NC_000023.10", 10000).unwrap());
    }
}
