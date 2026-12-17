//! Genome assembly metadata from bundled NCBI assembly reports.

use std::{collections::BTreeMap, fmt};

use flate2::read::GzDecoder;
use serde::Deserialize;

#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct Assembly {
    pub name: String,
    pub date: String,
    pub description: Option<String>,
    pub genbank_ac: Option<String>,
    pub refseq_ac: String,
    pub submitter: String,
    pub sequences: Vec<AssemblySequence>,
}

#[derive(Debug, Clone, PartialEq, Eq, Deserialize)]
pub struct AssemblySequence {
    pub aliases: Vec<String>,
    pub assembly_unit: String,
    pub genbank_ac: Option<String>,
    pub length: u64,
    pub name: String,
    pub refseq_ac: String,
    pub relationship: String,
    pub sequence_role: String,
}

impl AssemblySequence {
    /// Whether the assembly report assigns this sequence to the primary assembly.
    pub fn is_primary(&self) -> bool {
        self.assembly_unit == "Primary Assembly"
    }
}

#[derive(Debug)]
pub enum AssemblyError {
    UnknownAssembly(String),
    InvalidData {
        name: String,
        source: serde_json::Error,
    },
}

impl fmt::Display for AssemblyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownAssembly(name) => write!(f, "Unknown assembly {name:?}"),
            Self::InvalidData { name, source } => {
                write!(f, "Could not read assembly {name:?}: {source}")
            }
        }
    }
}

impl std::error::Error for AssemblyError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::UnknownAssembly(_) => None,
            Self::InvalidData { source, .. } => Some(source),
        }
    }
}

macro_rules! bundled_assemblies {
    ($($name:literal),* $(,)?) => {
        const ASSEMBLY_NAMES: &[&str] = &[$($name),*];

        fn assembly_data(name: &str) -> Option<&'static [u8]> {
            match name {
                $($name => Some(include_bytes!(concat!("../data/assemblies/", $name, ".json.gz"))),)*
                _ => None,
            }
        }
    };
}

bundled_assemblies!(
    "CHM1_1.0",
    "CHM1_1.1",
    "GRCh37",
    "GRCh37.p10",
    "GRCh37.p11",
    "GRCh37.p12",
    "GRCh37.p13",
    "GRCh37.p2",
    "GRCh37.p5",
    "GRCh37.p9",
    "GRCh38",
    "GRCh38.p1",
    "GRCh38.p10",
    "GRCh38.p11",
    "GRCh38.p12",
    "GRCh38.p13",
    "GRCh38.p14",
    "GRCh38.p2",
    "GRCh38.p3",
    "GRCh38.p4",
    "GRCh38.p5",
    "GRCh38.p6",
    "GRCh38.p7",
    "GRCh38.p8",
    "GRCh38.p9",
    "NCBI33",
    "NCBI34",
    "NCBI35",
    "NCBI36",
    "T2T-CHM13v2.0",
);

/// Return the names of all bundled assemblies in lexical order.
pub fn get_assembly_names() -> &'static [&'static str] {
    ASSEMBLY_NAMES
}

/// Load an assembly by its exact name.
pub fn get_assembly(name: &str) -> Result<Assembly, AssemblyError> {
    let data =
        assembly_data(name).ok_or_else(|| AssemblyError::UnknownAssembly(name.to_owned()))?;
    serde_json::from_reader(GzDecoder::new(data)).map_err(|source| AssemblyError::InvalidData {
        name: name.to_owned(),
        source,
    })
}

/// Load the selected assemblies. Pass an empty slice to load all bundled assemblies.
pub fn get_assemblies(names: &[&str]) -> Result<BTreeMap<String, Assembly>, AssemblyError> {
    let names = if names.is_empty() {
        get_assembly_names()
    } else {
        names
    };
    names
        .iter()
        .map(|name| {
            let assembly = get_assembly(name)?;
            Ok((assembly.name.clone(), assembly))
        })
        .collect()
}

/// Map authoritative sequence names to RefSeq accessions.
pub fn make_name_ac_map(
    assembly: &str,
    primary_only: bool,
) -> Result<BTreeMap<String, String>, AssemblyError> {
    Ok(get_assembly(assembly)?
        .sequences
        .into_iter()
        .filter(|sequence| !primary_only || sequence.is_primary())
        .map(|sequence| (sequence.name, sequence.refseq_ac))
        .collect())
}

/// Map RefSeq accessions to authoritative sequence names.
pub fn make_ac_name_map(
    assembly: &str,
    primary_only: bool,
) -> Result<BTreeMap<String, String>, AssemblyError> {
    Ok(get_assembly(assembly)?
        .sequences
        .into_iter()
        .filter(|sequence| !primary_only || sequence.is_primary())
        .map(|sequence| (sequence.refseq_ac, sequence.name))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_all_bundled_reports_and_preserves_metadata() {
        let assemblies = get_assemblies(&[]).unwrap();
        assert_eq!(assemblies.len(), get_assembly_names().len());
        assert!(assemblies.contains_key("GRCh38.p2"));
        let selected = get_assemblies(&["GRCh37.p13"]).unwrap();
        assert_eq!(selected.len(), 1);
        let assembly = &selected["GRCh37.p13"];
        assert_eq!(assembly, &assemblies["GRCh37.p13"]);
        assert_eq!(
            assembly.description.as_deref(),
            Some("Genome Reference Consortium Human Build 37 patch release 13 (GRCh37.p13)")
        );
        assert_eq!(assembly.refseq_ac, "GCF_000001405.25");
        assert_eq!(assembly.genbank_ac.as_deref(), Some("GCA_000001405.14"));
        assert_eq!(assembly.sequences.len(), 297);
        let chromosome = &assembly.sequences[0];
        assert_eq!(chromosome.aliases, ["chr1"]);
        assert_eq!(chromosome.genbank_ac.as_deref(), Some("CM000663.1"));
        assert_eq!(chromosome.length, 249250621);
        assert_eq!(chromosome.name, "1");
        assert_eq!(chromosome.refseq_ac, "NC_000001.10");
        assert_eq!(chromosome.relationship, "=");
        assert_eq!(chromosome.sequence_role, "assembled-molecule");
        assert!(chromosome.is_primary());
        assert!(matches!(
            get_assembly("missing"),
            Err(AssemblyError::UnknownAssembly(_))
        ));
    }

    #[test]
    fn maps_reference_accessions_and_filters_by_assembly_unit() {
        let name_map = make_name_ac_map("GRCh38.p5", false).unwrap();
        let accession_map = make_ac_name_map("GRCh38.p5", false).unwrap();
        assert_eq!(name_map["1"], "NC_000001.11");
        assert_eq!(accession_map["NC_000001.11"], "1");

        let assembly = get_assembly("GRCh38.p5").unwrap();
        let alternate = assembly
            .sequences
            .iter()
            .find(|seq| !seq.is_primary())
            .unwrap();
        assert!(name_map.contains_key(&alternate.name));
        assert!(accession_map.contains_key(&alternate.refseq_ac));
        assert!(
            !make_name_ac_map("GRCh38.p5", true)
                .unwrap()
                .contains_key(&alternate.name)
        );
        assert!(
            !make_ac_name_map("GRCh38.p5", true)
                .unwrap()
                .contains_key(&alternate.refseq_ac)
        );
    }
}
