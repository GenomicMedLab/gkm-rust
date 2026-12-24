//! Register assembly-qualified names using exact versioned RefSeq aliases.

use bioutils::assemblies::get_assembly;
use gtars_refget::store::RefgetStore;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub fn register(
    store: &mut RefgetStore,
    assembly: &str,
    accession: &str,
    digest: &str,
) -> Result<()> {
    let report = get_assembly(assembly)?;
    // gtars can persist each alias immediately. Check for conflicts before adding any.
    let mut pending = Vec::new();
    for entry in &report.sequences {
        if entry.refseq_ac != accession {
            continue;
        }
        for name in std::iter::once(&entry.name).chain(&entry.aliases) {
            if let Some(existing) = store.get_sequence_metadata_by_alias(assembly, name) {
                if existing.sha512t24u.trim_start_matches("SQ.") != digest {
                    return Err(format!(
                        "{assembly}:{name} already points to a different sequence than refseq:{}",
                        entry.refseq_ac
                    )
                    .into());
                }
            } else {
                pending.push(name);
            }
        }
    }
    for name in pending {
        store.add_sequence_alias(assembly, name, digest)?;
    }
    Ok(())
}
