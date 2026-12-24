mod aliases;
mod annotate;
mod fetch;

use std::{
    io::{self, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

use clap::{Parser, Subcommand};
use gtars_refget::store::RefgetStore;
use vrs::dataproxy::{DataProxy, DataProxyError, refget::RefgetDataProxy};
use vrs_utils::translator::AlleleTranslator;

#[derive(Parser)]
#[command(about = "Command-line tools for GA4GH VRS")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Add VRS_Allele_IDs to a VCF, preserving allele order.
    AnnotateVcf {
        /// Plain or gzip/BGZF VCF, or - for stdin.
        input: PathBuf,
        /// Use .gz or .bgz for BGZF output, or - for plain stdout.
        #[arg(short, long, default_value = "-")]
        output: PathBuf,
        /// Only annotate ALT alleles.
        #[arg(long)]
        skip_ref: bool,
        /// Assembly namespace for chromosome aliases.
        #[arg(long, default_value = "GRCh38")]
        assembly: String,
        /// Local Refget store (default ~/.cache/vrs/refget).
        #[arg(long, value_name = "DIR")]
        store: Option<PathBuf>,
    },
    /// Translate a gnomAD expression into a normalized VRS Allele as JSON.
    Translate {
        /// CHROM-POS-REF-ALT, e.g. 19-44908822-C-T.
        expression: String,
        /// Assembly namespace for chromosome aliases.
        #[arg(long, default_value = "GRCh38")]
        assembly: String,
        /// Local Refget store (default ~/.cache/vrs/refget).
        #[arg(long, value_name = "DIR")]
        store: Option<PathBuf>,
    },
    /// Fetch or query sequences in a Refget store.
    Dataproxy {
        /// Local Refget store (default ~/.cache/vrs/refget). Fetch creates it if missing.
        #[arg(long, value_name = "DIR")]
        store: Option<PathBuf>,
        #[command(subcommand)]
        lookup: Lookup,
    },
}

#[derive(Subcommand)]
enum Lookup {
    /// Download one versioned nucleotide RefSeq accession from NCBI and print its GA4GH ID.
    /// Register matching GRCh37 and GRCh38 chromosome aliases automatically.
    Fetch {
        accession: String,
        /// Hide download progress while keeping the GA4GH ID and errors visible.
        #[arg(short, long)]
        quiet: bool,
    },
    /// Print a sequence or a half-open slice.
    Sequence {
        #[arg(value_name = "ID")]
        id: String,
        /// Zero-based inclusive start, defaulting to zero.
        #[arg(long, allow_negative_numbers = true)]
        start: Option<i64>,
        /// Zero-based exclusive end, defaulting to the sequence length.
        #[arg(long, allow_negative_numbers = true)]
        end: Option<i64>,
    },
    /// Print the sequence length in residues.
    Length {
        #[arg(value_name = "ID")]
        id: String,
    },
    /// Print namespace-qualified sequence aliases, one per line.
    Aliases {
        #[arg(value_name = "ID")]
        id: String,
    },
}

fn open_data_proxy(store_dir: &Path) -> Result<RefgetDataProxy, DataProxyError> {
    let store = RefgetStore::open_local(store_dir).map_err(|error| DataProxyError::Backend {
        source: error.into_boxed_dyn_error(),
    })?;
    Ok(RefgetDataProxy::new(store.into_readonly()))
}

fn run(cli: Cli, mut output: impl Write) -> Result<(), Box<dyn std::error::Error>> {
    let store_path = |store: Option<PathBuf>| {
        store
            .or_else(|| std::env::home_dir().map(|home| home.join(".cache/vrs/refget")))
            .ok_or("could not determine home directory, specify --store DIR")
    };
    match cli.command {
        Command::AnnotateVcf {
            input,
            output: dest,
            skip_ref,
            assembly,
            store,
        } => {
            let provider = open_data_proxy(&store_path(store)?)?.with_window_cache(64 * 1024);
            let mut annotator = vrs_utils::annotator::VcfAnnotator::new(&provider);
            annotator.assembly = &assembly;
            annotator.include_ref = !skip_ref;
            annotate::run(&annotator, &input, &dest, &mut output)?;
        }
        Command::Translate {
            expression,
            assembly,
            store,
        } => {
            let provider = open_data_proxy(&store_path(store)?)?;
            let mut translator = AlleleTranslator::new(&provider);
            translator.assembly = &assembly;
            let allele = translator.from_gnomad(&expression)?;
            serde_json::to_writer_pretty(&mut output, &allele)?;
            writeln!(output)?;
        }
        Command::Dataproxy { store, lookup } => {
            let store = store_path(store)?;
            let provider = || open_data_proxy(&store);
            match lookup {
                Lookup::Fetch { accession, quiet } => {
                    writeln!(output, "{}", fetch::ncbi(&store, &accession, quiet)?)?
                }
                Lookup::Sequence { id, start, end } => {
                    writeln!(output, "{}", provider()?.get_sequence(&id, start, end)?)?;
                }
                Lookup::Length { id } => {
                    writeln!(output, "{}", provider()?.get_length(&id)?)?;
                }
                Lookup::Aliases { id } => {
                    let mut aliases = provider()?.get_aliases(&id)?;
                    aliases.sort_unstable();
                    for alias in aliases {
                        writeln!(output, "{alias}")?;
                    }
                }
            }
        }
    }
    output.flush()?;
    Ok(())
}

fn main() -> ExitCode {
    match run(Cli::parse(), io::stdout().lock()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("vrs: {error}");
            ExitCode::FAILURE
        }
    }
}
