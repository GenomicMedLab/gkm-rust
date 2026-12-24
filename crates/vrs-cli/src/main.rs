mod aliases;
mod fetch;

use std::{
    io::{self, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

use clap::{Parser, Subcommand};
use gtars_refget::store::RefgetStore;
use vrs::dataproxy::{DataProxy, DataProxyError, refget::RefgetDataProxy};

#[derive(Parser)]
#[command(about = "Command-line tools for GA4GH VRS")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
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

fn open_data_proxy(store_dir: &Path) -> Result<Box<dyn DataProxy>, DataProxyError> {
    let store = RefgetStore::open_local(store_dir).map_err(|error| DataProxyError::Backend {
        source: error.into_boxed_dyn_error(),
    })?;
    Ok(Box::new(RefgetDataProxy::new(store.into_readonly())))
}

fn run(cli: Cli, mut output: impl Write) -> Result<(), Box<dyn std::error::Error>> {
    match cli.command {
        Command::Dataproxy { store, lookup } => {
            let store = store
                .or_else(|| std::env::home_dir().map(|home| home.join(".cache/vrs/refget")))
                .ok_or("could not determine home directory, specify --store DIR")?;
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
