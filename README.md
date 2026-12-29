# Genomic Knowledge Models in Rust

This workspace ports the Python Genomic Knowledge Models (GKM) libraries to
Rust. The current focus is the GA4GH Variation Representation Specification
(VRS), with a goal of matching the Python libraries' outputs.

The `vrs` command-line tool translates gnomAD variant expressions into
normalized VRS Alleles, annotates VCF files with VRS identifiers, and manages
local reference sequences.

## Getting started

Install stable Rust and Cargo with [rustup](https://rustup.rs/). From the
repository root, build the CLI and list its commands.

```sh
cargo build --release --locked -p vrs-cli
./target/release/vrs --help
```

## Translate a variant

Translation and annotation require local reference sequences. The following
example downloads GRCh38 chromosome 19 from NCBI into the default Refget
store at `~/.cache/vrs/refget`, then prints a normalized VRS Allele as JSON.

```sh
./target/release/vrs dataproxy fetch NC_000019.10
./target/release/vrs translate 19-44908822-C-T --assembly GRCh38
```

## Annotate a VCF

Fetch the reference sequence for each chromosome in your input file first.
For a GRCh38 chromosome 19 VCF, reuse the sequence from the example above.

```sh
./target/release/vrs annotate-vcf chr19.vcf.gz --assembly GRCh38 -o annotated.vcf.gz
```

The CLI adds `VRS_Allele_IDs` to the INFO field. Use `--skip-ref` to annotate
only alternate alleles.

## Workspace

| Crate | Purpose |
| --- | --- |
| [bioutils](crates/bioutils) | Sequence, coordinate, and genome assembly utilities |
| [gkm-core](crates/gkm-core) | Shared models and identifiers |
| [vrs](crates/vrs) | VRS models and algorithms |
| [vrs-utils](crates/vrs-utils) | Variant translation and annotation |
| [vrs-cli](crates/vrs-cli) | The `vrs` command-line tool |

## Development progress

The table lists features implemented so far. Validation means confirming
that Rust and Python produce matching outputs for the same inputs.

| Python repository | Rust crate | Implementation | Details | Validation status |
| --- | --- | --- | --- | --- |
| [bioutils](https://github.com/biocommons/bioutils) | `bioutils` | :white_check_mark: | 1-to-1 Python module to Rust port | :x: |
| [GKM-Core](https://github.com/ga4gh/vrs-python) | `gkm-core` | :white_check_mark: | Serde-based schema objects | :x: |
| [VRS-Python](https://github.com/ga4gh/vrs-python) | `vrs` | :white_check_mark: | Serde-based schema objects and normalization tooling | :x: |
| [VRS-Python extras](https://github.com/ga4gh/vrs-python) | `vrs-utils` | :construction: | VCF translation and annotation | :x: |
| [Cat-VRS](https://github.com/ga4gh/cat-vrs-python) | n/a | :x: | not started yet | :x: |
| [VA-Spec](https://github.com/ga4gh/va-spec-python) | n/a | :x: | not started yet | :x: |
| [GKM Bundling](https://github.com/ga4gh/gkm-starter-kit)| n/a | :x: | not started yet | :x: |

The `vrs-cli` crate incorporates commands from the above into a central access point.

## Development

Run the same checks as CI from the repository root.

```sh
cargo +stable fmt --all -- --check
cargo +stable clippy --workspace --all-features --all-targets --locked -- -D warnings
cargo +stable test --workspace --all-features --locked
```
