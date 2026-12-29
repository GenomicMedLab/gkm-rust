# Genomic Knowledge Models in Rust

This workspace ports the Python Genomic Knowledge Models (GKM) libraries to Rust.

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
| [VRS-Python extras](https://github.com/ga4gh/vrs-python) | `vrs-utils` | :construction: | VCF translation and annotation; additional translation support remains incomplete | :x: |
| [Cat-VRS](https://github.com/ga4gh/cat-vrs-python) | n/a | :x: | not started yet | :x: |
| [VA-Spec](https://github.com/ga4gh/va-spec-python) | n/a | :x: | not started yet | :x: |
| [GKM Bundling](https://github.com/ga4gh/gkm-starter-kit)| n/a | :x: | not started yet | :x: |

The `vrs-cli` crate incorporates commands from the above into a central access point.

## Development

### Schema conformance

Ordinary builds need no schema checkout. Before running tests, initialize
the direct submodules from the repository root. Repeat after pulling changes
to the pins.

```sh
git submodule update --init
cargo test --locked -p gkm-core -p vrs --test schema
```

The private `gkm-test-utils` crate reads the upstream YAML test manifests
and examples from `schemas/gkm-core` (1.3.0) and `schemas/vrs` (2.1.1).
Each model crate maps definitions to Rust types and checks whether
deserialization accepts or rejects each example. Passing these examples
doesn't establish full specification coverage or Python output parity.

GKM-Core 1.3.0 examples include typed MappableConcept objects with aliases
and descriptions, and ConceptSet objects with conceptSetType and IRI
members. Rust accepts these additional inputs while preserving the output
for older inputs that omit those fields.

The release tests check each checkout against the Git index and require
the exact tag named by the crate’s `SPEC_VERSION`. For shallow clones, run
`git submodule foreach 'git fetch --tags origin'` to fetch missing tags.

To upgrade, fetch tags in the relevant submodule and check out the desired
release. Update the crate’s `SPEC_VERSION` and stage the submodule path
with `git add schemas/<repo>` before testing. Check VRS's GKM-Core pin for compatibility. Review manifest changes,
update the expected counts in `gkm-test-utils` and any model mappings,
and run the workspace checks. Update the versions here.

### Workspace checks

Run the same checks as CI from the repository root.

```sh
cargo +stable fmt --all -- --check
cargo +stable clippy --workspace --all-features --all-targets --locked -- -D warnings
cargo +stable test --workspace --all-features --locked
```
