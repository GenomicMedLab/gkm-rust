# Genomic Knowledge Models in Rust

This workspace ports the Python Genomic Knowledge Models (GKM) libraries to Rust.

Everything is very WIP, but results are promising; the first pass at VCF annotation 
achieves a ~50x speedup over comparable Python functions.

## Getting started

Install stable Rust and Cargo with [rustup](https://rustup.rs/). From the
repository root, build the CLI and list its commands.

```sh
cargo build --release --locked -p vrs-cli
./target/release/vrs --help
```

## Example: Translate a variant

Translation and annotation require local reference sequences. The following
example downloads GRCh38 chromosome 19 from NCBI into the default Refget
store at `~/.cache/vrs/refget`, then prints a normalized VRS Allele as JSON.

```sh
./target/release/vrs dataproxy fetch NC_000019.10
./target/release/vrs translate 19-44908822-C-T --assembly GRCh38
```

## Example: Annotate a VCF

Fetch the reference sequence for each chromosome in your input file first.
For a GRCh38 chromosome 19 VCF, reuse the sequence from the example above.

```sh
./target/release/vrs annotate-vcf chr19.vcf.gz --assembly GRCh38 -o annotated.vcf.gz
```

The CLI adds `VRS_Allele_IDs` to the INFO field.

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

Ordinary builds need no schema checkout. From the repository root, run the
first command once after cloning and again after pulling changed pins. It
checks out the commits recorded by this repository. For routine testing,
run only the second command. Avoid `--remote`, which follows upstream branches.

```sh
git submodule update --init --checkout -- schemas/gkm-core schemas/vrs
cargo test --locked -p gkm-core -p vrs --test schema
```

The private `gkm-test-utils` crate reads the upstream YAML test manifests
and examples from `schemas/gkm-core` (1.3.0) and `schemas/vrs` (2.1.1).
Each model crate maps definitions to Rust types and checks whether
deserialization accepts or rejects each example. Passing these examples
doesn't establish full specification coverage or Python output parity.

The release tests check each checkout against the Git index and require
the exact tag named by the crate’s `SPEC_VERSION`. For shallow clones, run
`git submodule foreach 'git fetch --tags origin'` to fetch missing tags.

### Upgrading schema versions

Follow these steps only for an intentional release change. Start with
initialized submodules and a clean working tree, including both submodules.

1. Select the exact upstream release. This example uses the current VRS
   release. Replace `version` with the desired tag and use `repo=gkm-core`
   for a Core upgrade.

   ```sh
   repo=vrs
   version=2.1.1
   git -C "schemas/$repo" fetch --tags origin
   git -C "schemas/$repo" checkout --detach "refs/tags/$version"
   ```

2. Compare the GKM-Core commit required by VRS with the workspace checkout.

   ```sh
   git -C schemas/vrs rev-parse HEAD:submodules/gkm-core
   git -C schemas/gkm-core rev-parse HEAD
   ```

   If the hashes differ, select compatible releases before continuing.
   Repeat step 1 for the other schema as needed.

3. For each changed schema, set `SPEC_VERSION` in `crates/<repo>/src/lib.rs`
   to the exact tag and update the version listed above. Stage each pin
   before testing because the release tests read the Git index.

   ```sh
   git add "schemas/$repo" "crates/$repo/src/lib.rs"
   git diff --cached --submodule=short -- schemas/
   ```

4. Review upstream manifest and fixture changes. Update the expected counts
   in `gkm-test-utils`, register new definitions in each affected crate's
   `tests/schema.rs`, and investigate any validation differences. Run the
   workspace checks below. Commit the pins, constants, tests, model changes,
   and documentation together.

### Workspace checks

Run the same checks as CI from the repository root.

```sh
cargo +stable fmt --all -- --check
cargo +stable clippy --workspace --all-features --all-targets --locked -- -D warnings
cargo +stable test --workspace --all-features --locked
```
