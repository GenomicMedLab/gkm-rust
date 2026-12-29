# Genomic Knowledge Models (GKM) in Rust

This project ports the Python GKM libraries to Rust and builds tools on top of them.

## Output parity

Unless explicitly directed otherwise, match the output of the corresponding
Python library so users can migrate to Rust smoothly.

For now, copy test fixtures from the corresponding Python library to verify
parity. The long-term goal is to maintain a shared, language-independent
benchmark in a central repository using YAML or JSON fixtures.

## Core specifications

- **Variation Representation Specification (VRS)** defines how to describe
  and exchange genetic variants.
- **Categorical Variation Representation Specification (Cat-VRS)** defines
  how to describe categories of genetic variants.
- **Variant Annotation Specification (VA-Spec)** defines how to describe
  clinical and experimental genomic knowledge.

## Schema conformance

Treat `schemas/` as read-only during routine work. Run tests directly.
If a required submodule is uninitialized, run
`git submodule update --init --checkout -- schemas/<repo>` for that path only.
If an existing checkout differs from its pin, leave it in place and report
the mismatch. Never use `git submodule update --remote` for setup or tests.

Only change or stage schema pins and `SPEC_VERSION` when the user explicitly
requests a schema version change. Follow the release instructions in README.md.

Read the upstream manifests
through `gkm-test-utils` and register definitions in each crate's schema test.
Keep Python parity fixtures separate and document any differences in behavior.
