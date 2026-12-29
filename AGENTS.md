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
