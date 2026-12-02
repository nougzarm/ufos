# UFOs Library

A Rust implementation of the **UFOs** (*Unbalanced Frobenius Oil and Vinegar with Schedule*) post-quantum multivariate signature scheme, based on the paper:  
👉 [IACR Cryptology ePrint Archive: Report 2026/1607](https://eprint.iacr.org/2026/1607)

## ⚠️ Warning

This implementation is experimental and **does not yet have the necessary status for production use!** Side-channel protections (such as constant-time Gaussian elimination and memory zeroization) are still under development. Use it at your own risk.

## Overview

This library implements the algebraic structures and cryptographic primitives of UFOs from scratch:

- **Prime Field ($\mathbb{F}_p$) & Extension Field ($\mathbb{F}_{p^e}$):** Modular arithmetic (with lazy-initialized precomputed Frobenius automorphism tables and Itoh-Tsujii inversion).
- **Linear Algebra:** Matrix operations and linear system solving over finite fields.
- **Parameter Sets:** Built-in configurations for:
  - **Level I:** $p = 31, e = 61$ ($o = m = 1, v = 4, l = 5$)
  - **Level III:** $p = 61, e = 89$ ($o = m = 1, v = 4, l = 5$)
  - **Level V:** $p = 61, e = 127$ ($o = m = 1, v = 4, l = 5$)

## Usage

### Run Tests
It is recommended to run the test suite in `--release` mode:
```bash
cargo test --release
```

### Run Benchmarks
Benchmarks are powered by [Criterion.rs](https://github.com/bheisler/criterion.rs):
```bash
cargo bench
```

## Benchmarks

Measured with Criterion.rs on Apple Silicon M4 for **Level I** (`p = 31, e = 61, o = 1, v = 4, l = 5`), including seed expansion (`Shake256`) and hashing:

Measured with Criterion.rs on Apple Silicon M4, including seed expansion (`Shake256`) and message hashing ($o = m = 1, v = 4, l = 5$):

| Security Level | KeyGen (median) | Sign (median) | Verify (median) |
| :--- | :---: | :---: | :---: |
| **Level I** | 231.62 µs | 887.65 µs | 242.50 µs |
| **Level III** | 231.21 µs | 1.72 ms | 245.74 µs |
| **Level V** | 380.58 µs | 3.78 ms | 408.48 µs |
