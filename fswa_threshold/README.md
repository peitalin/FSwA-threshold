# `fswa_threshold`

Rust implementation scaffold for:

- “Finally! A Compact Lattice-Based Threshold Signature” (PKC 2025 / ePrint 2025/872)

This crate targets small signer sets (`2P`/`3P`, up to `N ≤ 8`) using the threshold Fiat–Shamir-with-Aborts (FSwA)
construction (commit → reveal → respond) with abort/retry.

## Examples

- `cargo run --example local_sim`
- `cargo run --example bench_local`
- `cargo run --example tcp_2p --features net-tokio`

## Dependency notes

Core (default):

- `blake3`: transcript hashing / domain separation (and optionally an XOF for matrix expansion)
- `rand_core` + `rand_chacha`: RNG (deterministic + seeded)
- `thiserror`: error types
- `zeroize`: best-effort secret wiping
- `subtle` / `constant_time_eq`: constant-time comparisons where practical

Optional features:

- `net-tokio`: `tokio` TCP transport helpers (see `cargo run --example tcp_2p --features net-tokio`).
- `gaussian`: enables the Table 3 (Gaussian) signing backend (`χ_r = χ_z = D_σ`).
- `ntt-concrete` / `ntt-tfhe`: experimental NTT backends (`concrete-ntt` or `tfhe-ntt`).

## Parameter sets

- `fswa_threshold::params::UNIFORM_TABLE4`: Table 4 uniform-only parameters.
- `fswa_threshold::params::GAUSSIAN_TABLE3_QS64`: Table 3 gaussian set targeting `Q_s = 2^64` (`--features gaussian` required for signing).
- `fswa_threshold::params::GAUSSIAN_TABLE3_QS40`: Table 3 gaussian set targeting `Q_s = 2^40` (`--features gaussian` required for signing).
