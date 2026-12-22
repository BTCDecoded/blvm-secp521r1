# blvm-secp521r1

[![crates.io](https://img.shields.io/crates/v/blvm-secp521r1.svg)](https://crates.io/crates/blvm-secp521r1)
[![docs.rs](https://docs.rs/blvm-secp521r1/badge.svg)](https://docs.rs/blvm-secp521r1)
[![CI](https://github.com/BTCDecoded/blvm-secp521r1/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/BTCDecoded/blvm-secp521r1/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](./LICENSE)

Pure Rust, `#![no_std]` NIST P-521 (`secp521r1`) for Bitcoin Commons. `no_std` builds forbid unsafe code. Default `std` 64-bit builds embed portable CUDA PTX for batch verify and fall back to CPU when no NVIDIA driver or device is present (`BLVM_P521_GPU=0` opts out).

Two Schnorr schemes share the curve arithmetic. They do not verify each other's signatures.

- **Hashstone / `bip-p521-schnorr`** (`schnorr`): 66-byte `packed66` keys and nonce points, SHAKE256 `libp521/v4` transcripts, 132-byte signatures. Stateless `pubkey_from_secret` / `sign` / `verify`, `SigningKey`, Taproot/HD scalar and pubkey tweaking (`tweak_seckey`, `tweak_pubkey`), prepared `Verifier`, and Pippenger batch verification (`verify_batch`, `verify_batch_with_seed`, `verify_batch_results`).
- **Delving / SHRINCSnet** (`delving`): 66-byte x-only keys with even Y, SHA-512 `"P521Schnorr/challenge"`, 132-byte signatures. `is_valid_pubkey`, `pubkey_from_secret`, `verify`, prepared `Verifier`, and batch verification.
- **ECDH & encodings** (`ecdh`, `encoding`): constant-time SEC 1 §3.3.1 `shared_secret_x`, `packed66` and SEC 1 compressed/uncompressed conversions, and constant-time secret-key validation.

The API is stateless and context-free, matching `blvm-secp256k1`. Core arithmetic depends on `subtle`, `zeroize`, `sha2`, and `sha3`. Default `std` builds also use `libloading` and `miniz_oxide` to load embedded PTX. Consensus verification lives in `blvm-consensus` and calls this crate.

## Features

- `default = ["std"]`
- `alloc`: enables prepared `Verifier` comb tables and Pippenger `verify_batch*` without requiring `std`.
- `gpu`: empty compatibility feature. CUDA batch verify is already compiled into default `std` 64-bit builds and is optional at runtime.
- `default-features = false`: pure `#![no_std]`, zero heap allocations, static `.rodata` generator tables — all core signing, verifying, tweaking, ECDH, and encoding APIs work on stack only.

## Timing

Verification, prepared tables, and batch MSM run in variable time on public data (Straus wNAF, interleaved combs, signed-window Pippenger).

All secret-key, secret-nonce, and ECDH paths run in constant time using a static signed-digit multi-comb, complete Renes–Costello–Batina projective arithmetic (`a = -3`), fixed-schedule scalar reduction, streaming zero-allocation SHAKE256, and `Zeroizing` guards. See [TIMING.md](./TIMING.md).

## Installation

```toml
[dependencies]
blvm-secp521r1 = "0.1"
```

For `#![no_std]` without an allocator:

```toml
[dependencies]
blvm-secp521r1 = { version = "0.1", default-features = false }
```

## License

MIT
