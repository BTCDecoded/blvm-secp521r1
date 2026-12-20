# blvm-secp521r1

Pure Rust NIST P-521 (`secp521r1`) for Bitcoin Commons.

Two Schnorr schemes share the curve arithmetic. They do not verify each other's signatures.

- **Hashstone / `bip-p521-schnorr`**: 66-byte packed66 keys and nonce points, SHAKE256 `libp521/v4` transcripts, 132-byte signatures. Sign and verify.
- **Delving / SHRINCSnet**: 66-byte x-only keys with even Y, SHA-512 tagged challenge, 132-byte signatures. Verify only.

The API is context-free, matching `blvm-secp256k1`. Consensus verification lives in `blvm-consensus` and calls this crate. Secret-path signing lives here.

## Timing

Verification, parsing, and public-point multiplication may run in variable time.

Signing and public-key derivation use a Montgomery ladder with `subtle` conditional moves. Jacobian addition still branches on the infinity flag, so the secret path is not fully constant-time yet. See [TIMING.md](./TIMING.md).

## Installation

```toml
[dependencies]
blvm-secp521r1 = "0.1"
```

## License

MIT
