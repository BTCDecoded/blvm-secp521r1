# Timing and constant-time contract

Verification operates on public keys, public points, and messages. Those paths may run in variable time.

Any API that takes a secret key or a secret nonce uses the Montgomery ladder in `ecmult::mul_generator_const`. Scalar bit tests, ladder `cmov` swaps, field normalization, and Jacobian addition/doubling use `subtle` selects. Infinity, equal-point, and inverse-point cases stay on that complete path.

| API | Timing |
|---|---|
| `schnorr::verify` | Variable time. Public data. |
| `delving::verify` | Variable time. Public data. |
| `schnorr::sign` | Secret key and nonce. Montgomery ladder with complete Jacobian ops. |
| `schnorr::pubkey_from_secret` | Secret key. Same ladder as `sign`. |
| `encoding::decode_packed66` | Variable time. Public encoding. |

## Verifying the secret path

Correctness of the secret-path APIs runs in ordinary `cargo test` (`tests/ct_smoke.rs`, `tests/ct_timing.rs`). Statistical timing tests stay `#[ignore]` and need an isolated CPU:

```text
cargo test --release --test ct_timing -- --test-threads=1 --nocapture
taskset -c 0 cargo test --release --test ct_timing -- \
    --test-threads=1 --include-ignored --nocapture
```

Those timing tests use the same Welch + material-effect gate as `blvm-secp256k1`. The small-vs-full-width pool is the gate for leading-zero ladder work. A pass is not a proof of constant-time execution.

