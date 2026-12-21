# Timing and constant-time contract

Verification, batch multi-scalar multiplication, prepared table construction, and public-point parsing operate on public data and run in variable time.

All secret-key, secret-nonce, and ECDH paths run in constant time with fixed schedules, zero secret-dependent branches, zero secret-indexed memory accesses, and zero heap allocations:

- **Fixed-base `k·G`** (`ecmult::mul_generator_const`): signed-digit multi-comb (`B = 11, T = 6, S = 8`, 528 bits) over a static `.rodata` table with a full 32-entry `subtle::ConditionallySelectable` scan per block and complete Renes–Costello–Batina (2015, ePrint 2015/1060) projective addition/doubling for `a = -3`. Zero special cases for infinity, doubling, or inverses.
- **Variable-base `k·P`** (`ecmult::mul_point_const`, used by `ecdh::shared_secret_x`): 4-bit signed Booth window with full 8-entry `subtle` scans and complete Renes–Costello–Batina projective arithmetic.
- **Scalar arithmetic** (`scalar.rs`): constant-time `from_bytes`, single-fold fixed-schedule `reduce_bytes`, branchless `add`, `negate`, `half`, `mul`, and `to_bytes`.
- **Transcript hashing & secret hygiene** (`hash.rs`, `schnorr.rs`, `ecdh.rs`): streaming zero-allocation `Shake256` (secret nonce material never enters the heap); secret scalars, masks, and XORed keys are wrapped in `zeroize::Zeroizing` (and `SigningKey` zeroizes on `Drop`). `schnorr::sign` and `SigningKey::sign` self-verify every signature through the independent variable-time wNAF Jacobian path before returning.

| API | Timing |
|---|---|
| `schnorr::pubkey_from_secret` | Constant time. Static signed-digit comb + complete projective ops. |
| `schnorr::sign` / `SigningKey::sign` | Secret path constant time; fault self-verify on public `(R, s, P)` is variable time. |
| `schnorr::tweak_seckey` | Constant time scalar arithmetic. |
| `delving::pubkey_from_secret` | Constant time. Same comb as `schnorr::pubkey_from_secret`. |
| `ecdh::shared_secret_x` | Constant time. 4-bit signed window + complete projective ops. |
| `encoding::is_valid_seckey` | Constant time scalar range check (`1..n`). |
| `schnorr::verify` / `Verifier::verify` / `verify_batch*` | Variable time. Public data. |
| `delving::verify` / `Verifier::verify` / `verify_batch*` | Variable time. Public data. |
| `schnorr::tweak_pubkey` / `encoding::*` point codecs | Variable time. Public encodings. |

## Verifying the secret path

Correctness of the secret-path APIs runs in ordinary `cargo test` (`tests/ct_smoke.rs`, `tests/ct_timing.rs`). Statistical timing tests stay `#[ignore]` and need an isolated CPU, matching `blvm-secp256k1`:

```text
cargo test --release --test ct_timing -- --test-threads=1 --nocapture
taskset -c 0 cargo test --release --test ct_timing -- \
    --test-threads=1 --include-ignored --nocapture
```

The timing suite covers two-pool and small-vs-full-width gates for `pubkey_from_secret`, `sign`, and `ecdh::shared_secret_x` using the same Welch + material-effect threshold (`|t| < 4.5`) as `blvm-secp256k1`. A pass is not a formal proof of constant-time execution.
