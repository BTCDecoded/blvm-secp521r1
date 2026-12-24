//! Test, fuzz, and CI helpers for the IFMA and portable verify paths.
//!
//! This module is compiled only with `debug_assertions` or feature
//! `p521-path-test`. Production release builds omit it.

use sha2::{Digest, Sha512};
use std::sync::Mutex;

use crate::ecmult::{mul_generator_const, verify_s_g_minus_e_p_eq_r};
use crate::encoding::encode_packed66;
use crate::group::{lift_x_even, negate_affine};
use crate::hash::delving_challenge;
use crate::scalar::Scalar;
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Host CPUID: `avx512f + avx512vl + avx512ifma`. Independent of the force-portable switch.
pub fn cpu_has_avx512_ifma() -> bool {
    #[cfg(all(feature = "std", target_arch = "x86_64"))]
    {
        crate::field_x86_64::cpu_has_avx512_ifma()
    }
    #[cfg(not(all(feature = "std", target_arch = "x86_64")))]
    {
        false
    }
}

/// Whether the next verify will take the AVX-512 IFMA engine.
pub fn ifma_path_active() -> bool {
    #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
    {
        crate::field_x86_64::has_avx512_ifma()
    }
    #[cfg(not(all(feature = "std", target_arch = "x86_64", has_stable_avx512)))]
    {
        false
    }
}

/// Serializes path switches. `cargo test` runs integration tests in parallel,
/// and the IFMA/portable override is process-global.
static PATH_LOCK: Mutex<()> = Mutex::new(());

/// Force the portable 9×58 path (`true`) or allow IFMA when the CPU has it (`false`).
pub fn set_force_portable(force: bool) {
    #[cfg(all(
        feature = "std",
        target_arch = "x86_64",
        has_stable_avx512,
        any(debug_assertions, feature = "p521-path-test")
    ))]
    {
        crate::field_x86_64::set_force_portable(force);
    }
    #[cfg(not(all(
        feature = "std",
        target_arch = "x86_64",
        has_stable_avx512,
        any(debug_assertions, feature = "p521-path-test")
    )))]
    {
        let _ = force;
    }
}

/// Run `f` on the portable path or the IFMA path, holding the process-wide switch.
pub fn with_path<R>(force_portable: bool, f: impl FnOnce() -> R) -> R {
    let _guard = PATH_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    set_force_portable(force_portable);
    let out = f();
    set_force_portable(false);
    out
}

/// Check `s·G − e·P == R` on the currently selected path. Used for `e = 0`.
pub fn verify_equation(
    s: &[u8; 66],
    e: &[u8; 66],
    p_packed: &[u8; 66],
    r_packed: &[u8; 66],
) -> bool {
    let Some(s) = Scalar::from_bytes(s) else {
        return false;
    };
    let Some(e) = Scalar::from_bytes(e) else {
        return false;
    };
    let Some(p) = crate::encoding::decode_packed66_point(p_packed) else {
        return false;
    };
    let Some(r) = crate::encoding::decode_packed66_point(r_packed) else {
        return false;
    };
    verify_s_g_minus_e_p_eq_r(&s, &e, p, r)
}

/// Packed66 encodings of `G` and `s·G` for equation tests.
pub fn generator_packed() -> [u8; 66] {
    encode_packed66(crate::group::generator())
}

/// `k·G` as packed66, or `None` if `k` is zero or not canonical.
pub fn mul_generator_packed(k: &[u8; 66]) -> Option<[u8; 66]> {
    let k = Scalar::from_bytes(k)?;
    if k.is_zero() {
        return None;
    }
    Some(encode_packed66(mul_generator_const(&k)?))
}

/// Negate a packed66 point (flip Y parity). `None` if the encoding is invalid.
pub fn negate_packed66(enc: &[u8; 66]) -> Option<[u8; 66]> {
    let p = crate::encoding::decode_packed66_point(enc)?;
    Some(encode_packed66(negate_affine(p)))
}

/// Deterministic Delving signer for differential tests. Not a production API.
pub fn delving_sign(
    message: &[u8],
    seckey: &[u8; ELEMENT_SIZE],
    aux: &[u8; 32],
) -> Option<([u8; PUBKEY_SIZE], [u8; SIGNATURE_SIZE])> {
    let mut d = Scalar::from_bytes(seckey)?;
    if d.is_zero() {
        return None;
    }
    let mut p = mul_generator_const(&d)?;
    if p.y.is_odd() {
        d = d.negate();
        p = negate_affine(p);
    }
    let pk = p.x.to_bytes();

    let mut nonce_in = [0u8; 66 + 66 + 32];
    nonce_in[..66].copy_from_slice(&d.to_bytes());
    nonce_in[66..132].copy_from_slice(&pk);
    nonce_in[132..].copy_from_slice(aux);
    let mut hasher = Sha512::new();
    hasher.update(nonce_in);
    hasher.update(message);
    let digest = hasher.finalize();
    let mut k_bytes = [0u8; 66];
    k_bytes[2..].copy_from_slice(&digest);
    let mut k = Scalar::reduce_bytes(&k_bytes);
    if k.is_zero() {
        k = Scalar::ONE;
    }
    let mut r_pt = mul_generator_const(&k)?;
    if r_pt.y.is_odd() {
        k = k.negate();
        r_pt = negate_affine(r_pt);
    }
    let r = r_pt.x.to_bytes();
    let e = Scalar::from_bytes_unchecked(&delving_challenge(&r, &pk, message));
    let s = k.add(e.mul(d));
    let mut sig = [0u8; SIGNATURE_SIZE];
    sig[..ELEMENT_SIZE].copy_from_slice(&r);
    sig[ELEMENT_SIZE..].copy_from_slice(&s.to_bytes());
    let _ = lift_x_even(&pk)?;
    Some((pk, sig))
}
