//! Delving / SHRINCSnet x-only SHA-512 Schnorr verification and key derivation.

#[cfg(feature = "alloc")]
use alloc::collections::BTreeMap;
#[cfg(feature = "alloc")]
use alloc::vec;
#[cfg(feature = "alloc")]
use alloc::vec::Vec;
use zeroize::Zeroizing;

#[cfg(feature = "alloc")]
use crate::ecmult::{PreparedComb, ecmult_multi};
use crate::ecmult::{mul_generator_const, mul_s_g_minus_e_p_bytes};
use crate::field::FieldElement;
use crate::group::lift_x_even;
#[cfg(feature = "alloc")]
use crate::group::negate_affine;
use crate::hash::delving_challenge;
#[cfg(feature = "alloc")]
use crate::hash::{batch_weight_reader, next_batch_weight};
use crate::scalar::{Scalar, bytes_lt_n};
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Whether `pubkey` is a valid 66-byte big-endian X coordinate on P-521.
pub fn is_valid_pubkey(pubkey: &[u8]) -> bool {
    pubkey.len() == PUBKEY_SIZE && lift_x_even(pubkey).is_some()
}

/// Derive the 66-byte x-only Delving public key for `seckey` (`1..n`).
///
/// The x-only representation corresponds to the unique even-Y curve point with
/// X coordinate `x(seckey · G)`.
pub fn pubkey_from_secret(seckey: &[u8; ELEMENT_SIZE]) -> Option<[u8; PUBKEY_SIZE]> {
    let d = Zeroizing::new(Scalar::from_bytes(seckey)?);
    if d.is_zero() {
        return None;
    }
    let p = mul_generator_const(&d)?;
    Some(p.x.to_bytes())
}

/// Verify a Delving Schnorr signature `(r || s)` under an x-only even-Y key.
pub fn verify(message: &[u8], sig: &[u8], pubkey: &[u8]) -> bool {
    if pubkey.len() != PUBKEY_SIZE || sig.len() != SIGNATURE_SIZE {
        return false;
    }
    let r_bytes = &sig[..ELEMENT_SIZE];
    let s_bytes: [u8; ELEMENT_SIZE] = match sig[ELEMENT_SIZE..].try_into() {
        Ok(b) => b,
        Err(_) => return false,
    };
    if FieldElement::from_bytes(r_bytes).is_none() {
        return false;
    }
    if !bytes_lt_n(&s_bytes) {
        return false;
    }
    let Some(p_pt) = lift_x_even(pubkey) else {
        return false;
    };
    let e = delving_challenge(r_bytes, pubkey, message);
    let s = Scalar::from_bytes_unchecked(&s_bytes);
    let Some(r_pt) = mul_s_g_minus_e_p_bytes(&s, &e, p_pt) else {
        return false;
    };
    if r_pt.y.is_odd() {
        return false;
    }
    r_pt.x.to_bytes().as_slice() == r_bytes
}

/// Prepared Delving verifier for repeated verification under one x-only public key.
#[cfg(feature = "alloc")]
#[derive(Clone, Debug)]
pub struct Verifier {
    pubkey: [u8; PUBKEY_SIZE],
    neg_p_comb: PreparedComb,
}

#[cfg(feature = "alloc")]
impl Verifier {
    /// Validate an x-only Delving public key and precompute its comb table.
    pub fn from_pubkey(pubkey: &[u8]) -> Option<Self> {
        let p_pt = lift_x_even(pubkey)?;
        let pk: [u8; PUBKEY_SIZE] = pubkey.try_into().ok()?;
        let neg_p_comb = PreparedComb::build(negate_affine(p_pt));
        Some(Verifier {
            pubkey: pk,
            neg_p_comb,
        })
    }

    /// Canonical 66-byte x-only public key bytes.
    #[inline]
    pub fn pubkey(&self) -> &[u8; PUBKEY_SIZE] {
        &self.pubkey
    }

    /// Verify a Delving Schnorr signature under this key.
    pub fn verify(&self, message: &[u8], sig: &[u8]) -> bool {
        if sig.len() != SIGNATURE_SIZE {
            return false;
        }
        let r_bytes = &sig[..ELEMENT_SIZE];
        let s_bytes: [u8; ELEMENT_SIZE] = sig[ELEMENT_SIZE..].try_into().expect("132-byte sig");
        if FieldElement::from_bytes(r_bytes).is_none() || !bytes_lt_n(&s_bytes) {
            return false;
        }
        let e = delving_challenge(r_bytes, &self.pubkey, message);
        let s = Scalar::from_bytes_unchecked(&s_bytes);
        let e_sc = Scalar::from_bytes_unchecked(&e);
        let Some(r_pt) = self.neg_p_comb.mul_s_g_plus_e_q(&s, &e_sc) else {
            return false;
        };
        if r_pt.y.is_odd() {
            return false;
        }
        r_pt.x.to_bytes().as_slice() == r_bytes
    }
}

/// Batch-verify Delving x-only Schnorr signatures using Pippenger MSM and
/// 256-bit SHAKE256 weights bound to the full batch transcript.
#[cfg(feature = "alloc")]
pub fn verify_batch(messages: &[&[u8]], sigs: &[&[u8]], pubkeys: &[&[u8]]) -> bool {
    verify_batch_with_seed(messages, sigs, pubkeys, &[0u8; 32])
}

/// Like [`verify_batch`], mixing a caller-supplied 32-byte random `seed`.
#[cfg(feature = "alloc")]
pub fn verify_batch_with_seed(
    messages: &[&[u8]],
    sigs: &[&[u8]],
    pubkeys: &[&[u8]],
    seed: &[u8; 32],
) -> bool {
    let n = messages.len();
    if sigs.len() != n || pubkeys.len() != n {
        return false;
    }
    if n == 0 {
        return true;
    }
    if let Some(results) = crate::gpu::try_delving_verify_batch(messages, sigs, pubkeys) {
        return results.iter().all(|&ok| ok);
    }
    if n == 1 {
        return verify(messages[0], sigs[0], pubkeys[0]);
    }

    let mut reader = batch_weight_reader(b"delving", seed, messages, sigs, pubkeys);

    let mut g_scalar = Scalar::ZERO;
    let mut pk_map: BTreeMap<[u8; PUBKEY_SIZE], usize> = BTreeMap::new();
    let mut points = Vec::with_capacity(2 * n);
    let mut scalars = Vec::with_capacity(2 * n);

    for i in 0..n {
        let pk_slice = pubkeys[i];
        let sig_slice = sigs[i];
        if pk_slice.len() != PUBKEY_SIZE || sig_slice.len() != SIGNATURE_SIZE {
            return false;
        }
        let r_bytes = &sig_slice[..ELEMENT_SIZE];
        let s_bytes: [u8; ELEMENT_SIZE] = sig_slice[ELEMENT_SIZE..].try_into().expect("132-byte");
        if !bytes_lt_n(&s_bytes) {
            return false;
        }
        let s = Scalar::from_bytes_unchecked(&s_bytes);
        let Some(r_pt) = lift_x_even(r_bytes) else {
            return false;
        };

        let pk_arr: [u8; PUBKEY_SIZE] = pk_slice.try_into().expect("66-byte pk");
        let pk_idx = if let Some(&idx) = pk_map.get(&pk_arr) {
            idx
        } else {
            let Some(p_pt) = lift_x_even(pk_slice) else {
                return false;
            };
            let idx = points.len();
            points.push(p_pt);
            scalars.push(Scalar::ZERO);
            pk_map.insert(pk_arr, idx);
            idx
        };

        let e_bytes = delving_challenge(r_bytes, pk_slice, messages[i]);
        let e = Scalar::from_bytes_unchecked(&e_bytes);
        let a = if i == 0 {
            Scalar::ONE
        } else {
            next_batch_weight(&mut reader)
        };

        // Use `(+a) * (-R)` so `a` stays 256-bit and Pippenger skips upper windows.
        g_scalar = g_scalar.add(a.mul(s));
        scalars[pk_idx] = scalars[pk_idx].add(a.mul(e).negate());
        points.push(negate_affine(r_pt));
        scalars.push(a);
    }

    ecmult_multi(&g_scalar, &scalars, &points).is_infinity()
}

/// Batch-verify Delving signatures and return per-signature booleans.
#[cfg(feature = "alloc")]
pub fn verify_batch_results(messages: &[&[u8]], sigs: &[&[u8]], pubkeys: &[&[u8]]) -> Vec<bool> {
    let n = messages.len();
    if sigs.len() != n || pubkeys.len() != n {
        return Vec::new();
    }
    if n == 0 {
        return Vec::new();
    }
    if let Some(results) = crate::gpu::try_delving_verify_batch(messages, sigs, pubkeys) {
        return results;
    }
    let mut results = vec![false; n];
    bisect_batch(messages, sigs, pubkeys, &mut results);
    results
}

#[cfg(feature = "alloc")]
fn bisect_batch(messages: &[&[u8]], sigs: &[&[u8]], pubkeys: &[&[u8]], out: &mut [bool]) {
    let n = messages.len();
    if n == 0 {
        return;
    }
    if n <= 3 {
        for i in 0..n {
            out[i] = verify(messages[i], sigs[i], pubkeys[i]);
        }
        return;
    }
    if verify_batch(messages, sigs, pubkeys) {
        out.fill(true);
        return;
    }
    let mid = n / 2;
    bisect_batch(
        &messages[..mid],
        &sigs[..mid],
        &pubkeys[..mid],
        &mut out[..mid],
    );
    bisect_batch(
        &messages[mid..],
        &sigs[mid..],
        &pubkeys[mid..],
        &mut out[mid..],
    );
}
