//! Delving / SHRINCSnet x-only SHA-512 Schnorr verification.

use crate::ecmult::mul_s_g_minus_e_p_bytes;
use crate::field::FieldElement;
use crate::group::lift_x_even;
use crate::hash::delving_challenge;
use crate::scalar::bytes_lt_n;
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Whether `pubkey` is a valid 66-byte big-endian X coordinate on P-521.
pub fn is_valid_pubkey(pubkey: &[u8]) -> bool {
    pubkey.len() == PUBKEY_SIZE && lift_x_even(pubkey).is_some()
}

/// Verify a Delving Schnorr signature `(r || s)` under an x-only even-Y key.
pub fn verify(message: &[u8], sig: &[u8], pubkey: &[u8]) -> bool {
    if pubkey.len() != PUBKEY_SIZE || sig.len() != SIGNATURE_SIZE {
        return false;
    }
    let Some(p_pt) = lift_x_even(pubkey) else {
        return false;
    };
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
    let e = delving_challenge(r_bytes, pubkey, message);
    let s = crate::scalar::Scalar::from_bytes_unchecked(&s_bytes);
    let Some(r_pt) = mul_s_g_minus_e_p_bytes(&s, &e, p_pt) else {
        return false;
    };
    if r_pt.y.is_odd() {
        return false;
    }
    r_pt.x.to_bytes().as_slice() == r_bytes
}
