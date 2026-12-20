//! Hashstone / `bip-p521-schnorr` packed66 signatures.

use zeroize::Zeroize;

use crate::ecmult::{mul_generator_const, mul_s_g_minus_e_p};
use crate::encoding::{decode_packed66_point, encode_packed66};
use crate::hash::{hash_to_scalar, shake256_expand};
use crate::scalar::{Scalar, bytes_lt_n};
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Derive the packed66 public key for `seckey`.
pub fn pubkey_from_secret(seckey: &[u8; ELEMENT_SIZE]) -> Option<[u8; PUBKEY_SIZE]> {
    let d = Scalar::from_bytes(seckey)?;
    if d.is_zero() {
        return None;
    }
    let p = mul_generator_const(&d)?;
    Some(encode_packed66(p))
}

/// Default Hashstone signing. `aux` is 32 bytes; all-zero is acceptable.
pub fn sign(
    message: &[u8],
    seckey: &[u8; ELEMENT_SIZE],
    aux: &[u8; 32],
) -> Option<[u8; SIGNATURE_SIZE]> {
    let mut d = Scalar::from_bytes(seckey)?;
    if d.is_zero() {
        return None;
    }
    let pk = pubkey_from_secret(seckey)?;
    let mask = shake256_expand(b"schnorr/aux", &[aux]);
    let mut t = [0u8; ELEMENT_SIZE];
    for i in 0..ELEMENT_SIZE {
        t[i] = seckey[i] ^ mask[i];
    }
    let mut k = hash_to_scalar(b"schnorr/nonce", &[&t, &pk, message]);
    t.zeroize();
    if k.is_zero() {
        d.zeroize();
        k.zeroize();
        return None;
    }
    let r_pt = mul_generator_const(&k)?;
    let r = encode_packed66(r_pt);
    let e = hash_to_scalar(b"schnorr/challenge", &[&r, &pk, message]);
    let s = k.add(e.mul(d));
    d.zeroize();
    k.zeroize();
    let mut sig = [0u8; SIGNATURE_SIZE];
    sig[..ELEMENT_SIZE].copy_from_slice(&r);
    sig[ELEMENT_SIZE..].copy_from_slice(&s.to_bytes());
    if !verify(message, &sig, &pk) {
        return None;
    }
    Some(sig)
}

/// Verify a Hashstone packed66 signature. Messages of any length are accepted.
pub fn verify(message: &[u8], sig: &[u8], pubkey: &[u8]) -> bool {
    if pubkey.len() != PUBKEY_SIZE || sig.len() != SIGNATURE_SIZE {
        return false;
    }
    let Some(p_pt) = decode_packed66_point(pubkey) else {
        return false;
    };
    let r_bytes = &sig[..ELEMENT_SIZE];
    let Some(_r_pt) = decode_packed66_point(r_bytes) else {
        return false;
    };
    let s_bytes: [u8; ELEMENT_SIZE] = sig[ELEMENT_SIZE..].try_into().expect("132-byte sig");
    if !bytes_lt_n(&s_bytes) {
        return false;
    }
    let s = Scalar::from_bytes(&s_bytes).expect("s < n");
    let e = hash_to_scalar(b"schnorr/challenge", &[r_bytes, pubkey, message]);
    let Some(r_prime) = mul_s_g_minus_e_p(&s, &e, p_pt) else {
        return false;
    };
    encode_packed66(r_prime).as_slice() == r_bytes
}
