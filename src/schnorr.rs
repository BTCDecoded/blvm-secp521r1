//! Hashstone / `bip-p521-schnorr` packed66 signatures.

#[cfg(feature = "alloc")]
use alloc::collections::BTreeMap;
#[cfg(feature = "alloc")]
use alloc::vec;
#[cfg(feature = "alloc")]
use alloc::vec::Vec;
use zeroize::{Zeroize, Zeroizing};

#[cfg(feature = "alloc")]
use crate::ecmult::{PreparedComb, ecmult_multi};
use crate::ecmult::{mul_generator, mul_generator_const, mul_s_g_minus_e_p};
use crate::encoding::{decode_packed66_point, encode_packed66, is_canonical_packed66_syntax};
#[cfg(feature = "alloc")]
use crate::group::negate_affine;
use crate::group::{Affine, Jacobian};
#[cfg(feature = "alloc")]
use crate::hash::{batch_weight_reader, next_batch_weight};
use crate::hash::{hash_to_scalar, shake256_expand};
use crate::scalar::Scalar;
#[cfg(feature = "alloc")]
use crate::scalar::bytes_lt_n;
use crate::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE};

/// Derive the packed66 public key for `seckey`.
pub fn pubkey_from_secret(seckey: &[u8; ELEMENT_SIZE]) -> Option<[u8; PUBKEY_SIZE]> {
    let d = Zeroizing::new(Scalar::from_bytes(seckey)?);
    if d.is_zero() {
        return None;
    }
    let p = mul_generator_const(&d)?;
    Some(encode_packed66(p))
}

fn sign_with_cached_pk(
    message: &[u8],
    seckey: &[u8; ELEMENT_SIZE],
    d: &Scalar,
    pk: &[u8; PUBKEY_SIZE],
    p_pt: Affine,
    aux: &[u8; 32],
    #[cfg(feature = "alloc")] comb: Option<&PreparedComb>,
) -> Option<[u8; SIGNATURE_SIZE]> {
    let mask = Zeroizing::new(shake256_expand(b"schnorr/aux", &[aux]));
    let mut t = Zeroizing::new([0u8; ELEMENT_SIZE]);
    for i in 0..ELEMENT_SIZE {
        t[i] = seckey[i] ^ mask[i];
    }
    let k = Zeroizing::new(hash_to_scalar(b"schnorr/nonce", &[&t[..], pk, message]));
    if k.is_zero() {
        return None;
    }
    let r_pt = mul_generator_const(&k)?;
    let r = encode_packed66(r_pt);
    let e = hash_to_scalar(b"schnorr/challenge", &[&r, pk, message]);
    let s = k.add(e.mul(*d));
    let mut sig = [0u8; SIGNATURE_SIZE];
    sig[..ELEMENT_SIZE].copy_from_slice(&r);
    sig[ELEMENT_SIZE..].copy_from_slice(&s.to_bytes());
    // Fault-injection self-verification before releasing any signature.
    // A reused signing key checks with its prepared comb; one-shot sign keeps
    // the wNAF path so it does not pay for a table build.
    let e_check = hash_to_scalar(b"schnorr/challenge", &[&r, pk, message]);
    #[cfg(feature = "alloc")]
    let r_check = match comb {
        Some(comb) => comb.mul_s_g_plus_e_q(&s, &e_check)?,
        None => mul_s_g_minus_e_p(&s, &e_check, p_pt)?,
    };
    #[cfg(not(feature = "alloc"))]
    let r_check = mul_s_g_minus_e_p(&s, &e_check, p_pt)?;
    if encode_packed66(r_check) != r {
        return None;
    }
    Some(sig)
}

/// Default Hashstone signing. `aux` is 32 bytes; all-zero is acceptable.
pub fn sign(
    message: &[u8],
    seckey: &[u8; ELEMENT_SIZE],
    aux: &[u8; 32],
) -> Option<[u8; SIGNATURE_SIZE]> {
    let d = Zeroizing::new(Scalar::from_bytes(seckey)?);
    if d.is_zero() {
        return None;
    }
    let p_pt = mul_generator_const(&d)?;
    let pk = encode_packed66(p_pt);
    sign_with_cached_pk(
        message,
        seckey,
        &d,
        &pk,
        p_pt,
        aux,
        #[cfg(feature = "alloc")]
        None,
    )
}

/// Verify a Hashstone packed66 signature. Messages of any length are accepted.
pub fn verify(message: &[u8], sig: &[u8], pubkey: &[u8]) -> bool {
    if pubkey.len() != PUBKEY_SIZE || sig.len() != SIGNATURE_SIZE {
        return false;
    }
    let r_bytes = &sig[..ELEMENT_SIZE];
    if !is_canonical_packed66_syntax(r_bytes) {
        return false;
    }
    let s_bytes: [u8; ELEMENT_SIZE] = sig[ELEMENT_SIZE..].try_into().expect("132-byte sig");
    let Some(s) = Scalar::from_bytes(&s_bytes) else {
        return false;
    };
    let Some(p_pt) = decode_packed66_point(pubkey) else {
        return false;
    };
    let e = hash_to_scalar(b"schnorr/challenge", &[r_bytes, pubkey, message]);
    let Some(r_prime) = mul_s_g_minus_e_p(&s, &e, p_pt) else {
        return false;
    };
    // Because `r_prime` is a valid curve point, `encode_packed66(r_prime) == r_bytes`
    // implies `r_bytes` is a canonical on-curve packed66 point equal to `r_prime`.
    encode_packed66(r_prime).as_slice() == r_bytes
}

/// Add a scalar tweak `tweak` (`< n`) to `seckey`: `d' = (d + tweak) mod n`.
///
/// Returns `None` if `seckey` is not in `1..n`, `tweak >= n`, or `d' == 0`.
pub fn tweak_seckey(
    seckey: &[u8; ELEMENT_SIZE],
    tweak: &[u8; ELEMENT_SIZE],
) -> Option<[u8; ELEMENT_SIZE]> {
    let d = Zeroizing::new(Scalar::from_bytes(seckey)?);
    if d.is_zero() {
        return None;
    }
    let t = Zeroizing::new(Scalar::from_bytes(tweak)?);
    let out = Zeroizing::new(d.add(*t));
    if out.is_zero() {
        return None;
    }
    Some(out.to_bytes())
}

/// Add `tweak · G` to a packed66 public key `P`: `P' = P + tweak · G`.
///
/// Returns `None` if `pubkey` is invalid, `tweak >= n`, or `P' == O`.
pub fn tweak_pubkey(pubkey: &[u8], tweak: &[u8; ELEMENT_SIZE]) -> Option<[u8; PUBKEY_SIZE]> {
    let p_pt = decode_packed66_point(pubkey)?;
    let t = Scalar::from_bytes(tweak)?;
    if t.is_zero() {
        return Some(encode_packed66(p_pt));
    }
    let tg = mul_generator(&t)?;
    let sum = Jacobian::from_affine(p_pt).add_affine_var(tg).to_affine()?;
    Some(encode_packed66(sum))
}

/// Signing key with cached public key and automatic zeroization on drop.
///
/// Produces bit-identical signatures to [`sign`] while avoiding repeated
/// public-key derivation across multiple messages. With `alloc`, construction
/// also builds the prepared verification table used by the self-check.
pub struct SigningKey {
    seckey: [u8; ELEMENT_SIZE],
    scalar: Scalar,
    pubkey: [u8; PUBKEY_SIZE],
    p_pt: Affine,
    #[cfg(feature = "alloc")]
    comb: PreparedComb,
}

impl Drop for SigningKey {
    fn drop(&mut self) {
        self.seckey.zeroize();
        self.scalar.zeroize();
    }
}

impl SigningKey {
    /// Construct a signing key from canonical 66-byte big-endian secret bytes (`1..n`).
    pub fn from_bytes(seckey: &[u8; ELEMENT_SIZE]) -> Option<Self> {
        let scalar = Scalar::from_bytes(seckey)?;
        if scalar.is_zero() {
            return None;
        }
        let p_pt = mul_generator_const(&scalar)?;
        let pubkey = encode_packed66(p_pt);
        Some(SigningKey {
            seckey: *seckey,
            scalar,
            pubkey,
            p_pt,
            #[cfg(feature = "alloc")]
            comb: PreparedComb::build(negate_affine(p_pt)),
        })
    }

    /// Cached 66-byte packed66 public key.
    #[inline]
    pub fn public_key(&self) -> &[u8; PUBKEY_SIZE] {
        &self.pubkey
    }

    /// Sign `message` with 32-byte `aux` entropy (bit-identical to [`sign`]).
    pub fn sign(&self, message: &[u8], aux: &[u8; 32]) -> Option<[u8; SIGNATURE_SIZE]> {
        sign_with_cached_pk(
            message,
            &self.seckey,
            &self.scalar,
            &self.pubkey,
            self.p_pt,
            aux,
            #[cfg(feature = "alloc")]
            Some(&self.comb),
        )
    }

    /// Derive a tweaked signing key `d' = (d + tweak) mod n`.
    pub fn tweak_add(&self, tweak: &[u8; ELEMENT_SIZE]) -> Option<Self> {
        let next = Zeroizing::new(tweak_seckey(&self.seckey, tweak)?);
        Self::from_bytes(&next)
    }
}

/// Prepared Hashstone verifier for repeated verification under one public key.
///
/// Precomputes a signed-digit multi-comb table for `-P` (using 1 batch
/// inversion) and interleaves it with the static `G` comb so verification runs
/// in 7 doublings instead of 521.
#[cfg(feature = "alloc")]
#[derive(Clone, Debug)]
pub struct Verifier {
    pubkey: [u8; PUBKEY_SIZE],
    neg_p_comb: PreparedComb,
}

#[cfg(feature = "alloc")]
impl Verifier {
    /// Validate `pubkey` and precompute its verification comb table.
    pub fn from_pubkey(pubkey: &[u8]) -> Option<Self> {
        let p_pt = decode_packed66_point(pubkey)?;
        let pk: [u8; PUBKEY_SIZE] = pubkey.try_into().ok()?;
        let neg_p_comb = PreparedComb::build(negate_affine(p_pt));
        Some(Verifier {
            pubkey: pk,
            neg_p_comb,
        })
    }

    /// Canonical packed66 public key bytes.
    #[inline]
    pub fn pubkey(&self) -> &[u8; PUBKEY_SIZE] {
        &self.pubkey
    }

    /// Verify a Hashstone packed66 signature under this key.
    pub fn verify(&self, message: &[u8], sig: &[u8]) -> bool {
        if sig.len() != SIGNATURE_SIZE {
            return false;
        }
        let r_bytes = &sig[..ELEMENT_SIZE];
        if !is_canonical_packed66_syntax(r_bytes) {
            return false;
        }
        let s_bytes: [u8; ELEMENT_SIZE] = sig[ELEMENT_SIZE..].try_into().expect("132-byte sig");
        let Some(s) = Scalar::from_bytes(&s_bytes) else {
            return false;
        };
        let e = hash_to_scalar(b"schnorr/challenge", &[r_bytes, &self.pubkey, message]);
        let Some(r_prime) = self.neg_p_comb.mul_s_g_plus_e_q(&s, &e) else {
            return false;
        };
        encode_packed66(r_prime).as_slice() == r_bytes
    }
}

/// Batch-verify Hashstone packed66 signatures using Pippenger multi-scalar
/// multiplication and 256-bit SHAKE256 weights bound to the full batch
/// transcript.
///
/// Returns `true` iff every `(messages[i], sigs[i], pubkeys[i])` is valid.
/// Empty batches return `true`; mismatched slice lengths return `false`.
#[cfg(feature = "alloc")]
pub fn verify_batch(messages: &[&[u8]], sigs: &[&[u8]], pubkeys: &[&[u8]]) -> bool {
    verify_batch_with_seed(messages, sigs, pubkeys, &[0u8; 32])
}

/// Like [`verify_batch`], mixing a caller-supplied 32-byte random `seed` into
/// the 256-bit batch weight derivation.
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
    if let Some(results) = crate::gpu::try_hashstone_verify_batch(messages, sigs, pubkeys) {
        return results.iter().all(|&ok| ok);
    }
    if n == 1 {
        return verify(messages[0], sigs[0], pubkeys[0]);
    }

    let mut reader = batch_weight_reader(b"hashstone", seed, messages, sigs, pubkeys);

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
        let Some(r_pt) = decode_packed66_point(r_bytes) else {
            return false;
        };

        let pk_arr: [u8; PUBKEY_SIZE] = pk_slice.try_into().expect("66-byte pk");
        let pk_idx = if let Some(&idx) = pk_map.get(&pk_arr) {
            idx
        } else {
            let Some(p_pt) = decode_packed66_point(pk_slice) else {
                return false;
            };
            let idx = points.len();
            points.push(p_pt);
            scalars.push(Scalar::ZERO);
            pk_map.insert(pk_arr, idx);
            idx
        };

        let e = hash_to_scalar(b"schnorr/challenge", &[r_bytes, pk_slice, messages[i]]);
        let a = if i == 0 {
            Scalar::ONE
        } else {
            next_batch_weight(&mut reader)
        };

        // Accumulate: (a * s) * G - (a * e) * P + a * (-R) == O.
        // Using `(+a) * (-R)` keeps the scalar 256-bit so Pippenger skips the
        // upper 265 bits for every R_i term.
        g_scalar = g_scalar.add(a.mul(s));
        scalars[pk_idx] = scalars[pk_idx].add(a.mul(e).negate());
        points.push(negate_affine(r_pt));
        scalars.push(a);
    }

    ecmult_multi(&g_scalar, &scalars, &points).is_infinity()
}

/// Batch-verify Hashstone signatures and return per-signature booleans.
///
/// When the whole batch is valid (common case), runs one fast MSM and returns
/// `vec![true; n]`. If any signature is invalid, recursively bisects to
/// pinpoint each failing entry.
#[cfg(feature = "alloc")]
pub fn verify_batch_results(messages: &[&[u8]], sigs: &[&[u8]], pubkeys: &[&[u8]]) -> Vec<bool> {
    let n = messages.len();
    if sigs.len() != n || pubkeys.len() != n {
        return Vec::new();
    }
    if n == 0 {
        return Vec::new();
    }
    if let Some(results) = crate::gpu::try_hashstone_verify_batch(messages, sigs, pubkeys) {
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
