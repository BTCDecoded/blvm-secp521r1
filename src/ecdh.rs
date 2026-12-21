//! Constant-time P-521 Elliptic Curve Diffie-Hellman (ECDH).
//!
//! Uses a 4-bit signed Booth window with complete Renes–Costello–Batina
//! projective arithmetic (`ecmult::mul_point_const`).

use zeroize::Zeroizing;

use crate::ELEMENT_SIZE;
use crate::ecmult::mul_point_const;
use crate::encoding::decode_packed66_point;
use crate::scalar::Scalar;

/// Compute the 66-byte big-endian shared X coordinate `x(seckey · pubkey)`
/// per SEC 1 §3.3.1, where `pubkey` is a packed66 point.
///
/// Returns `None` if `seckey` is not in `1..n` or `pubkey` is not a valid
/// canonical packed66 point on P-521.
pub fn shared_secret_x(
    seckey: &[u8; ELEMENT_SIZE],
    pubkey_packed66: &[u8],
) -> Option<[u8; ELEMENT_SIZE]> {
    let d = Zeroizing::new(Scalar::from_bytes(seckey)?);
    if d.is_zero() {
        return None;
    }
    let peer = decode_packed66_point(pubkey_packed66)?;
    let shared = mul_point_const(peer, &d)?;
    Some(shared.x.to_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::schnorr::pubkey_from_secret;

    #[test]
    fn ecdh_is_symmetric() {
        let mut sk_a = [0u8; 66];
        sk_a[1] = 0x19;
        sk_a[33] = 0xab;
        sk_a[65] = 0x07;
        let mut sk_b = [0u8; 66];
        sk_b[1] = 0x84;
        sk_b[22] = 0x55;
        sk_b[65] = 0xf3;

        let pk_a = pubkey_from_secret(&sk_a).unwrap();
        let pk_b = pubkey_from_secret(&sk_b).unwrap();

        let s_ab = shared_secret_x(&sk_a, &pk_b).unwrap();
        let s_ba = shared_secret_x(&sk_b, &pk_a).unwrap();
        assert_eq!(s_ab, s_ba);
    }

    #[test]
    fn ecdh_rejects_invalid_inputs() {
        let mut sk = [0u8; 66];
        sk[65] = 5;
        let pk = pubkey_from_secret(&sk).unwrap();
        assert!(shared_secret_x(&[0u8; 66], &pk).is_none());
        let mut bad_pk = pk;
        bad_pk[0] |= 0x02;
        assert!(shared_secret_x(&sk, &bad_pk).is_none());
    }
}
