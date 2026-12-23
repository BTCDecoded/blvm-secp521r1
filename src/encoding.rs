//! Point and scalar encodings for P-521 (`packed66` and SEC 1).

use crate::ELEMENT_SIZE;
use crate::field::FieldElement;
use crate::group::{Affine, is_on_curve, lift_x_with_parity, lift_x_with_parity_pair};
use crate::scalar::Scalar;

/// Size of a SEC 1 compressed P-521 public key (`0x02`/`0x03 || X`).
pub const SEC1_COMPRESSED_SIZE: usize = ELEMENT_SIZE + 1;
/// Size of a SEC 1 uncompressed P-521 public key (`0x04 || X || Y`).
pub const SEC1_UNCOMPRESSED_SIZE: usize = 2 * ELEMENT_SIZE + 1;

/// Constant-time check that `seckey` is a canonical secret scalar in `1..n`.
pub fn is_valid_seckey(seckey: &[u8; ELEMENT_SIZE]) -> bool {
    match Scalar::from_bytes(seckey) {
        Some(s) => !s.is_zero(),
        None => false,
    }
}

/// Decode a packed66 point. `x = 0` is a valid curve point.
pub fn decode_packed66(enc: &[u8]) -> bool {
    decode_packed66_point(enc).is_some()
}

/// Fast syntactic check for a packed66 encoding (length, reserved bits, `x < p`)
/// without running the modular square root.
#[inline]
pub(crate) fn is_canonical_packed66_syntax(enc: &[u8]) -> bool {
    if enc.len() != ELEMENT_SIZE || enc[0] & 0x7e != 0 {
        return false;
    }
    let mut x_bytes = [0u8; ELEMENT_SIZE];
    x_bytes.copy_from_slice(enc);
    x_bytes[0] &= 0x01;
    FieldElement::from_bytes(&x_bytes).is_some()
}

pub(crate) fn decode_packed66_point(enc: &[u8]) -> Option<Affine> {
    if enc.len() != ELEMENT_SIZE || enc[0] & 0x7e != 0 {
        return None;
    }
    let mut x_bytes = [0u8; ELEMENT_SIZE];
    x_bytes.copy_from_slice(enc);
    let odd = x_bytes[0] & 0x80 != 0;
    x_bytes[0] &= 0x01;
    let x = FieldElement::from_bytes(&x_bytes)?;
    lift_x_with_parity(x, odd)
}

pub(crate) fn decode_packed66_pair(enc1: &[u8], enc2: &[u8]) -> Option<(Affine, Affine)> {
    if enc1.len() != ELEMENT_SIZE
        || enc2.len() != ELEMENT_SIZE
        || enc1[0] & 0x7e != 0
        || enc2[0] & 0x7e != 0
    {
        return None;
    }
    let mut x1_bytes = [0u8; ELEMENT_SIZE];
    x1_bytes.copy_from_slice(enc1);
    let odd1 = x1_bytes[0] & 0x80 != 0;
    x1_bytes[0] &= 0x01;
    let x1 = FieldElement::from_bytes(&x1_bytes)?;

    let mut x2_bytes = [0u8; ELEMENT_SIZE];
    x2_bytes.copy_from_slice(enc2);
    let odd2 = x2_bytes[0] & 0x80 != 0;
    x2_bytes[0] &= 0x01;
    let x2 = FieldElement::from_bytes(&x2_bytes)?;

    lift_x_with_parity_pair(x1, odd1, x2, odd2)
}

#[inline]
pub(crate) fn encode_packed66(p: Affine) -> [u8; ELEMENT_SIZE] {
    let mut out = p.x.to_bytes();
    out[0] |= p.y.is_odd_u8() << 7;
    out
}

/// Validate a packed66 point and convert it to SEC 1 compressed form (`0x02`/`0x03 || X`).
pub fn packed66_to_sec1_compressed(enc: &[u8]) -> Option<[u8; SEC1_COMPRESSED_SIZE]> {
    let pt = decode_packed66_point(enc)?;
    let mut out = [0u8; SEC1_COMPRESSED_SIZE];
    out[0] = 0x02 | pt.y.is_odd_u8();
    out[1..].copy_from_slice(&pt.x.to_bytes());
    Some(out)
}

/// Validate a SEC 1 compressed point (`0x02`/`0x03 || X`) and convert to packed66.
pub fn sec1_compressed_to_packed66(enc: &[u8]) -> Option<[u8; ELEMENT_SIZE]> {
    if enc.len() != SEC1_COMPRESSED_SIZE || (enc[0] != 0x02 && enc[0] != 0x03) {
        return None;
    }
    let odd = enc[0] == 0x03;
    let x = FieldElement::from_bytes(&enc[1..])?;
    let pt = lift_x_with_parity(x, odd)?;
    Some(encode_packed66(pt))
}

/// Validate a packed66 point and decompress to SEC 1 uncompressed form (`0x04 || X || Y`).
pub fn packed66_to_sec1_uncompressed(enc: &[u8]) -> Option<[u8; SEC1_UNCOMPRESSED_SIZE]> {
    let pt = decode_packed66_point(enc)?;
    let mut out = [0u8; SEC1_UNCOMPRESSED_SIZE];
    out[0] = 0x04;
    out[1..1 + ELEMENT_SIZE].copy_from_slice(&pt.x.to_bytes());
    out[1 + ELEMENT_SIZE..].copy_from_slice(&pt.y.to_bytes());
    Some(out)
}

/// Validate a SEC 1 uncompressed point (`0x04 || X || Y`) and convert to packed66.
pub fn sec1_uncompressed_to_packed66(enc: &[u8]) -> Option<[u8; ELEMENT_SIZE]> {
    if enc.len() != SEC1_UNCOMPRESSED_SIZE || enc[0] != 0x04 {
        return None;
    }
    let x = FieldElement::from_bytes(&enc[1..1 + ELEMENT_SIZE])?;
    let y = FieldElement::from_bytes(&enc[1 + ELEMENT_SIZE..])?;
    if !is_on_curve(x, y) {
        return None;
    }
    Some(encode_packed66(Affine { x, y }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{CURVE_GX, CURVE_GY};
    use crate::group::generator;

    #[test]
    fn generator_roundtrip_and_reserved_bits() {
        let enc = encode_packed66(generator());
        assert_eq!(&enc[1..], &CURVE_GX[1..]);
        assert_eq!(enc[0] & 0x80, 0);
        assert!(decode_packed66(&enc));
        let mut flipped = enc;
        flipped[0] ^= 0x80;
        assert!(decode_packed66(&flipped));
        let mut reserved = enc;
        reserved[0] |= 0x02;
        assert!(!decode_packed66(&reserved));
        assert!(!decode_packed66(&enc[..65]));
        let mut p = [0xffu8; 66];
        p[0] = 0x01;
        assert!(!decode_packed66(&p));
    }

    #[test]
    fn x_zero_decodes() {
        let zero = [0u8; 66];
        assert!(decode_packed66(&zero));
        let mut odd = zero;
        odd[0] = 0x80;
        assert!(decode_packed66(&odd));
    }

    #[test]
    fn sec1_conversions_roundtrip_and_reject_invalid() {
        let enc = encode_packed66(generator());
        let sec1_c = packed66_to_sec1_compressed(&enc).unwrap();
        assert_eq!(sec1_c[0], 0x02);
        assert_eq!(&sec1_c[1..], &CURVE_GX);
        assert_eq!(sec1_compressed_to_packed66(&sec1_c).unwrap(), enc);

        let sec1_u = packed66_to_sec1_uncompressed(&enc).unwrap();
        assert_eq!(sec1_u[0], 0x04);
        assert_eq!(&sec1_u[1..67], &CURVE_GX);
        assert_eq!(&sec1_u[67..], &CURVE_GY);
        assert_eq!(sec1_uncompressed_to_packed66(&sec1_u).unwrap(), enc);

        // Odd parity roundtrip.
        let mut odd_enc = enc;
        odd_enc[0] |= 0x80;
        let odd_c = packed66_to_sec1_compressed(&odd_enc).unwrap();
        assert_eq!(odd_c[0], 0x03);
        assert_eq!(sec1_compressed_to_packed66(&odd_c).unwrap(), odd_enc);

        // Tampered Y fails curve check.
        let mut bad_u = sec1_u;
        bad_u[132] ^= 1;
        assert!(sec1_uncompressed_to_packed66(&bad_u).is_none());
        let mut bad_c = sec1_c;
        bad_c[0] = 0x04;
        assert!(sec1_compressed_to_packed66(&bad_c).is_none());
    }
}
