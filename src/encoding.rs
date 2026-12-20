//! packed66 point encoding (`bip-p521-schnorr`).

use crate::ELEMENT_SIZE;
use crate::field::FieldElement;
use crate::group::{Affine, lift_x_with_parity};

/// Decode a packed66 point. `x = 0` is a valid curve point.
pub fn decode_packed66(enc: &[u8]) -> bool {
    decode_packed66_point(enc).is_some()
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

pub(crate) fn encode_packed66(p: Affine) -> [u8; ELEMENT_SIZE] {
    let mut out = p.x.to_bytes();
    if p.y.is_odd() {
        out[0] |= 0x80;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::CURVE_GX;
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
}
