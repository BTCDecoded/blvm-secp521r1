//! Field arithmetic in GF(2^521 − 1), 9×58-bit limbs.

use subtle::{Choice, ConditionallySelectable, ConstantTimeEq};

use crate::ELEMENT_SIZE;

pub(crate) const BITS: usize = 521;
const LIMBS: usize = 9;
const LIMB_BITS: u32 = 58;
const LIMB_MASK: u64 = (1u64 << LIMB_BITS) - 1;
const TOP_BITS: u32 = (BITS as u32) - ((LIMBS as u32) - 1) * LIMB_BITS;
const TOP_MASK: u64 = (1u64 << TOP_BITS) - 1;

/// SEC 2 §2.6.1 curve coefficient `b`.
pub(crate) const CURVE_B: [u8; ELEMENT_SIZE] = [
    0x00, 0x51, 0x95, 0x3e, 0xb9, 0x61, 0x8e, 0x1c, 0x9a, 0x1f, 0x92, 0x9a, 0x21, 0xa0, 0xb6, 0x85,
    0x40, 0xee, 0xa2, 0xda, 0x72, 0x5b, 0x99, 0xb3, 0x15, 0xf3, 0xb8, 0xb4, 0x89, 0x91, 0x8e, 0xf1,
    0x09, 0xe1, 0x56, 0x19, 0x39, 0x51, 0xec, 0x7e, 0x93, 0x7b, 0x16, 0x52, 0xc0, 0xbd, 0x3b, 0xb1,
    0xbf, 0x07, 0x35, 0x73, 0xdf, 0x88, 0x3d, 0x2c, 0x34, 0xf1, 0xef, 0x45, 0x1f, 0xd4, 0x6b, 0x50,
    0x3f, 0x00,
];

pub(crate) const CURVE_GX: [u8; ELEMENT_SIZE] = [
    0x00, 0xc6, 0x85, 0x8e, 0x06, 0xb7, 0x04, 0x04, 0xe9, 0xcd, 0x9e, 0x3e, 0xcb, 0x66, 0x23, 0x95,
    0xb4, 0x42, 0x9c, 0x64, 0x81, 0x39, 0x05, 0x3f, 0xb5, 0x21, 0xf8, 0x28, 0xaf, 0x60, 0x6b, 0x4d,
    0x3d, 0xba, 0xa1, 0x4b, 0x5e, 0x77, 0xef, 0xe7, 0x59, 0x28, 0xfe, 0x1d, 0xc1, 0x27, 0xa2, 0xff,
    0xa8, 0xde, 0x33, 0x48, 0xb3, 0xc1, 0x85, 0x6a, 0x42, 0x9b, 0xf9, 0x7e, 0x7e, 0x31, 0xc2, 0xe5,
    0xbd, 0x66,
];

pub(crate) const CURVE_GY: [u8; ELEMENT_SIZE] = [
    0x01, 0x18, 0x39, 0x29, 0x6a, 0x78, 0x9a, 0x3b, 0xc0, 0x04, 0x5c, 0x8a, 0x5f, 0xb4, 0x2c, 0x7d,
    0x1b, 0xd9, 0x98, 0xf5, 0x44, 0x49, 0x57, 0x9b, 0x44, 0x68, 0x17, 0xaf, 0xbd, 0x17, 0x27, 0x3e,
    0x66, 0x2c, 0x97, 0xee, 0x72, 0x99, 0x5e, 0xf4, 0x26, 0x40, 0xc5, 0x50, 0xb9, 0x01, 0x3f, 0xad,
    0x07, 0x61, 0x35, 0x3c, 0x70, 0x86, 0xa2, 0x72, 0xc2, 0x40, 0x88, 0xbe, 0x94, 0x76, 0x9f, 0xd1,
    0x66, 0x50,
];

#[derive(Clone, Copy, Debug)]
pub(crate) struct FieldElement(pub [u64; LIMBS]);

pub(crate) const FE_ZERO: FieldElement = FieldElement([0; LIMBS]);
pub(crate) const FE_ONE: FieldElement = FieldElement([1, 0, 0, 0, 0, 0, 0, 0, 0]);

impl ConstantTimeEq for FieldElement {
    fn ct_eq(&self, other: &Self) -> Choice {
        let mut a = *self;
        let mut b = *other;
        a.normalize();
        b.normalize();
        a.0.ct_eq(&b.0)
    }
}

impl ConditionallySelectable for FieldElement {
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        let mut out = [0u64; LIMBS];
        for i in 0..LIMBS {
            out[i] = u64::conditional_select(&a.0[i], &b.0[i], choice);
        }
        FieldElement(out)
    }
}

#[inline]
fn get_bit(be: &[u8], i: usize) -> bool {
    let byte = i / 8;
    if byte >= be.len() {
        return false;
    }
    ((be[be.len() - 1 - byte] >> (i % 8)) & 1) != 0
}

impl FieldElement {
    #[inline]
    pub(crate) fn carry(&mut self) {
        let mut c = 0u64;
        for i in 0..(LIMBS - 1) {
            self.0[i] += c;
            c = self.0[i] >> LIMB_BITS;
            self.0[i] &= LIMB_MASK;
        }
        self.0[LIMBS - 1] += c;
        c = self.0[LIMBS - 1] >> TOP_BITS;
        self.0[LIMBS - 1] &= TOP_MASK;
        self.0[0] += c;
    }

    #[inline]
    pub(crate) fn normalize(&mut self) {
        self.carry();
        self.carry();
        let mut diff = self.0[LIMBS - 1] ^ TOP_MASK;
        for i in 0..(LIMBS - 1) {
            diff |= self.0[i] ^ LIMB_MASK;
        }
        let is_p = diff.ct_eq(&0);
        *self = Self::conditional_select(self, &FE_ZERO, is_p);
    }

    #[inline]
    pub(crate) fn add(self, b: Self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..LIMBS {
            r.0[i] = self.0[i] + b.0[i];
        }
        r.carry();
        r
    }

    #[inline]
    pub(crate) fn sub(self, b: Self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..(LIMBS - 1) {
            r.0[i] = self.0[i] + 4 * LIMB_MASK - b.0[i];
        }
        r.0[LIMBS - 1] = self.0[LIMBS - 1] + 4 * TOP_MASK - b.0[LIMBS - 1];
        r.carry();
        r
    }

    #[inline]
    pub(crate) fn negate(self) -> Self {
        FE_ZERO.sub(self)
    }

    #[inline]
    pub(crate) fn mul_pow2(mut self, k: usize) -> Self {
        for _ in 0..k {
            self = self.add(self);
        }
        self
    }

    pub(crate) fn is_zero(self) -> bool {
        self.is_zero_choice().into()
    }

    pub(crate) fn is_zero_choice(mut self) -> Choice {
        self.normalize();
        let mut acc = 0u64;
        for limb in self.0 {
            acc |= limb;
        }
        acc.ct_eq(&0)
    }

    pub(crate) fn is_odd(mut self) -> bool {
        self.normalize();
        (self.0[0] & 1) != 0
    }

    pub(crate) fn sqr(self) -> Self {
        self.mul(self)
    }

    pub(crate) fn sqr_n(mut self, n: usize) -> Self {
        for _ in 0..n {
            self = self.sqr();
        }
        self
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn reduce(
        c0: u128,
        mut c1: u128,
        mut c2: u128,
        mut c3: u128,
        mut c4: u128,
        mut c5: u128,
        mut c6: u128,
        mut c7: u128,
        mut c8: u128,
    ) -> Self {
        let mut r = FE_ZERO;
        c1 += c0 >> LIMB_BITS;
        r.0[0] = (c0 as u64) & LIMB_MASK;
        c2 += c1 >> LIMB_BITS;
        r.0[1] = (c1 as u64) & LIMB_MASK;
        c3 += c2 >> LIMB_BITS;
        r.0[2] = (c2 as u64) & LIMB_MASK;
        c4 += c3 >> LIMB_BITS;
        r.0[3] = (c3 as u64) & LIMB_MASK;
        c5 += c4 >> LIMB_BITS;
        r.0[4] = (c4 as u64) & LIMB_MASK;
        c6 += c5 >> LIMB_BITS;
        r.0[5] = (c5 as u64) & LIMB_MASK;
        c7 += c6 >> LIMB_BITS;
        r.0[6] = (c6 as u64) & LIMB_MASK;
        c8 += c7 >> LIMB_BITS;
        r.0[7] = (c7 as u64) & LIMB_MASK;
        r.0[8] = (c8 as u64) & LIMB_MASK;
        let top = c8 >> LIMB_BITS;
        let wrap = top + top + (r.0[0] as u128);
        r.0[0] = (wrap as u64) & LIMB_MASK;
        r.0[1] += (wrap >> LIMB_BITS) as u64;
        r
    }

    pub(crate) fn mul(self, b: Self) -> Self {
        let x = self.0;
        let y = b.0;
        let mut y2 = [0u64; LIMBS];
        for i in 0..LIMBS {
            y2[i] = 2 * y[i];
        }
        let c0 = (x[0] as u128) * (y[0] as u128)
            + (x[1] as u128) * (y2[8] as u128)
            + (x[2] as u128) * (y2[7] as u128)
            + (x[3] as u128) * (y2[6] as u128)
            + (x[4] as u128) * (y2[5] as u128)
            + (x[5] as u128) * (y2[4] as u128)
            + (x[6] as u128) * (y2[3] as u128)
            + (x[7] as u128) * (y2[2] as u128)
            + (x[8] as u128) * (y2[1] as u128);
        let c1 = (x[0] as u128) * (y[1] as u128)
            + (x[1] as u128) * (y[0] as u128)
            + (x[2] as u128) * (y2[8] as u128)
            + (x[3] as u128) * (y2[7] as u128)
            + (x[4] as u128) * (y2[6] as u128)
            + (x[5] as u128) * (y2[5] as u128)
            + (x[6] as u128) * (y2[4] as u128)
            + (x[7] as u128) * (y2[3] as u128)
            + (x[8] as u128) * (y2[2] as u128);
        let c2 = (x[0] as u128) * (y[2] as u128)
            + (x[1] as u128) * (y[1] as u128)
            + (x[2] as u128) * (y[0] as u128)
            + (x[3] as u128) * (y2[8] as u128)
            + (x[4] as u128) * (y2[7] as u128)
            + (x[5] as u128) * (y2[6] as u128)
            + (x[6] as u128) * (y2[5] as u128)
            + (x[7] as u128) * (y2[4] as u128)
            + (x[8] as u128) * (y2[3] as u128);
        let c3 = (x[0] as u128) * (y[3] as u128)
            + (x[1] as u128) * (y[2] as u128)
            + (x[2] as u128) * (y[1] as u128)
            + (x[3] as u128) * (y[0] as u128)
            + (x[4] as u128) * (y2[8] as u128)
            + (x[5] as u128) * (y2[7] as u128)
            + (x[6] as u128) * (y2[6] as u128)
            + (x[7] as u128) * (y2[5] as u128)
            + (x[8] as u128) * (y2[4] as u128);
        let c4 = (x[0] as u128) * (y[4] as u128)
            + (x[1] as u128) * (y[3] as u128)
            + (x[2] as u128) * (y[2] as u128)
            + (x[3] as u128) * (y[1] as u128)
            + (x[4] as u128) * (y[0] as u128)
            + (x[5] as u128) * (y2[8] as u128)
            + (x[6] as u128) * (y2[7] as u128)
            + (x[7] as u128) * (y2[6] as u128)
            + (x[8] as u128) * (y2[5] as u128);
        let c5 = (x[0] as u128) * (y[5] as u128)
            + (x[1] as u128) * (y[4] as u128)
            + (x[2] as u128) * (y[3] as u128)
            + (x[3] as u128) * (y[2] as u128)
            + (x[4] as u128) * (y[1] as u128)
            + (x[5] as u128) * (y[0] as u128)
            + (x[6] as u128) * (y2[8] as u128)
            + (x[7] as u128) * (y2[7] as u128)
            + (x[8] as u128) * (y2[6] as u128);
        let c6 = (x[0] as u128) * (y[6] as u128)
            + (x[1] as u128) * (y[5] as u128)
            + (x[2] as u128) * (y[4] as u128)
            + (x[3] as u128) * (y[3] as u128)
            + (x[4] as u128) * (y[2] as u128)
            + (x[5] as u128) * (y[1] as u128)
            + (x[6] as u128) * (y[0] as u128)
            + (x[7] as u128) * (y2[8] as u128)
            + (x[8] as u128) * (y2[7] as u128);
        let c7 = (x[0] as u128) * (y[7] as u128)
            + (x[1] as u128) * (y[6] as u128)
            + (x[2] as u128) * (y[5] as u128)
            + (x[3] as u128) * (y[4] as u128)
            + (x[4] as u128) * (y[3] as u128)
            + (x[5] as u128) * (y[2] as u128)
            + (x[6] as u128) * (y[1] as u128)
            + (x[7] as u128) * (y[0] as u128)
            + (x[8] as u128) * (y2[8] as u128);
        let c8 = (x[0] as u128) * (y[8] as u128)
            + (x[1] as u128) * (y[7] as u128)
            + (x[2] as u128) * (y[6] as u128)
            + (x[3] as u128) * (y[5] as u128)
            + (x[4] as u128) * (y[4] as u128)
            + (x[5] as u128) * (y[3] as u128)
            + (x[6] as u128) * (y[2] as u128)
            + (x[7] as u128) * (y[1] as u128)
            + (x[8] as u128) * (y[0] as u128);
        Self::reduce(c0, c1, c2, c3, c4, c5, c6, c7, c8)
    }

    /// `a^(2^519 − 1)`
    fn pow2_519m1(self) -> Self {
        let x1 = self;
        let x2 = x1.sqr_n(1).mul(x1);
        let x3 = x2.sqr_n(1).mul(x1);
        let x4 = x2.sqr_n(2).mul(x2);
        let x7 = x4.sqr_n(3).mul(x3);
        let x8 = x4.sqr_n(4).mul(x4);
        let x16 = x8.sqr_n(8).mul(x8);
        let x32 = x16.sqr_n(16).mul(x16);
        let x64 = x32.sqr_n(32).mul(x32);
        let x128 = x64.sqr_n(64).mul(x64);
        let x256 = x128.sqr_n(128).mul(x128);
        let x512 = x256.sqr_n(256).mul(x256);
        x512.sqr_n(7).mul(x7)
    }

    /// `a^(p−2) mod p`, or 0 if `a == 0`.
    pub(crate) fn inverse(self) -> Self {
        self.pow2_519m1().sqr_n(2).mul(self)
    }

    /// Square root mod p (`p ≡ 3 (mod 4)`): `a^((p+1)/4) = a^(2^519)`.
    pub(crate) fn sqrt(self) -> Option<Self> {
        let root = self.sqr_n(519);
        if !root.sqr().sub(self).is_zero() {
            return None;
        }
        Some(root)
    }

    pub(crate) fn from_bytes(be: &[u8]) -> Option<Self> {
        if be.len() != ELEMENT_SIZE || be[0] > 1 {
            return None;
        }
        let mut r = FE_ZERO;
        let mut all_ones = true;
        for i in 0..BITS {
            let bit = get_bit(be, i);
            all_ones &= bit;
            r.0[i / (LIMB_BITS as usize)] |= (bit as u64) << (i % (LIMB_BITS as usize));
        }
        if all_ones {
            return None;
        }
        Some(r)
    }

    pub(crate) fn to_bytes(mut self) -> [u8; ELEMENT_SIZE] {
        self.normalize();
        let mut out = [0u8; ELEMENT_SIZE];
        for i in 0..BITS {
            if ((self.0[i / (LIMB_BITS as usize)] >> (i % (LIMB_BITS as usize))) & 1) != 0 {
                out[ELEMENT_SIZE - 1 - i / 8] |= 1u8 << (i % 8);
            }
        }
        out
    }
}

pub(crate) fn curve_b() -> FieldElement {
    FieldElement::from_bytes(&CURVE_B).expect("valid CURVE_B")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fe(byte: u8) -> FieldElement {
        let mut b = [0u8; ELEMENT_SIZE];
        b[65] = byte;
        FieldElement::from_bytes(&b).expect("small field element")
    }

    fn p_minus_one() -> [u8; ELEMENT_SIZE] {
        let mut p = [0xffu8; ELEMENT_SIZE];
        p[0] = 0x01;
        p[ELEMENT_SIZE - 1] = 0xfe;
        p
    }

    #[test]
    fn zero_one_roundtrip() {
        assert!(FE_ZERO.is_zero());
        assert!(!FE_ONE.is_zero());
        assert_eq!(FE_ONE.to_bytes()[65], 1);
        assert!(FE_ONE.to_bytes()[..65].iter().all(|&b| b == 0));
        assert_eq!(
            FieldElement::from_bytes(&CURVE_GX).unwrap().to_bytes(),
            CURVE_GX
        );
        assert_eq!(
            FieldElement::from_bytes(&CURVE_GY).unwrap().to_bytes(),
            CURVE_GY
        );
        assert_eq!(
            FieldElement::from_bytes(&CURVE_B).unwrap().to_bytes(),
            CURVE_B
        );
    }

    #[test]
    fn rejects_p_and_high_bit() {
        let mut p = [0xffu8; ELEMENT_SIZE];
        p[0] = 0x01;
        assert!(FieldElement::from_bytes(&p).is_none());
        let mut high = [0u8; ELEMENT_SIZE];
        high[0] = 0x02;
        assert!(FieldElement::from_bytes(&high).is_none());
        assert!(FieldElement::from_bytes(&p_minus_one()).is_some());
    }

    #[test]
    fn add_mul_sqr_inv_negate() {
        let two = fe(2);
        let three = fe(3);
        assert_eq!(two.add(three).to_bytes()[65], 5);
        assert_eq!(two.mul(three).to_bytes()[65], 6);
        assert_eq!(two.sqr().to_bytes()[65], 4);
        let prod = two.mul(two.inverse());
        assert_eq!(prod.to_bytes(), FE_ONE.to_bytes());
        assert_eq!(FE_ONE.inverse().to_bytes(), FE_ONE.to_bytes());
        let five = fe(5);
        assert!(five.add(five.negate()).is_zero());
        let pm1 = FieldElement::from_bytes(&p_minus_one()).unwrap();
        assert!(pm1.add(FE_ONE).is_zero());
        assert_eq!(FE_ZERO.sub(FE_ONE).to_bytes(), p_minus_one());
        assert_eq!(pm1.sub(pm1).to_bytes(), FE_ZERO.to_bytes());
    }

    #[test]
    fn sqrt_of_square() {
        let four = fe(4);
        let root = four.sqrt().expect("4 is a square");
        assert_eq!(root.sqr().to_bytes(), four.to_bytes());
        let two = fe(2);
        assert_eq!(two.sqr().sqrt().unwrap().sqr().to_bytes(), four.to_bytes());
    }

    #[test]
    fn generator_satisfies_curve_equation() {
        let x = FieldElement::from_bytes(&CURVE_GX).unwrap();
        let y = FieldElement::from_bytes(&CURVE_GY).unwrap();
        let three = FE_ONE.add(FE_ONE).add(FE_ONE);
        let rhs = x.sqr().sub(three).mul(x).add(curve_b());
        assert_eq!(y.sqr().to_bytes(), rhs.to_bytes());
        assert!(!y.is_odd(), "SEC 2 Gy is even");
    }

    #[test]
    fn mul_commutative_and_inverse_of_gx() {
        let x = FieldElement::from_bytes(&CURVE_GX).unwrap();
        let y = FieldElement::from_bytes(&CURVE_GY).unwrap();
        assert_eq!(x.mul(y).to_bytes(), y.mul(x).to_bytes());
        assert_eq!(x.mul(x.inverse()).to_bytes(), FE_ONE.to_bytes());
        let pm1 = FieldElement::from_bytes(&p_minus_one()).unwrap();
        assert_eq!(pm1.mul(pm1).to_bytes(), FE_ONE.to_bytes());
        assert!(FE_ZERO.add(FE_ZERO).is_zero());
        assert_eq!(x.add(y).to_bytes(), y.add(x).to_bytes());
    }

    #[test]
    fn mul_matches_repeated_add_and_random_inverse() {
        let seven = fe(7);
        let mut acc = FE_ZERO;
        for _ in 0..7 {
            acc = acc.add(fe(9));
        }
        assert_eq!(seven.mul(fe(9)).to_bytes(), acc.to_bytes());

        let mut seed = 0x9e37_79b9_u64;
        for _ in 0..32 {
            seed = seed.wrapping_mul(0x5851_f42d_4c95_7f2d).wrapping_add(1);
            let mut bytes = [0u8; ELEMENT_SIZE];
            bytes[58..].copy_from_slice(&seed.to_be_bytes());
            bytes[50..58].copy_from_slice(&seed.rotate_left(17).to_be_bytes());
            let a = FieldElement::from_bytes(&bytes).unwrap();
            if a.is_zero() {
                continue;
            }
            assert_eq!(a.mul(a.inverse()).to_bytes(), FE_ONE.to_bytes());
            let root = a.sqr().sqrt().expect("square is a square");
            assert_eq!(root.sqr().to_bytes(), a.sqr().to_bytes());
        }
    }
}
