//! Field arithmetic in GF(2^521 − 1), 9×58-bit limbs (top limb 57 bits).

use subtle::{Choice, ConditionallySelectable, ConstantTimeEq};

use crate::ELEMENT_SIZE;

pub(crate) const BITS: usize = 521;
const LIMBS: usize = 9;
const LIMB_BITS: u32 = 58;
const LIMB_MASK: u64 = (1u64 << LIMB_BITS) - 1;
const TOP_BITS: u32 = (BITS as u32) - ((LIMBS as u32) - 1) * LIMB_BITS;
const TOP_MASK: u64 = (1u64 << TOP_BITS) - 1;

/// SEC 2 §2.6.1 curve coefficient `b` (canonical big-endian bytes).
#[cfg(test)]
pub(crate) const CURVE_B: [u8; ELEMENT_SIZE] = [
    0x00, 0x51, 0x95, 0x3e, 0xb9, 0x61, 0x8e, 0x1c, 0x9a, 0x1f, 0x92, 0x9a, 0x21, 0xa0, 0xb6, 0x85,
    0x40, 0xee, 0xa2, 0xda, 0x72, 0x5b, 0x99, 0xb3, 0x15, 0xf3, 0xb8, 0xb4, 0x89, 0x91, 0x8e, 0xf1,
    0x09, 0xe1, 0x56, 0x19, 0x39, 0x51, 0xec, 0x7e, 0x93, 0x7b, 0x16, 0x52, 0xc0, 0xbd, 0x3b, 0xb1,
    0xbf, 0x07, 0x35, 0x73, 0xdf, 0x88, 0x3d, 0x2c, 0x34, 0xf1, 0xef, 0x45, 0x1f, 0xd4, 0x6b, 0x50,
    0x3f, 0x00,
];

#[cfg(test)]
pub(crate) const CURVE_GX: [u8; ELEMENT_SIZE] = [
    0x00, 0xc6, 0x85, 0x8e, 0x06, 0xb7, 0x04, 0x04, 0xe9, 0xcd, 0x9e, 0x3e, 0xcb, 0x66, 0x23, 0x95,
    0xb4, 0x42, 0x9c, 0x64, 0x81, 0x39, 0x05, 0x3f, 0xb5, 0x21, 0xf8, 0x28, 0xaf, 0x60, 0x6b, 0x4d,
    0x3d, 0xba, 0xa1, 0x4b, 0x5e, 0x77, 0xef, 0xe7, 0x59, 0x28, 0xfe, 0x1d, 0xc1, 0x27, 0xa2, 0xff,
    0xa8, 0xde, 0x33, 0x48, 0xb3, 0xc1, 0x85, 0x6a, 0x42, 0x9b, 0xf9, 0x7e, 0x7e, 0x31, 0xc2, 0xe5,
    0xbd, 0x66,
];

#[cfg(test)]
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
pub(crate) const FE_THREE: FieldElement = FieldElement([3, 0, 0, 0, 0, 0, 0, 0, 0]);

/// Compile-time SEC 2 §2.6.1 `b`, `Gx`, `Gy`.
pub(crate) const FE_CURVE_B: FieldElement = FieldElement([
    0x03451fd46b503f00,
    0x00f7e20f4b0d3c7b,
    0x000bd3bb1bf07357,
    0x0147b1fa4dec594b,
    0x018ef109e1561939,
    0x026cc57cee2d2264,
    0x00540eea2da725b9,
    0x02687e4a688682da,
    0x0051953eb9618e1c,
]);

#[cfg(any(feature = "alloc", test))]
pub(crate) const FE_GX: FieldElement = FieldElement([
    0x017e7e31c2e5bd66,
    0x022cf0615a90a6fe,
    0x00127a2ffa8de334,
    0x01dfbf9d64a3f877,
    0x006b4d3dbaa14b5e,
    0x014fed487e0a2bd8,
    0x015b4429c6481390,
    0x03a73678fb2d988e,
    0x00c6858e06b70404,
]);

#[cfg(any(feature = "alloc", test))]
pub(crate) const FE_GY: FieldElement = FieldElement([
    0x00be94769fd16650,
    0x031c21a89cb09022,
    0x039013fad0761353,
    0x02657bd099031542,
    0x03273e662c97ee72,
    0x01e6d11a05ebef45,
    0x03d1bd998f544495,
    0x03001172297ed0b1,
    0x011839296a789a3b,
]);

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
    #[inline]
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        let mut out = [0u64; LIMBS];
        for i in 0..LIMBS {
            out[i] = u64::conditional_select(&a.0[i], &b.0[i], choice);
        }
        FieldElement(out)
    }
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

    /// Fused `dst = carry(a + k_p*p - (b << sh_b))` in a single pass (`mag(dst) = 1`).
    #[inline]
    pub(crate) fn sub_shl_carry_into(dst: &mut Self, a: &Self, b: &Self, sh_b: u32, k_p: u64) {
        let kp_limb = k_p * LIMB_MASK;
        let mut c = 0u64;
        for i in 0..(LIMBS - 1) {
            let v = a.0[i] + kp_limb - (b.0[i] << sh_b) + c;
            c = v >> LIMB_BITS;
            dst.0[i] = v & LIMB_MASK;
        }
        let v = a.0[LIMBS - 1] + k_p * TOP_MASK - (b.0[LIMBS - 1] << sh_b) + c;
        dst.0[LIMBS - 1] = v & TOP_MASK;
        dst.0[0] += v >> TOP_BITS;
    }

    /// Fused `dst = carry(a + k_p*p - b - (c_fe << sh_c))` in a single pass (`mag(dst) = 1`).
    #[inline]
    pub(crate) fn sub_two_shl_carry_into(
        dst: &mut Self,
        a: &Self,
        b: &Self,
        c_fe: &Self,
        sh_c: u32,
        k_p: u64,
    ) {
        let kp_limb = k_p * LIMB_MASK;
        let mut carry = 0u64;
        for i in 0..(LIMBS - 1) {
            let v = a.0[i] + kp_limb - b.0[i] - (c_fe.0[i] << sh_c) + carry;
            carry = v >> LIMB_BITS;
            dst.0[i] = v & LIMB_MASK;
        }
        let v =
            a.0[LIMBS - 1] + k_p * TOP_MASK - b.0[LIMBS - 1] - (c_fe.0[LIMBS - 1] << sh_c) + carry;
        dst.0[LIMBS - 1] = v & TOP_MASK;
        dst.0[0] += v >> TOP_BITS;
    }

    /// Limb-wise negate without carry (`k_p*p - self`).
    #[inline]
    pub(crate) fn negate_ref_lazy(&self, k_p: u64) -> Self {
        let mut r = [0u64; LIMBS];
        let kp_limb = k_p * LIMB_MASK;
        for i in 0..(LIMBS - 1) {
            r[i] = kp_limb - self.0[i];
        }
        r[LIMBS - 1] = k_p * TOP_MASK - self.0[LIMBS - 1];
        FieldElement(r)
    }

    /// Limb-wise add by reference without carry (`mag(out) = mag(a) + mag(b)`).
    #[inline]
    pub(crate) fn add_ref_lazy(&self, b: &Self) -> Self {
        let mut r = [0u64; LIMBS];
        for i in 0..LIMBS {
            r[i] = self.0[i] + b.0[i];
        }
        FieldElement(r)
    }

    /// Limb-wise subtract without carry: `self + k_p * p - b`.
    /// Requires `k_p >= mag(b) + 1` (e.g. `k_p = 2` when `b` has `mag = 1`).
    /// Output has `mag(out) <= mag(self) + k_p`.
    #[inline]
    pub(crate) fn sub_ref_lazy(&self, b: &Self, k_p: u64) -> Self {
        let mut r = [0u64; LIMBS];
        let kp_limb = k_p * LIMB_MASK;
        for i in 0..(LIMBS - 1) {
            r[i] = self.0[i] + kp_limb - b.0[i];
        }
        r[LIMBS - 1] = self.0[LIMBS - 1] + k_p * TOP_MASK - b.0[LIMBS - 1];
        FieldElement(r)
    }

    /// Limb-wise double subtract without carry: `self + k_p * p - b - c`.
    /// Requires `k_p >= mag(b) + mag(c) + 1`.
    #[inline]
    pub(crate) fn sub_two_ref_lazy(&self, b: &Self, c: &Self, k_p: u64) -> Self {
        let mut r = [0u64; LIMBS];
        let kp_limb = k_p * LIMB_MASK;
        for i in 0..(LIMBS - 1) {
            r[i] = self.0[i] + kp_limb - b.0[i] - c.0[i];
        }
        r[LIMBS - 1] = self.0[LIMBS - 1] + k_p * TOP_MASK - b.0[LIMBS - 1] - c.0[LIMBS - 1];
        FieldElement(r)
    }

    /// Limb-wise multiply by small integer `k` without carry (`mag(out) = k * mag(self)`).
    #[inline]
    pub(crate) fn mul_int_ref_lazy(&self, k: u64) -> Self {
        let mut r = [0u64; LIMBS];
        for i in 0..LIMBS {
            r[i] = self.0[i] * k;
        }
        FieldElement(r)
    }

    /// Limb-wise left shift without carry (`mag(out) = (1 << shift) * mag(self)`).
    #[inline]
    pub(crate) fn shl_ref_lazy(&self, shift: u32) -> Self {
        let mut r = [0u64; LIMBS];
        for i in 0..LIMBS {
            r[i] = self.0[i] << shift;
        }
        FieldElement(r)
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
    pub(crate) fn mul2(self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..LIMBS {
            r.0[i] = self.0[i] << 1;
        }
        r.carry();
        r
    }

    #[inline]
    pub(crate) fn mul3(self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..LIMBS {
            r.0[i] = self.0[i] * 3;
        }
        r.carry();
        r
    }

    #[inline]
    pub(crate) fn mul4(self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..LIMBS {
            r.0[i] = self.0[i] << 2;
        }
        r.carry();
        r
    }

    #[cfg(test)]
    #[inline]
    pub(crate) fn mul8(self) -> Self {
        let mut r = FE_ZERO;
        for i in 0..LIMBS {
            r.0[i] = self.0[i] << 3;
        }
        r.carry();
        r
    }

    #[inline]
    #[allow(dead_code)]
    pub(crate) fn is_zero(self) -> bool {
        self.is_zero_choice().into()
    }

    #[inline]
    pub(crate) fn is_zero_choice(mut self) -> Choice {
        self.normalize();
        let mut acc = 0u64;
        for limb in self.0 {
            acc |= limb;
        }
        acc.ct_eq(&0)
    }

    #[inline]
    pub(crate) fn is_odd(self) -> bool {
        self.is_odd_u8() != 0
    }

    #[inline]
    pub(crate) fn is_odd_u8(mut self) -> u8 {
        self.normalize();
        (self.0[0] & 1) as u8
    }

    /// Dedicated 45-multiply squaring in GF(2^521 - 1) with sequential running carry.
    #[inline]
    pub(crate) fn sqr(self) -> Self {
        FieldElement(sqr_ref_inner(&self.0))
    }

    #[inline]
    pub(crate) fn sqr_ref(&self) -> Self {
        FieldElement(sqr_ref_inner(&self.0))
    }

    #[inline]
    pub(crate) fn sqr_n(mut self, n: usize) -> Self {
        #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
        if let Some(res) = crate::ecmult_ifma::try_sqr_n_ifma(&self, n) {
            return res;
        }
        #[cfg(all(feature = "std", target_arch = "x86_64"))]
        {
            crate::field_x86_64::sqr_n_asm(&mut self.0, n);
            self
        }
        #[cfg(not(all(feature = "std", target_arch = "x86_64")))]
        {
            for _ in 0..n {
                sqr_inner(&mut self.0);
            }
            self
        }
    }

    /// 9x58 multiplication in GF(2^521 - 1) with sequential running carry.
    #[inline]
    pub(crate) fn mul(self, b: Self) -> Self {
        FieldElement(mul_ref_inner(&self.0, &b.0))
    }

    #[inline]
    pub(crate) fn mul_ref(&self, b: &Self) -> Self {
        FieldElement(mul_ref_inner(&self.0, &b.0))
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

    /// `a^(p−2) mod p`, or 0 if `a == 0`. Constant-time, for secret paths.
    pub(crate) fn inverse(self) -> Self {
        self.pow2_519m1().sqr_n(2).mul(self)
    }

    /// Variable-time modular inverse for public verification data.
    /// Safegcd / Bernstein-Yang (`modinv64_var`). Returns 0 if `a == 0`.
    pub(crate) fn inverse_var(mut self) -> Self {
        self.normalize();
        FieldElement(crate::modinv64::inv_var_limbs(self.0))
    }

    /// Variable-time zero test for public data.
    #[inline]
    pub(crate) fn is_zero_var(self) -> bool {
        self.is_zero_var_ref()
    }

    /// Variable-time zero test by reference with single-carry early exit.
    /// Valid for any unreduced field element with `mag < 2^57`.
    #[inline]
    pub(crate) fn is_zero_var_ref(&self) -> bool {
        let mut t = *self;
        t.carry();
        let l0 = t.0[0];
        if l0 != 0 && l0 != LIMB_MASK {
            return false;
        }
        let mut acc = t.0[LIMBS - 1] ^ TOP_MASK;
        let mut zeros = t.0[LIMBS - 1];
        for i in 0..(LIMBS - 1) {
            acc |= t.0[i] ^ LIMB_MASK;
            zeros |= t.0[i];
        }
        zeros == 0 || acc == 0
    }

    /// Square root mod p (`p ≡ 3 (mod 4)`): `a^((p+1)/4) = a^(2^519)`.
    pub(crate) fn sqrt(self) -> Option<Self> {
        let root = self.sqr_n(519);
        if !root.sqr().sub(self).is_zero_var() {
            return None;
        }
        Some(root)
    }

    /// Simultaneous pair of square roots mod p for two independent field elements.
    pub(crate) fn sqrt_pair(a: Self, b: Self) -> Option<(Self, Self)> {
        #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
        let (ra, rb) = if let Some(pair) = crate::ecmult_ifma::try_sqr_n_2x_ifma(&a, &b, 519) {
            pair
        } else {
            (a.sqr_n(519), b.sqr_n(519))
        };
        #[cfg(not(all(feature = "std", target_arch = "x86_64", has_stable_avx512)))]
        let (ra, rb) = (a.sqr_n(519), b.sqr_n(519));

        if !ra.sqr().sub(a).is_zero_var() || !rb.sqr().sub(b).is_zero_var() {
            return None;
        }
        Some((ra, rb))
    }

    /// Decode a canonical 66-byte big-endian field element (`< 2^521 - 1`).
    #[inline]
    pub(crate) fn from_bytes(be: &[u8]) -> Option<Self> {
        if be.len() != ELEMENT_SIZE || be[0] > 1 {
            return None;
        }
        let w0 = u64::from_be_bytes(be[58..66].try_into().unwrap());
        let w1 = u64::from_be_bytes(be[50..58].try_into().unwrap());
        let w2 = u64::from_be_bytes(be[42..50].try_into().unwrap());
        let w3 = u64::from_be_bytes(be[34..42].try_into().unwrap());
        let w4 = u64::from_be_bytes(be[26..34].try_into().unwrap());
        let w5 = u64::from_be_bytes(be[18..26].try_into().unwrap());
        let w6 = u64::from_be_bytes(be[10..18].try_into().unwrap());
        let w7 = u64::from_be_bytes(be[2..10].try_into().unwrap());
        let w8 = u16::from_be_bytes([be[0], be[1]]) as u64;

        let l0 = w0 & LIMB_MASK;
        let l1 = ((w0 >> 58) | (w1 << 6)) & LIMB_MASK;
        let l2 = ((w1 >> 52) | (w2 << 12)) & LIMB_MASK;
        let l3 = ((w2 >> 46) | (w3 << 18)) & LIMB_MASK;
        let l4 = ((w3 >> 40) | (w4 << 24)) & LIMB_MASK;
        let l5 = ((w4 >> 34) | (w5 << 30)) & LIMB_MASK;
        let l6 = ((w5 >> 28) | (w6 << 36)) & LIMB_MASK;
        let l7 = ((w6 >> 22) | (w7 << 42)) & LIMB_MASK;
        let l8 = (w7 >> 16) | (w8 << 48);

        let diff = (l0 ^ LIMB_MASK)
            | (l1 ^ LIMB_MASK)
            | (l2 ^ LIMB_MASK)
            | (l3 ^ LIMB_MASK)
            | (l4 ^ LIMB_MASK)
            | (l5 ^ LIMB_MASK)
            | (l6 ^ LIMB_MASK)
            | (l7 ^ LIMB_MASK)
            | (l8 ^ TOP_MASK);
        if diff == 0 {
            return None;
        }
        Some(FieldElement([l0, l1, l2, l3, l4, l5, l6, l7, l8]))
    }

    /// Encode to canonical 66-byte big-endian representation (branchless).
    #[inline]
    pub(crate) fn to_bytes(mut self) -> [u8; ELEMENT_SIZE] {
        self.normalize();
        let l = self.0;
        let w0 = l[0] | (l[1] << 58);
        let w1 = (l[1] >> 6) | (l[2] << 52);
        let w2 = (l[2] >> 12) | (l[3] << 46);
        let w3 = (l[3] >> 18) | (l[4] << 40);
        let w4 = (l[4] >> 24) | (l[5] << 34);
        let w5 = (l[5] >> 30) | (l[6] << 28);
        let w6 = (l[6] >> 36) | (l[7] << 22);
        let w7 = (l[7] >> 42) | (l[8] << 16);
        let w8 = (l[8] >> 48) as u16;

        let mut out = [0u8; ELEMENT_SIZE];
        out[0..2].copy_from_slice(&w8.to_be_bytes());
        out[2..10].copy_from_slice(&w7.to_be_bytes());
        out[10..18].copy_from_slice(&w6.to_be_bytes());
        out[18..26].copy_from_slice(&w5.to_be_bytes());
        out[26..34].copy_from_slice(&w4.to_be_bytes());
        out[34..42].copy_from_slice(&w3.to_be_bytes());
        out[42..50].copy_from_slice(&w2.to_be_bytes());
        out[50..58].copy_from_slice(&w1.to_be_bytes());
        out[58..66].copy_from_slice(&w0.to_be_bytes());
        out
    }
}

/// 45-multiply squaring kernel in GF(2^521 - 1).
#[cfg(any(test, not(all(feature = "std", target_arch = "x86_64"))))]
#[inline(always)]
fn sqr_limbs_portable(a: &[u64; 9]) -> [u64; 9] {
    let a0 = a[0];
    let a1 = a[1];
    let a2 = a[2];
    let a3 = a[3];
    let a4 = a[4];
    let a5 = a[5];
    let a6 = a[6];
    let a7 = a[7];
    let a8 = a[8];

    // Shifts stay in u64 (limbs < 2^62 => << 2 < 2^64) so every
    // product compiles to a single 64x64->128 multiply.
    let d0 = a0 << 1;
    let d1 = a1 << 1;
    let d2 = a2 << 1;
    let d3 = a3 << 1;
    let d5 = a5 << 1;
    let d6 = a6 << 1;
    let d7 = a7 << 1;
    let d8 = a8 << 1;

    let q1 = a1 << 2;
    let q2 = a2 << 2;
    let q3 = a3 << 2;
    let q4 = a4 << 2;
    let q5 = a5 << 2;
    let q6 = a6 << 2;
    let q7 = a7 << 2;

    let mut c: u128 = (a0 as u128) * (a0 as u128)
        + (q1 as u128) * (a8 as u128)
        + (q2 as u128) * (a7 as u128)
        + (q3 as u128) * (a6 as u128)
        + (q4 as u128) * (a5 as u128);
    let mut t0 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a1 as u128)
        + (q2 as u128) * (a8 as u128)
        + (q3 as u128) * (a7 as u128)
        + (q4 as u128) * (a6 as u128)
        + (d5 as u128) * (a5 as u128);
    let mut t1 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a2 as u128)
        + (a1 as u128) * (a1 as u128)
        + (q3 as u128) * (a8 as u128)
        + (q4 as u128) * (a7 as u128)
        + (q5 as u128) * (a6 as u128);
    let t2 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a3 as u128)
        + (d1 as u128) * (a2 as u128)
        + (q4 as u128) * (a8 as u128)
        + (q5 as u128) * (a7 as u128)
        + (d6 as u128) * (a6 as u128);
    let t3 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a4 as u128)
        + (d1 as u128) * (a3 as u128)
        + (a2 as u128) * (a2 as u128)
        + (q5 as u128) * (a8 as u128)
        + (q6 as u128) * (a7 as u128);
    let t4 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a5 as u128)
        + (d1 as u128) * (a4 as u128)
        + (d2 as u128) * (a3 as u128)
        + (q6 as u128) * (a8 as u128)
        + (d7 as u128) * (a7 as u128);
    let t5 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a6 as u128)
        + (d1 as u128) * (a5 as u128)
        + (d2 as u128) * (a4 as u128)
        + (a3 as u128) * (a3 as u128)
        + (q7 as u128) * (a8 as u128);
    let t6 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a7 as u128)
        + (d1 as u128) * (a6 as u128)
        + (d2 as u128) * (a5 as u128)
        + (d3 as u128) * (a4 as u128)
        + (d8 as u128) * (a8 as u128);
    let t7 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (d0 as u128) * (a8 as u128)
        + (d1 as u128) * (a7 as u128)
        + (d2 as u128) * (a6 as u128)
        + (d3 as u128) * (a5 as u128)
        + (a4 as u128) * (a4 as u128);
    let t8 = (c as u64) & TOP_MASK;
    c >>= TOP_BITS;

    c += t0 as u128;
    t0 = (c as u64) & LIMB_MASK;
    t1 += (c >> LIMB_BITS) as u64;

    [t0, t1, t2, t3, t4, t5, t6, t7, t8]
}

/// Out-of-line in-place squaring in GF(2^521 - 1).
#[cfg(not(all(feature = "std", target_arch = "x86_64")))]
#[inline(never)]
fn sqr_inner(a: &mut [u64; 9]) {
    *a = sqr_limbs_portable(a);
}

/// Out-of-line out-of-place squaring in GF(2^521 - 1).
#[inline(always)]
fn sqr_ref_inner(a: &[u64; 9]) -> [u64; 9] {
    #[cfg(all(feature = "std", target_arch = "x86_64"))]
    {
        crate::field_x86_64::sqr_ref_x86(a)
    }
    #[cfg(not(all(feature = "std", target_arch = "x86_64")))]
    {
        #[inline(never)]
        fn sqr_portable_outline(a: &[u64; 9]) -> [u64; 9] {
            sqr_limbs_portable(a)
        }
        sqr_portable_outline(a)
    }
}

/// 9x58 multiplication kernel in GF(2^521 - 1).
#[cfg(any(test, not(all(feature = "std", target_arch = "x86_64"))))]
#[inline(always)]
fn mul_limbs_portable(x: &[u64; 9], y: &[u64; 9]) -> [u64; 9] {
    let a0 = x[0];
    let a1 = x[1];
    let a2 = x[2];
    let a3 = x[3];
    let a4 = x[4];
    let a5 = x[5];
    let a6 = x[6];
    let a7 = x[7];
    let a8 = x[8];

    let b0 = y[0];
    let b1 = y[1];
    let b2 = y[2];
    let b3 = y[3];
    let b4 = y[4];
    let b5 = y[5];
    let b6 = y[6];
    let b7 = y[7];
    let b8 = y[8];

    let d1 = a1 << 1;
    let d2 = a2 << 1;
    let d3 = a3 << 1;
    let d4 = a4 << 1;
    let d5 = a5 << 1;
    let d6 = a6 << 1;
    let d7 = a7 << 1;
    let d8 = a8 << 1;

    let mut c: u128 = (a0 as u128) * (b0 as u128)
        + (d1 as u128) * (b8 as u128)
        + (d2 as u128) * (b7 as u128)
        + (d3 as u128) * (b6 as u128)
        + (d4 as u128) * (b5 as u128)
        + (d5 as u128) * (b4 as u128)
        + (d6 as u128) * (b3 as u128)
        + (d7 as u128) * (b2 as u128)
        + (d8 as u128) * (b1 as u128);
    let mut t0 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b1 as u128)
        + (a1 as u128) * (b0 as u128)
        + (d2 as u128) * (b8 as u128)
        + (d3 as u128) * (b7 as u128)
        + (d4 as u128) * (b6 as u128)
        + (d5 as u128) * (b5 as u128)
        + (d6 as u128) * (b4 as u128)
        + (d7 as u128) * (b3 as u128)
        + (d8 as u128) * (b2 as u128);
    let mut t1 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b2 as u128)
        + (a1 as u128) * (b1 as u128)
        + (a2 as u128) * (b0 as u128)
        + (d3 as u128) * (b8 as u128)
        + (d4 as u128) * (b7 as u128)
        + (d5 as u128) * (b6 as u128)
        + (d6 as u128) * (b5 as u128)
        + (d7 as u128) * (b4 as u128)
        + (d8 as u128) * (b3 as u128);
    let t2 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b3 as u128)
        + (a1 as u128) * (b2 as u128)
        + (a2 as u128) * (b1 as u128)
        + (a3 as u128) * (b0 as u128)
        + (d4 as u128) * (b8 as u128)
        + (d5 as u128) * (b7 as u128)
        + (d6 as u128) * (b6 as u128)
        + (d7 as u128) * (b5 as u128)
        + (d8 as u128) * (b4 as u128);
    let t3 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b4 as u128)
        + (a1 as u128) * (b3 as u128)
        + (a2 as u128) * (b2 as u128)
        + (a3 as u128) * (b1 as u128)
        + (a4 as u128) * (b0 as u128)
        + (d5 as u128) * (b8 as u128)
        + (d6 as u128) * (b7 as u128)
        + (d7 as u128) * (b6 as u128)
        + (d8 as u128) * (b5 as u128);
    let t4 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b5 as u128)
        + (a1 as u128) * (b4 as u128)
        + (a2 as u128) * (b3 as u128)
        + (a3 as u128) * (b2 as u128)
        + (a4 as u128) * (b1 as u128)
        + (a5 as u128) * (b0 as u128)
        + (d6 as u128) * (b8 as u128)
        + (d7 as u128) * (b7 as u128)
        + (d8 as u128) * (b6 as u128);
    let t5 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b6 as u128)
        + (a1 as u128) * (b5 as u128)
        + (a2 as u128) * (b4 as u128)
        + (a3 as u128) * (b3 as u128)
        + (a4 as u128) * (b2 as u128)
        + (a5 as u128) * (b1 as u128)
        + (a6 as u128) * (b0 as u128)
        + (d7 as u128) * (b8 as u128)
        + (d8 as u128) * (b7 as u128);
    let t6 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b7 as u128)
        + (a1 as u128) * (b6 as u128)
        + (a2 as u128) * (b5 as u128)
        + (a3 as u128) * (b4 as u128)
        + (a4 as u128) * (b3 as u128)
        + (a5 as u128) * (b2 as u128)
        + (a6 as u128) * (b1 as u128)
        + (a7 as u128) * (b0 as u128)
        + (d8 as u128) * (b8 as u128);
    let t7 = (c as u64) & LIMB_MASK;
    c >>= LIMB_BITS;

    c += (a0 as u128) * (b8 as u128)
        + (a1 as u128) * (b7 as u128)
        + (a2 as u128) * (b6 as u128)
        + (a3 as u128) * (b5 as u128)
        + (a4 as u128) * (b4 as u128)
        + (a5 as u128) * (b3 as u128)
        + (a6 as u128) * (b2 as u128)
        + (a7 as u128) * (b1 as u128)
        + (a8 as u128) * (b0 as u128);
    let t8 = (c as u64) & TOP_MASK;
    c >>= TOP_BITS;

    c += t0 as u128;
    t0 = (c as u64) & LIMB_MASK;
    t1 += (c >> LIMB_BITS) as u64;
    [t0, t1, t2, t3, t4, t5, t6, t7, t8]
}

/// Out-of-line out-of-place `a * b` in GF(2^521 - 1).
#[inline(always)]
fn mul_ref_inner(x: &[u64; 9], y: &[u64; 9]) -> [u64; 9] {
    #[cfg(all(feature = "std", target_arch = "x86_64"))]
    {
        crate::field_x86_64::mul_ref_x86(x, y)
    }
    #[cfg(not(all(feature = "std", target_arch = "x86_64")))]
    {
        #[inline(never)]
        fn mul_portable_outline(x: &[u64; 9], y: &[u64; 9]) -> [u64; 9] {
            mul_limbs_portable(x, y)
        }
        mul_portable_outline(x, y)
    }
}

#[inline]
pub(crate) const fn curve_b() -> FieldElement {
    FE_CURVE_B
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
    fn const_curve_params_match_sec2_bytes() {
        assert_eq!(FE_CURVE_B.to_bytes(), CURVE_B);
        assert_eq!(FE_GX.to_bytes(), CURVE_GX);
        assert_eq!(FE_GY.to_bytes(), CURVE_GY);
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
        assert_eq!(FE_GX.sqr().to_bytes(), FE_GX.mul(FE_GX).to_bytes());
        assert_eq!(FE_GY.sqr().to_bytes(), FE_GY.mul(FE_GY).to_bytes());
        assert_eq!(
            FE_CURVE_B.sqr().to_bytes(),
            FE_CURVE_B.mul(FE_CURVE_B).to_bytes()
        );
        let prod = two.mul(two.inverse());
        assert_eq!(prod.to_bytes(), FE_ONE.to_bytes());
        assert_eq!(two.mul(two.inverse_var()).to_bytes(), FE_ONE.to_bytes());
        assert_eq!(FE_GX.mul(FE_GX.inverse_var()).to_bytes(), FE_ONE.to_bytes());
        assert_eq!(FE_ONE.inverse().to_bytes(), FE_ONE.to_bytes());
        assert_eq!(FE_ONE.inverse_var().to_bytes(), FE_ONE.to_bytes());
        assert!(FE_ZERO.inverse_var().is_zero());
        let pm1_inv = FieldElement::from_bytes(&p_minus_one()).unwrap();
        assert_eq!(
            pm1_inv.mul(pm1_inv.inverse_var()).to_bytes(),
            FE_ONE.to_bytes()
        );
        assert_eq!(
            pm1_inv.inverse_var().to_bytes(),
            pm1_inv.inverse().to_bytes()
        );
        let five = fe(5);
        assert!(five.add(five.negate()).is_zero());
        let pm1 = FieldElement::from_bytes(&p_minus_one()).unwrap();
        assert!(pm1.add(FE_ONE).is_zero());
        assert_eq!(FE_ZERO.sub(FE_ONE).to_bytes(), p_minus_one());
        assert_eq!(pm1.sqr().to_bytes(), FE_ONE.to_bytes());
    }

    #[test]
    fn small_multiples_match_addition() {
        let a = FE_GX;
        assert_eq!(a.mul2().to_bytes(), a.add(a).to_bytes());
        assert_eq!(a.mul3().to_bytes(), a.add(a).add(a).to_bytes());
        assert_eq!(a.mul4().to_bytes(), a.mul2().mul2().to_bytes());
        assert_eq!(a.mul8().to_bytes(), a.mul4().mul2().to_bytes());
    }

    #[test]
    fn sqrt_four_and_non_residue() {
        let four = fe(4);
        let root = four.sqrt().expect("4 is a square");
        assert_eq!(root.sqr().to_bytes(), four.to_bytes());
        let pm1 = FieldElement::from_bytes(&p_minus_one()).unwrap();
        assert!(pm1.sqrt().is_none());
    }

    #[test]
    fn zero_inverse_is_zero_and_sqrt_zero_is_zero() {
        assert!(FE_ZERO.inverse().is_zero());
        assert!(FE_ZERO.sqrt().unwrap().is_zero());
    }

    #[cfg(all(feature = "std", target_arch = "x86_64"))]
    #[test]
    fn x86_64_asm_matches_portable_including_high_magnitude() {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || -> u64 {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s
        };
        // Max magnitude = 8 edge case.
        let max8 = [
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * LIMB_MASK,
            8 * TOP_MASK,
        ];
        let mut out = [0u64; 9];
        crate::field_x86_64::mul_asm(&mut out, &max8, &max8);
        assert_eq!(out, mul_limbs_portable(&max8, &max8));
        crate::field_x86_64::sqr_asm(&mut out, &max8);
        assert_eq!(out, sqr_limbs_portable(&max8));

        for iter in 0..2000 {
            let mag = (iter % 8) as u64 + 1;
            let mut a = [0u64; 9];
            let mut b = [0u64; 9];
            for i in 0..8 {
                a[i] = (next() & LIMB_MASK) * mag;
                b[i] = (next() & LIMB_MASK) * mag;
            }
            a[8] = (next() & TOP_MASK) * mag;
            b[8] = (next() & TOP_MASK) * mag;
            crate::field_x86_64::mul_asm(&mut out, &a, &b);
            assert_eq!(
                out,
                mul_limbs_portable(&a, &b),
                "mul mismatch at iter {iter}"
            );
            crate::field_x86_64::sqr_asm(&mut out, &a);
            assert_eq!(out, sqr_limbs_portable(&a), "sqr mismatch at iter {iter}");
        }
    }
}
