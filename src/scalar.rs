//! Scalar arithmetic modulo the P-521 group order `n`.
//!
//! All core scalar operations (`from_bytes`, `reduce_bytes`, `add`, `sub`,
//! `negate`, `half`, `mul`, `to_bytes`) run in constant time with fixed
//! schedules and `subtle` conditional selection.

use subtle::{Choice, ConditionallySelectable, ConstantTimeEq};
use zeroize::Zeroize;

use crate::ELEMENT_SIZE;

/// SEC 2 §2.6.1 group order (big-endian bytes).
#[cfg(test)]
pub(crate) const CURVE_N: [u8; ELEMENT_SIZE] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09,
];

/// SEC 2 §2.6.1 group order in nine little-endian `u64` limbs.
const CURVE_N_LIMBS: [u64; 9] = [
    0xbb6fb71e91386409,
    0x3bb5c9b8899c47ae,
    0x7fcc0148f709a5d0,
    0x51868783bf2f966b,
    0xfffffffffffffffa,
    0xffffffffffffffff,
    0xffffffffffffffff,
    0xffffffffffffffff,
    0x00000000000001ff,
];

/// `2^521 − n` in five little-endian `u64` limbs (`< 2^259`).
const N_C_LIMBS: [u64; 5] = [
    0x449048e16ec79bf7,
    0xc44a36477663b851,
    0x8033feb708f65a2f,
    0xae79787c40d06994,
    0x0000000000000005,
];

/// Scalar mod `n`. Nine little-endian 64-bit limbs (576-bit capacity).
#[derive(Clone, Copy, Debug)]
pub struct Scalar(pub [u64; 9]);

impl Zeroize for Scalar {
    fn zeroize(&mut self) {
        self.0.zeroize();
    }
}

impl ConstantTimeEq for Scalar {
    fn ct_eq(&self, other: &Self) -> Choice {
        self.0.ct_eq(&other.0)
    }
}

impl ConditionallySelectable for Scalar {
    #[inline]
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        let mut out = [0u64; 9];
        for i in 0..9 {
            out[i] = u64::conditional_select(&a.0[i], &b.0[i], choice);
        }
        Scalar(out)
    }
}

impl Scalar {
    pub const ZERO: Self = Scalar([0; 9]);
    #[cfg(any(feature = "alloc", test))]
    pub const ONE: Self = Scalar([1, 0, 0, 0, 0, 0, 0, 0, 0]);

    #[inline]
    pub fn is_zero_choice(&self) -> Choice {
        self.ct_eq(&Self::ZERO)
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.is_zero_choice().into()
    }

    /// Constant-time check `self < n` via unconditional 9-limb subtraction borrow.
    #[inline]
    fn ct_sub_n(self) -> (Self, Choice) {
        let mut r = [0u64; 9];
        let mut borrow = 0u128;
        for i in 0..9 {
            let d = (self.0[i] as u128)
                .wrapping_sub(CURVE_N_LIMBS[i] as u128)
                .wrapping_sub(borrow);
            r[i] = d as u64;
            borrow = (d >> 127) & 1;
        }
        // borrow == 1 iff self < n.
        (Scalar(r), Choice::from(borrow as u8))
    }

    /// Branchless `if self < n { self } else { self - n }`.
    #[inline]
    fn ct_reduce_once(self) -> Self {
        let (diff, lt_n) = self.ct_sub_n();
        Self::conditional_select(&diff, &self, lt_n)
    }

    /// Constant-time canonical decode (`0 <= s < n`).
    #[inline]
    pub fn from_bytes(be: &[u8; ELEMENT_SIZE]) -> Option<Self> {
        let s = Self::from_bytes_unchecked(be);
        let (_, lt_n) = s.ct_sub_n();
        if bool::from(lt_n) { Some(s) } else { None }
    }

    #[inline]
    pub fn from_bytes_unchecked(be: &[u8; ELEMENT_SIZE]) -> Self {
        let w0 = u64::from_be_bytes(be[58..66].try_into().unwrap());
        let w1 = u64::from_be_bytes(be[50..58].try_into().unwrap());
        let w2 = u64::from_be_bytes(be[42..50].try_into().unwrap());
        let w3 = u64::from_be_bytes(be[34..42].try_into().unwrap());
        let w4 = u64::from_be_bytes(be[26..34].try_into().unwrap());
        let w5 = u64::from_be_bytes(be[18..26].try_into().unwrap());
        let w6 = u64::from_be_bytes(be[10..18].try_into().unwrap());
        let w7 = u64::from_be_bytes(be[2..10].try_into().unwrap());
        let w8 = u16::from_be_bytes([be[0], be[1]]) as u64;
        Scalar([w0, w1, w2, w3, w4, w5, w6, w7, w8])
    }

    /// Decode a 256-bit little-endian integer as a scalar (always `< n`).
    #[cfg(feature = "alloc")]
    #[inline]
    pub(crate) fn from_u256_le(bytes: &[u8; 32]) -> Self {
        let w0 = u64::from_le_bytes(bytes[0..8].try_into().unwrap());
        let w1 = u64::from_le_bytes(bytes[8..16].try_into().unwrap());
        let w2 = u64::from_le_bytes(bytes[16..24].try_into().unwrap());
        let w3 = u64::from_le_bytes(bytes[24..32].try_into().unwrap());
        Scalar([w0, w1, w2, w3, 0, 0, 0, 0, 0])
    }

    /// Constant-time reduction of any 66-byte big-endian integer mod `n`.
    ///
    /// Decomposes `be = high * 2^521 + low` (`high <= 127`, `low < 2^521`),
    /// folds `2^521 ≡ C (mod n)` giving `low + high * C < 2*n`, then performs
    /// one branchless conditional subtraction of `n`.
    #[inline]
    pub fn reduce_bytes(be: &[u8; ELEMENT_SIZE]) -> Self {
        let mut s = Self::from_bytes_unchecked(be);
        let high = (s.0[8] >> 9) as u128; // 0..=127
        s.0[8] &= (1u64 << 9) - 1;

        let mut carry = 0u128;
        for i in 0..5 {
            let t = (s.0[i] as u128) + high * (N_C_LIMBS[i] as u128) + carry;
            s.0[i] = t as u64;
            carry = t >> 64;
        }
        for i in 5..9 {
            let t = (s.0[i] as u128) + carry;
            s.0[i] = t as u64;
            carry = t >> 64;
        }
        // `s` is strictly `< 2*n` because `(2^521 - 1) + 127*C < 2*n`.
        s.ct_reduce_once()
    }

    #[inline]
    pub fn to_bytes(self) -> [u8; ELEMENT_SIZE] {
        let mut out = [0u8; ELEMENT_SIZE];
        out[0..2].copy_from_slice(&(self.0[8] as u16).to_be_bytes());
        out[2..10].copy_from_slice(&self.0[7].to_be_bytes());
        out[10..18].copy_from_slice(&self.0[6].to_be_bytes());
        out[18..26].copy_from_slice(&self.0[5].to_be_bytes());
        out[26..34].copy_from_slice(&self.0[4].to_be_bytes());
        out[34..42].copy_from_slice(&self.0[3].to_be_bytes());
        out[42..50].copy_from_slice(&self.0[2].to_be_bytes());
        out[50..58].copy_from_slice(&self.0[1].to_be_bytes());
        out[58..66].copy_from_slice(&self.0[0].to_be_bytes());
        out
    }

    #[cfg(test)]
    #[inline]
    pub fn bit(&self, i: usize) -> bool {
        self.bit_u8(i) != 0
    }

    #[inline]
    pub fn bit_u8(&self, i: usize) -> u8 {
        if i >= 521 {
            return 0;
        }
        ((self.0[i / 64] >> (i % 64)) & 1) as u8
    }

    /// Constant-time `(self + other) mod n`.
    #[inline]
    pub fn add(self, other: Self) -> Self {
        let mut r = [0u64; 9];
        let mut carry = 0u128;
        for i in 0..9 {
            let sum = self.0[i] as u128 + other.0[i] as u128 + carry;
            r[i] = sum as u64;
            carry = sum >> 64;
        }
        // Two scalars `< n < 2^521` sum to `< 2*n < 2^522` (fits in 9 u64 limbs).
        Scalar(r).ct_reduce_once()
    }

    /// Constant-time `-self mod n`.
    #[inline]
    pub fn negate(self) -> Self {
        let mut r = [0u64; 9];
        let mut borrow = 0u128;
        for i in 0..9 {
            let d = (CURVE_N_LIMBS[i] as u128)
                .wrapping_sub(self.0[i] as u128)
                .wrapping_sub(borrow);
            r[i] = d as u64;
            borrow = (d >> 127) & 1;
        }
        Self::conditional_select(&Scalar(r), &Self::ZERO, self.is_zero_choice())
    }

    /// Constant-time `self / 2 mod n` (used for signed-digit comb recoding).
    #[inline]
    pub(crate) fn half(self) -> Self {
        let is_odd = Choice::from((self.0[0] & 1) as u8);
        let mut added = [0u64; 9];
        let mut carry = 0u128;
        for i in 0..9 {
            let sum = self.0[i] as u128 + CURVE_N_LIMBS[i] as u128 + carry;
            added[i] = sum as u64;
            carry = sum >> 64;
        }
        let v = Self::conditional_select(&self, &Scalar(added), is_odd);
        let mut out = [0u64; 9];
        for i in 0..8 {
            out[i] = (v.0[i] >> 1) | (v.0[i + 1] << 63);
        }
        // `self + n < 2*n < 2^522`, so `v.0[8] < 2^10`, top carry is always 0.
        out[8] = v.0[8] >> 1;
        Scalar(out)
    }

    /// Constant-time `(self * other) mod n`.
    pub fn mul(self, other: Self) -> Self {
        let mut prod = [0u64; 18];
        for i in 0..9 {
            let mut carry = 0u128;
            for j in 0..9 {
                let t = prod[i + j] as u128 + (self.0[i] as u128) * (other.0[j] as u128) + carry;
                prod[i + j] = t as u64;
                carry = t >> 64;
            }
            prod[i + 9] = carry as u64;
        }
        let res = reduce_wide(&prod);
        prod.zeroize();
        res
    }

    /// Extract `count` (`1..=16`) bits starting at `offset` (variable-time, public scalars).
    #[inline]
    fn get_bits_var(&self, offset: usize, count: usize) -> u32 {
        let limb = offset >> 6;
        let shift = offset & 63;
        if limb >= 9 {
            return 0;
        }
        let mut val = self.0[limb] >> shift;
        if shift + count > 64 && limb + 1 < 9 {
            val |= self.0[limb + 1] << (64 - shift);
        }
        (val as u32) & ((1u32 << count) - 1)
    }

    /// Variable-time wNAF recoding into `out` (`len` slots, `2 <= w <= 15`).
    /// Returns the number of significant entries (`last_nonzero + 1`, or `0`).
    /// Public verification data only.
    pub(crate) fn wnaf_into(&self, out: &mut [i16], w: usize) -> usize {
        debug_assert!((2..=15).contains(&w));
        let len = out.len();
        out.fill(0);
        let mut last_set_bit: isize = -1;
        let mut bit = 0usize;
        let mut carry = 0i32;

        while bit < len {
            if self.get_bits_var(bit, 1) as i32 == carry {
                bit += 1;
                continue;
            }
            let now = w.min(len - bit);
            let mut word = self.get_bits_var(bit, now) as i32 + carry;
            carry = (word >> (w - 1)) & 1;
            word -= carry << w;
            out[bit] = word as i16;
            last_set_bit = bit as isize;
            bit += now;
        }
        debug_assert_eq!(carry, 0);
        (last_set_bit + 1) as usize
    }

    /// Variable-time wNAF recoding of a public scalar into odd signed digits in
    /// `[-(2^(w-1) - 1), +(2^(w-1) - 1)]`, returning `522` entries (indices `0..522`).
    pub(crate) fn wnaf(&self, w: usize) -> [i16; 522] {
        let mut out = [0i16; 522];
        self.wnaf_into(&mut out, w);
        out
    }

    /// Split `self = w0 + w1·2^261` with `w0 < 2^261` and `w1 < 2^260`.
    #[inline]
    pub(crate) fn split_261(self) -> (Self, Self) {
        let mut w0 = self.0;
        w0[4] &= 0x1f;
        w0[5] = 0;
        w0[6] = 0;
        w0[7] = 0;
        w0[8] = 0;
        let mut w1 = [0u64; 9];
        w1[0] = (self.0[4] >> 5) | (self.0[5] << 59);
        w1[1] = (self.0[5] >> 5) | (self.0[6] << 59);
        w1[2] = (self.0[6] >> 5) | (self.0[7] << 59);
        w1[3] = (self.0[7] >> 5) | (self.0[8] << 59);
        w1[4] = self.0[8] >> 5;
        (Scalar(w0), Scalar(w1))
    }

    /// Half-GCD of `(n, self)` using 64-bit Lehmer steps: returns `(u, u_neg, v)` with
    /// `v · self ≡ ±u (mod n)`, `0 ≤ u < 2^261`, and `0 < v < 2^261`.
    /// `None` if `self == 0`. Public verification data only.
    pub(crate) fn half_gcd(&self) -> Option<(Self, bool, Self)> {
        if self.is_zero() {
            return None;
        }
        let mut a = CURVE_N_LIMBS;
        let mut b = self.0;
        let mut ta = [0u64; 5];
        let mut tb = [1u64, 0, 0, 0, 0];
        // Invariant: b ≡ (-1)^sign_b * tb * self (mod n).
        let mut sign_b = false;

        for _ in 0..600 {
            let bb = u9_bitlen(&b);
            if bb <= 261 {
                break;
            }
            let ba = u9_bitlen(&a);
            if ba < bb {
                return None;
            }

            // Shift >= 261 so top 61-bit prefixes remain >= 2^261 throughout Lehmer steps.
            let shift = if ba > 322 { ba - 61 } else { 261 };
            let mut x = u9_rshift64(&a, shift);
            let mut y = u9_rshift64(&b, shift);
            let (mut u00, mut u01, mut u10, mut u11) = (1u64, 0u64, 0u64, 1u64);
            let mut even = false;
            let mut steps = 0u32;

            loop {
                let (q_lo, q_hi) = if !even {
                    if y <= u10 || x < u01 {
                        break;
                    }
                    ((x - u01) / (y + u11), (x + u00) / (y - u10))
                } else {
                    if y <= u11 || x < u00 {
                        break;
                    }
                    ((x - u00) / (y + u10), (x + u01) / (y - u11))
                };
                if q_lo == 0 || q_lo != q_hi || q_lo >= (1u64 << 30) {
                    break;
                }
                let nu00 = u00 + q_lo * u10;
                let nu01 = u01 + q_lo * u11;
                if nu00 >= (1u64 << 30) || nu01 >= (1u64 << 30) {
                    break;
                }
                let nx = x - q_lo * y;
                if (!even && nx < nu01) || (even && nx < nu00) {
                    break;
                }
                u00 = u10;
                u01 = u11;
                u10 = nu00;
                u11 = nu01;
                x = y;
                y = nx;
                even = !even;
                steps += 1;
                if (!even && y <= u10) || (even && y <= u11) {
                    break;
                }
            }

            if steps > 0 {
                let (na, nb) = if !even {
                    (
                        u9_lincomb_sub(&a, u00, &b, u01),
                        u9_lincomb_sub(&b, u11, &a, u10),
                    )
                } else {
                    (
                        u9_lincomb_sub(&b, u01, &a, u00),
                        u9_lincomb_sub(&a, u10, &b, u11),
                    )
                };
                let nta = u5_lincomb_add(&ta, u00, &tb, u01);
                let ntb = u5_lincomb_add(&ta, u10, &tb, u11);
                a = na;
                b = nb;
                ta = nta;
                tb = ntb;
                sign_b ^= even;
            } else {
                // Single exact Euclid step via binary shift-subtract.
                while u9_cmp(&a, &b) >= 0 {
                    let mut s = u9_bitlen(&a) - bb;
                    if s > 0 {
                        let d = u9_shl(&b, s);
                        if u9_cmp(&a, &d) < 0 {
                            s -= 1;
                        }
                    }
                    u9_sub_shl(&mut a, &b, s);
                    u5_add_shl(&mut ta, &tb, s);
                }
                core::mem::swap(&mut a, &mut b);
                core::mem::swap(&mut ta, &mut tb);
                sign_b = !sign_b;
            }
        }

        if tb == [0u64; 5] || u5_bitlen(&tb) > 261 || u9_bitlen(&b) > 261 {
            return None;
        }
        let u = Scalar(b);
        let mut v_limbs = [0u64; 9];
        v_limbs[..5].copy_from_slice(&tb);
        let v = Scalar(v_limbs);
        let mut rhs = u;
        if sign_b {
            rhs = rhs.negate();
        }
        if v.mul(*self).0 != rhs.0 {
            return None;
        }
        Some((u, sign_b, v))
    }

    /// Extract `w`-bit unsigned window at bit offset `bit_offset` (variable-time,
    /// used in Pippenger MSM on public scalars).
    #[cfg(feature = "alloc")]
    #[inline]
    pub(crate) fn window_u32(&self, bit_offset: usize, w: usize) -> u32 {
        let limb = bit_offset / 64;
        let shift = bit_offset % 64;
        if limb >= 9 {
            return 0;
        }
        let mut val = self.0[limb] >> shift;
        if shift + w > 64 && limb + 1 < 9 {
            val |= self.0[limb + 1] << (64 - shift);
        }
        (val as u32) & ((1u32 << w) - 1)
    }
}

/// Constant-time reduction of a 1042-bit product (`< n^2`) mod `n`.
fn reduce_wide(prod: &[u64; 18]) -> Scalar {
    let mut x = *prod;
    // Three fixed 2^521 ≡ C folds bring any value `< n^2` strictly below `2*n`.
    for _ in 0..3 {
        x = fold_521(&x);
    }
    let mut low = [0u64; 9];
    low.copy_from_slice(&x[..9]);
    x.zeroize();
    Scalar(low).ct_reduce_once()
}

fn fold_521(x: &[u64; 18]) -> [u64; 18] {
    let high = shr_521(x);
    let mut low = *x;
    low[8] &= (1u64 << 9) - 1;
    for limb in low.iter_mut().skip(9) {
        *limb = 0;
    }
    let hc = mul_high_by_c(&high);
    add_wide(&low, &hc)
}

fn shr_521(src: &[u64; 18]) -> [u64; 10] {
    // 521 = 8*64 + 9. `src` has 1152 bits -> at most 631 bits = 10 limbs remain.
    let mut dst = [0u64; 10];
    for i in 0..10 {
        let j = i + 8;
        dst[i] = src[j] >> 9;
        if j + 1 < 18 {
            dst[i] |= src[j + 1] << (64 - 9);
        }
    }
    dst
}

/// Constant-time `high * C` (10 limbs × 5 limbs -> 15 limbs, zero-padded to 18).
/// Fixed schedule with no early exit on zero limbs or zero carry.
fn mul_high_by_c(high: &[u64; 10]) -> [u64; 18] {
    let mut out = [0u64; 18];
    for i in 0..10 {
        let mut carry = 0u128;
        for j in 0..5 {
            let k = i + j;
            let t = out[k] as u128 + (high[i] as u128) * (N_C_LIMBS[j] as u128) + carry;
            out[k] = t as u64;
            carry = t >> 64;
        }
        out[i + 5] = carry as u64;
    }
    out
}

fn add_wide(a: &[u64; 18], b: &[u64; 18]) -> [u64; 18] {
    let mut out = [0u64; 18];
    let mut carry = 0u128;
    for i in 0..18 {
        let s = a[i] as u128 + b[i] as u128 + carry;
        out[i] = s as u64;
        carry = s >> 64;
    }
    out
}

#[inline]
pub(crate) fn bytes_lt_n(s: &[u8; ELEMENT_SIZE]) -> bool {
    Scalar::from_bytes(s).is_some()
}

fn u9_bitlen(a: &[u64; 9]) -> u32 {
    for i in (0..9).rev() {
        if a[i] != 0 {
            return (i as u32) * 64 + (64 - a[i].leading_zeros());
        }
    }
    0
}

fn u9_cmp(a: &[u64; 9], b: &[u64; 9]) -> i8 {
    for i in (0..9).rev() {
        if a[i] > b[i] {
            return 1;
        }
        if a[i] < b[i] {
            return -1;
        }
    }
    0
}

#[inline]
fn u5_bitlen(a: &[u64; 5]) -> u32 {
    for i in (0..5).rev() {
        if a[i] != 0 {
            return (i as u32) * 64 + (64 - a[i].leading_zeros());
        }
    }
    0
}

#[inline]
fn u9_rshift64(a: &[u64; 9], shift: u32) -> u64 {
    let w = (shift / 64) as usize;
    let b = shift % 64;
    if w >= 9 {
        return 0;
    }
    let mut v = a[w] >> b;
    if b != 0 && w + 1 < 9 {
        v |= a[w + 1] << (64 - b);
    }
    v
}

/// Compute `ca * a - cb * b` (guaranteed non-negative, `ca, cb < 2^30`).
#[inline]
fn u9_lincomb_sub(a: &[u64; 9], ca: u64, b: &[u64; 9], cb: u64) -> [u64; 9] {
    let mut out = [0u64; 9];
    let mut acc: i128 = 0;
    for i in 0..9 {
        acc += (a[i] as u128 * ca as u128) as i128 - (b[i] as u128 * cb as u128) as i128;
        out[i] = acc as u64;
        acc >>= 64;
    }
    debug_assert_eq!(acc, 0);
    out
}

/// Compute `ca * a + cb * b` over 5 limbs (`ca, cb < 2^30`).
#[inline]
fn u5_lincomb_add(a: &[u64; 5], ca: u64, b: &[u64; 5], cb: u64) -> [u64; 5] {
    let mut out = [0u64; 5];
    let mut acc: u128 = 0;
    for i in 0..5 {
        acc += (a[i] as u128) * (ca as u128) + (b[i] as u128) * (cb as u128);
        out[i] = acc as u64;
        acc >>= 64;
    }
    debug_assert_eq!(acc, 0);
    out
}

fn u9_sub_shl(a: &mut [u64; 9], b: &[u64; 9], places: u32) {
    let words = (places / 64) as usize;
    let offset = places % 64;
    let mut borrow = 0u128;
    for i in words..9 {
        let mut s = b[i - words] << offset;
        if offset != 0 && i > words {
            s |= b[i - words - 1] >> (64 - offset);
        }
        let d = (a[i] as u128).wrapping_sub(s as u128).wrapping_sub(borrow);
        a[i] = d as u64;
        borrow = (d >> 127) & 1;
    }
    debug_assert_eq!(borrow, 0);
}

fn u5_add_shl(a: &mut [u64; 5], b: &[u64; 5], places: u32) {
    let words = (places / 64) as usize;
    let offset = places % 64;
    let mut carry = 0u128;
    for i in words..5 {
        let mut s = b[i - words] << offset;
        if offset != 0 && i > words {
            s |= b[i - words - 1] >> (64 - offset);
        }
        let sum = (a[i] as u128) + (s as u128) + carry;
        a[i] = sum as u64;
        carry = sum >> 64;
    }
    debug_assert_eq!(carry, 0);
}

fn u9_shl(a: &[u64; 9], places: u32) -> [u64; 9] {
    if places == 0 {
        return *a;
    }
    let words = (places / 64) as usize;
    let offset = places % 64;
    let mut out = [0u64; 9];
    if words >= 9 {
        return out;
    }
    for i in words..9 {
        let mut v = a[i - words] << offset;
        if offset != 0 && i > words {
            v |= a[i - words - 1] >> (64 - offset);
        }
        out[i] = v;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn n_minus_one() -> [u8; ELEMENT_SIZE] {
        let mut n1 = CURVE_N;
        n1[ELEMENT_SIZE - 1] -= 1;
        n1
    }

    #[test]
    fn bytes_roundtrip_n_minus_one() {
        let n1 = n_minus_one();
        let s = Scalar::from_bytes(&n1).expect("n-1 < n");
        assert_eq!(s.to_bytes(), n1);
        assert!(!s.bit(0), "n-1 ends in 0x08");
        assert!(s.bit(3));
        assert!(s.bit(520));
    }

    #[test]
    fn add_negate_half_wrap_mod_n() {
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        assert!(n1.add(Scalar::ONE).is_zero());
        assert_eq!(Scalar::ONE.negate().to_bytes(), n1.to_bytes());
        assert!(Scalar::ZERO.negate().is_zero());
        let two = Scalar::ONE.add(Scalar::ONE);
        assert_eq!(two.half().to_bytes(), Scalar::ONE.to_bytes());
        let half_one = Scalar::ONE.half();
        assert_eq!(half_one.add(half_one).to_bytes(), Scalar::ONE.to_bytes());
        let half_n1 = n1.half();
        assert_eq!(half_n1.add(half_n1).to_bytes(), n1.to_bytes());
    }

    #[test]
    fn mul_small_and_n_minus_one() {
        let mut three_b = [0u8; ELEMENT_SIZE];
        three_b[65] = 3;
        let three = Scalar::from_bytes_unchecked(&three_b);
        let mut five_b = [0u8; ELEMENT_SIZE];
        five_b[65] = 5;
        let five = Scalar::from_bytes_unchecked(&five_b);
        let prod = three.mul(five).to_bytes();
        assert_eq!(prod[65], 15);
        assert!(prod[..65].iter().all(|&b| b == 0));

        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        assert_eq!(n1.mul(n1).to_bytes(), Scalar::ONE.to_bytes());
        let two = Scalar::ONE.add(Scalar::ONE);
        let mut n2 = CURVE_N;
        n2[ELEMENT_SIZE - 1] -= 2;
        assert_eq!(n1.mul(two).to_bytes(), n2);
    }

    #[test]
    fn reduce_bytes_boundaries() {
        let mut np1 = CURVE_N;
        np1[ELEMENT_SIZE - 1] += 1;
        assert_eq!(
            Scalar::reduce_bytes(&np1).to_bytes(),
            Scalar::ONE.to_bytes()
        );
        assert!(Scalar::reduce_bytes(&CURVE_N).is_zero());

        let got = Scalar::reduce_bytes(&[0xff; ELEMENT_SIZE]).to_bytes();
        let expect = [
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0x02, 0xd7, 0x3c, 0xbc, 0x3e, 0x20, 0x68, 0x34, 0xca, 0x40,
            0x19, 0xff, 0x5b, 0x84, 0x7b, 0x2d, 0x17, 0xe2, 0x25, 0x1b, 0x23, 0xbb, 0x31, 0xdc,
            0x28, 0xa2, 0x48, 0x24, 0x70, 0xb7, 0x63, 0xcd, 0xfb, 0x7f,
        ];
        assert_eq!(got, expect);
        assert!(bytes_lt_n(&got));
    }

    #[test]
    fn fold_two_to_521_is_c() {
        let mut two_521 = [0u64; 18];
        two_521[8] = 1 << 9;
        let got = reduce_wide(&two_521);
        let mut expect = [0u64; 9];
        expect[..5].copy_from_slice(&N_C_LIMBS);
        assert_eq!(got.0, expect);
    }

    #[test]
    fn rejects_n_and_above() {
        assert!(Scalar::from_bytes(&CURVE_N).is_none());
        let mut above = CURVE_N;
        above[ELEMENT_SIZE - 1] += 1;
        assert!(Scalar::from_bytes(&above).is_none());
        assert!(Scalar::from_bytes(&[0xff; ELEMENT_SIZE]).is_none());
        assert!(Scalar::from_bytes(&[0u8; ELEMENT_SIZE]).is_some());
    }

    #[test]
    fn wnaf_reconstructs_scalar() {
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let mut rnd = [0u8; ELEMENT_SIZE];
        rnd[1] = 0x5a;
        rnd[17] = 0xff;
        rnd[40] = 0x81;
        rnd[65] = 0x7f;
        let s_rnd = Scalar::from_bytes(&rnd).unwrap();
        for s in [Scalar::ZERO, Scalar::ONE, n1, s_rnd] {
            for w in [4usize, 5, 8] {
                let naf = s.wnaf(w);
                let mut acc = Scalar::ZERO;
                for &d in naf.iter().rev() {
                    acc = acc.add(acc);
                    if d > 0 {
                        let mut b = [0u8; 66];
                        b[64] = (d >> 8) as u8;
                        b[65] = d as u8;
                        acc = acc.add(Scalar::from_bytes_unchecked(&b));
                    } else if d < 0 {
                        let mut b = [0u8; 66];
                        let abs = (-d) as u16;
                        b[64] = (abs >> 8) as u8;
                        b[65] = abs as u8;
                        acc = acc.add(Scalar::from_bytes_unchecked(&b).negate());
                    }
                }
                assert_eq!(acc.to_bytes(), s.to_bytes(), "wnaf w={w}");
            }
        }
    }

    fn scalar_from_u64(v: u64) -> Scalar {
        Scalar([v, 0, 0, 0, 0, 0, 0, 0, 0])
    }

    fn check_half_gcd(e: Scalar) {
        let (u, u_neg, v) = e.half_gcd().expect("nonzero e");
        assert!(!v.is_zero());
        assert!(u.0[4] < 0x20 && u.0[5] == 0 && u.0[6] == 0 && u.0[7] == 0 && u.0[8] == 0);
        assert!(v.0[4] < 0x20 && v.0[5] == 0 && v.0[6] == 0 && v.0[7] == 0 && v.0[8] == 0);
        let lhs = v.mul(e);
        let rhs = if u_neg { u.negate() } else { u };
        assert_eq!(lhs.0, rhs.0);
    }

    #[test]
    fn half_gcd_edges_and_random() {
        assert!(Scalar::ZERO.half_gcd().is_none());
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let mut two_261 = [0u64; 9];
        two_261[4] = 0x20;
        let edges = [
            Scalar::ONE,
            scalar_from_u64(2),
            n1,
            n1.add(n1),
            Scalar(two_261),
            Scalar(two_261).add(n1),
            Scalar(two_261).add(Scalar::ONE),
            {
                let mut b = [0u64; 9];
                b[8] = 1 << 8;
                Scalar(b)
            },
            scalar_from_u64(1 << 4),
        ];
        for e in edges {
            check_half_gcd(e);
        }
        let mut rnd = [0u8; ELEMENT_SIZE];
        rnd[1] = 0x5a;
        rnd[17] = 0xff;
        rnd[40] = 0x81;
        rnd[65] = 0x7f;
        check_half_gcd(Scalar::from_bytes(&rnd).unwrap());
        let mut fa = Scalar::ONE;
        let mut fb = Scalar::ONE;
        for _ in 0..370 {
            let fnxt = fa.add(fb);
            fa = fb;
            fb = fnxt;
        }
        check_half_gcd(fa);
    }

    #[test]
    fn split_261_reconstructs() {
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let mut rnd = [0u8; ELEMENT_SIZE];
        rnd[1] = 0x5a;
        rnd[17] = 0xff;
        rnd[40] = 0x81;
        rnd[65] = 0x7f;
        let mut two_261 = Scalar::ZERO;
        two_261.0[4] = 0x20;
        for s in [
            Scalar::ZERO,
            Scalar::ONE,
            n1,
            Scalar::from_bytes(&rnd).unwrap(),
        ] {
            let (w0, w1) = s.split_261();
            assert!(w0.0[4] < 0x20 && w0.0[5] == 0);
            assert!(w1.0[4] < 0x10 && w1.0[5] == 0);
            assert_eq!(w0.add(w1.mul(two_261)).0, s.0);
        }
    }
}
