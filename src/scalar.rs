//! Scalar arithmetic modulo the P-521 group order `n`.

use subtle::{Choice, ConditionallySelectable, ConstantTimeEq};
use zeroize::Zeroize;

use crate::ELEMENT_SIZE;

/// SEC 2 §2.6.1 group order.
pub(crate) const CURVE_N: [u8; ELEMENT_SIZE] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09,
];

/// `2^521 − n`. Folding a high 521-bit half multiplies by this constant.
const N_C: [u8; 33] = [
    0x05, 0xae, 0x79, 0x78, 0x7c, 0x40, 0xd0, 0x69, 0x94, 0x80, 0x33, 0xfe, 0xb7, 0x08, 0xf6, 0x5a,
    0x2f, 0xc4, 0x4a, 0x36, 0x47, 0x76, 0x63, 0xb8, 0x51, 0x44, 0x90, 0x48, 0xe1, 0x6e, 0xc7, 0x9b,
    0xf7,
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
    #[cfg(test)]
    pub const ONE: Self = Scalar([1, 0, 0, 0, 0, 0, 0, 0, 0]);

    pub fn is_zero(&self) -> bool {
        self.ct_eq(&Self::ZERO).into()
    }

    pub fn from_bytes(be: &[u8; ELEMENT_SIZE]) -> Option<Self> {
        if !bytes_lt(be, &CURVE_N) {
            return None;
        }
        Some(Self::from_bytes_unchecked(be))
    }

    pub fn from_bytes_unchecked(be: &[u8; ELEMENT_SIZE]) -> Self {
        let mut limbs = [0u64; 9];
        for i in 0..ELEMENT_SIZE {
            let b = be[ELEMENT_SIZE - 1 - i] as u64;
            limbs[i / 8] |= b << (8 * (i % 8));
        }
        Scalar(limbs)
    }

    /// Reduce a 66-byte big-endian integer mod `n`. The input may be `≥ n`.
    pub fn reduce_bytes(be: &[u8; ELEMENT_SIZE]) -> Self {
        let mut bytes = *be;
        while !bytes_lt(&bytes, &CURVE_N) {
            bytes = sub_bytes(&bytes, &CURVE_N);
        }
        Self::from_bytes_unchecked(&bytes)
    }

    pub fn to_bytes(self) -> [u8; ELEMENT_SIZE] {
        let mut out = [0u8; ELEMENT_SIZE];
        for i in 0..ELEMENT_SIZE {
            out[ELEMENT_SIZE - 1 - i] = (self.0[i / 8] >> (8 * (i % 8))) as u8;
        }
        out
    }

    pub fn bit(&self, i: usize) -> bool {
        self.bit_choice(i).into()
    }

    pub fn bit_choice(&self, i: usize) -> Choice {
        if i >= 521 {
            return Choice::from(0);
        }
        Choice::from(((self.0[i / 64] >> (i % 64)) & 1) as u8)
    }

    fn lt_n(self) -> bool {
        bytes_lt(&self.to_bytes(), &CURVE_N)
    }

    fn sub_n(self) -> Self {
        let n = Self::from_bytes_unchecked(&CURVE_N);
        let mut r = [0u64; 9];
        let mut borrow = 0u128;
        for i in 0..9 {
            let d = (self.0[i] as u128)
                .wrapping_sub(n.0[i] as u128)
                .wrapping_sub(borrow);
            r[i] = d as u64;
            borrow = (d >> 127) & 1;
        }
        Scalar(r)
    }

    fn reduce_once(self) -> Self {
        if self.lt_n() { self } else { self.sub_n() }
    }

    pub fn add(self, other: Self) -> Self {
        let mut r = [0u64; 9];
        let mut carry = 0u128;
        for i in 0..9 {
            let sum = self.0[i] as u128 + other.0[i] as u128 + carry;
            r[i] = sum as u64;
            carry = sum >> 64;
        }
        // Two scalars `< n < 2^521` sum to `< 2^522`, which fits in nine u64 limbs.
        Scalar(r).reduce_once().reduce_once()
    }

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
        reduce_wide(&prod)
    }
}

fn bytes_lt(a: &[u8; ELEMENT_SIZE], b: &[u8; ELEMENT_SIZE]) -> bool {
    a.as_slice() < b.as_slice()
}

fn sub_bytes(a: &[u8; ELEMENT_SIZE], b: &[u8; ELEMENT_SIZE]) -> [u8; ELEMENT_SIZE] {
    let mut out = [0u8; ELEMENT_SIZE];
    let mut borrow = 0i16;
    for i in (0..ELEMENT_SIZE).rev() {
        let diff = a[i] as i16 - b[i] as i16 - borrow;
        if diff < 0 {
            out[i] = (diff + 256) as u8;
            borrow = 1;
        } else {
            out[i] = diff as u8;
            borrow = 0;
        }
    }
    out
}

fn reduce_wide(prod: &[u64; 18]) -> Scalar {
    // Product is at most 1042 bits. Fold 2^521 ≡ C (mod n) until the value fits in 521 bits.
    let mut x = *prod;
    for _ in 0..3 {
        x = fold_521(&x);
    }
    let mut bytes = [0u8; ELEMENT_SIZE];
    for i in 0..ELEMENT_SIZE {
        bytes[ELEMENT_SIZE - 1 - i] = (x[i / 8] >> (8 * (i % 8))) as u8;
    }
    Scalar::reduce_bytes(&bytes)
}

fn fold_521(x: &[u64; 18]) -> [u64; 18] {
    let high = shr_521(x);
    let mut low = *x;
    // Keep bits 0..=520. Limb 8 holds bits 512..575, so keep the low 9 bits.
    low[8] &= (1u64 << 9) - 1;
    for limb in low.iter_mut().skip(9) {
        *limb = 0;
    }
    add_wide(&low, &mul_high_by_c(&high))
}

fn shr_521(src: &[u64; 18]) -> [u64; 18] {
    // 521 = 8*64 + 9.
    let mut dst = [0u64; 18];
    for i in 0..18 {
        let j = i + 8;
        if j < 18 {
            dst[i] = src[j] >> 9;
            if j + 1 < 18 {
                dst[i] |= src[j + 1] << (64 - 9);
            }
        }
    }
    dst
}

fn c_limbs() -> [u64; 5] {
    let mut c = [0u64; 5];
    for i in 0..33 {
        let b = N_C[32 - i] as u64;
        c[i / 8] |= b << (8 * (i % 8));
    }
    c
}

fn mul_high_by_c(high: &[u64; 18]) -> [u64; 18] {
    let c = c_limbs();
    let mut out = [0u64; 18];
    for i in 0..18 {
        if high[i] == 0 {
            continue;
        }
        let mut carry = 0u128;
        for j in 0..5 {
            let k = i + j;
            if k >= 18 {
                break;
            }
            let t = out[k] as u128 + (high[i] as u128) * (c[j] as u128) + carry;
            out[k] = t as u64;
            carry = t >> 64;
        }
        let mut k = i + 5;
        while carry != 0 && k < 18 {
            let t = out[k] as u128 + carry;
            out[k] = t as u64;
            carry = t >> 64;
            k += 1;
        }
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

pub(crate) fn bytes_lt_n(s: &[u8; ELEMENT_SIZE]) -> bool {
    bytes_lt(s, &CURVE_N)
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
    fn add_wraps_mod_n() {
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let sum = n1.add(Scalar::ONE);
        assert!(sum.is_zero());
        let two = Scalar::ONE.add(Scalar::ONE);
        assert_eq!(two.to_bytes()[65], 2);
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
        assert_eq!(prod[65], 15, "3*5 bytes = {prod:?}");
        assert!(
            prod[..65].iter().all(|&b| b == 0),
            "3*5 high bytes {prod:?}"
        );

        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        // (n-1)*(n-1) ≡ 1 (mod n)
        let n1sq = n1.mul(n1).to_bytes();
        assert_eq!(n1sq, Scalar::ONE.to_bytes(), "n1^2 = {n1sq:?}");
        // (n-1)*2 ≡ n-2 (mod n)
        let two = Scalar::ONE.add(Scalar::ONE);
        let mut n2 = CURVE_N;
        n2[ELEMENT_SIZE - 1] -= 2;
        assert_eq!(n1.mul(two).to_bytes(), n2);
    }

    #[test]
    fn reduce_bytes_n_plus_one() {
        let mut np1 = CURVE_N;
        np1[ELEMENT_SIZE - 1] += 1;
        assert_eq!(
            Scalar::reduce_bytes(&np1).to_bytes(),
            Scalar::ONE.to_bytes()
        );
    }

    #[test]
    fn reduce_bytes_all_ones_needs_many_subtractions() {
        // 2^528 − 1 ≡ that residue (mod n); the subtract loop runs 128 times.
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
        // 2^521 ≡ C (mod n). C is the 33-byte N_C constant.
        let mut two_521 = [0u64; 18];
        two_521[8] = 1 << 9; // bit 521 = limb 8 bit 9
        let got = reduce_wide(&two_521).to_bytes();
        let mut expect = [0u8; ELEMENT_SIZE];
        expect[ELEMENT_SIZE - 33..].copy_from_slice(&N_C);
        assert_eq!(got, expect);
    }

    #[test]
    fn reduce_known_n1_squared() {
        let prod = [
            7605400668871213120,
            11731872271039165231,
            6621118703756367413,
            5065045473984383503,
            13080322030756380634,
            1100326040365264689,
            17003957291654100536,
            5163392668980047208,
            13753001798343335968,
            15503327422003985133,
            3460211317151318254,
            1881958172975541759,
            18446744073709545798,
            18446744073709551615,
            18446744073709551615,
            18446744073709551615,
            262143,
            0,
        ];
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let mut school = [0u64; 18];
        for i in 0..9 {
            let mut carry = 0u128;
            for j in 0..9 {
                let t = school[i + j] as u128 + (n1.0[i] as u128) * (n1.0[j] as u128) + carry;
                school[i + j] = t as u64;
                carry = t >> 64;
            }
            school[i + 9] = carry as u64;
        }
        assert_eq!(school, prod, "schoolbook n1^2");
        assert_eq!(reduce_wide(&prod).to_bytes(), Scalar::ONE.to_bytes());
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
    fn zero_one_and_mul_by_zero() {
        assert!(Scalar::ZERO.is_zero());
        assert!(!Scalar::ONE.is_zero());
        assert_eq!(Scalar::ONE.to_bytes()[65], 1);
        assert!(Scalar::ONE.to_bytes()[..65].iter().all(|&b| b == 0));
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        assert!(n1.mul(Scalar::ZERO).is_zero());
        assert_eq!(n1.mul(Scalar::ONE).to_bytes(), n1.to_bytes());
        assert_eq!(n1.add(Scalar::ZERO).to_bytes(), n1.to_bytes());
    }

    #[test]
    fn mul_commutative_n_minus_one() {
        let n1 = Scalar::from_bytes(&n_minus_one()).unwrap();
        let two = Scalar::ONE.add(Scalar::ONE);
        assert_eq!(n1.mul(two).to_bytes(), two.mul(n1).to_bytes());
        let three = Scalar::ONE.add(two);
        let left = n1.add(two).add(three);
        let right = three.add(two).add(n1);
        assert_eq!(left.to_bytes(), right.to_bytes());
    }

    #[test]
    fn mul_distributive_small() {
        let mut two_b = [0u8; ELEMENT_SIZE];
        two_b[65] = 2;
        let mut three_b = [0u8; ELEMENT_SIZE];
        three_b[65] = 3;
        let mut five_b = [0u8; ELEMENT_SIZE];
        five_b[65] = 5;
        let two = Scalar::from_bytes_unchecked(&two_b);
        let three = Scalar::from_bytes_unchecked(&three_b);
        let five = Scalar::from_bytes_unchecked(&five_b);
        let left = two.mul(three.add(five));
        let right = two.mul(three).add(two.mul(five));
        assert_eq!(left.to_bytes(), right.to_bytes());
        assert_eq!(left.to_bytes()[65], 16);
    }
}
