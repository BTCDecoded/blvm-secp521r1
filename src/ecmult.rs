//! Point multiplication. Verify uses a left-to-right double-and-add on public
//! scalars. Secret paths use a Montgomery ladder.

use subtle::{Choice, ConditionallySelectable};

use crate::group::{Affine, JAC_INF, Jacobian, generator, negate_affine};
use crate::scalar::Scalar;

/// Variable-time `k·P` for public scalars.
#[cfg(test)]
pub(crate) fn mul_affine(p: Affine, k: &Scalar) -> Option<Affine> {
    let mut acc = JAC_INF;
    for i in (0..521).rev() {
        acc = acc.double();
        if k.bit(i) {
            acc = acc.add_affine(p);
        }
    }
    acc.to_affine()
}

/// Variable-time `k·G`.
#[cfg(test)]
pub(crate) fn mul_generator(k: &Scalar) -> Option<Affine> {
    mul_affine(generator(), k)
}

fn cmov_jac(a: &mut Jacobian, b: &mut Jacobian, choice: Choice) {
    let t = Jacobian::conditional_select(a, b, choice);
    *b = Jacobian::conditional_select(b, a, choice);
    *a = t;
}

/// Constant-time `k·G` Montgomery ladder. `k` is a secret scalar in `1..n`.
pub(crate) fn mul_generator_const(k: &Scalar) -> Option<Affine> {
    let g = generator();
    let mut r0 = JAC_INF;
    let mut r1 = Jacobian::from_affine(g);
    for i in (0..521).rev() {
        let bit = Choice::from(u8::from(k.bit(i)));
        cmov_jac(&mut r0, &mut r1, bit);
        let sum = r0.add_jacobian(r1);
        let doubled = r0.double();
        r1 = sum;
        r0 = doubled;
        cmov_jac(&mut r0, &mut r1, bit);
    }
    r0.to_affine()
}

/// Hashstone: `s·G − e·P`.
pub(crate) fn mul_s_g_minus_e_p(s: &Scalar, e: &Scalar, p: Affine) -> Option<Affine> {
    let g = generator();
    let neg_p = negate_affine(p);
    let g_minus_p = Jacobian::from_affine(g).add_affine(neg_p).to_affine();
    let mut acc = JAC_INF;
    for i in (0..521).rev() {
        acc = acc.double();
        match (s.bit(i), e.bit(i)) {
            (true, true) => {
                if let Some(pt) = g_minus_p {
                    acc = acc.add_affine(pt);
                }
            }
            (true, false) => acc = acc.add_affine(g),
            (false, true) => acc = acc.add_affine(neg_p),
            (false, false) => {}
        }
    }
    acc.to_affine()
}

/// Delving: `s·G − e·P` with a 66-byte challenge that may be `≥ n` as an integer
/// but is a 512-bit value so it is already `< n`.
pub(crate) fn mul_s_g_minus_e_p_bytes(s: &Scalar, e: &[u8; 66], p: Affine) -> Option<Affine> {
    mul_s_g_minus_e_p(s, &Scalar::from_bytes_unchecked(e), p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::encoding::encode_packed66;
    use crate::group::Jacobian;
    use crate::scalar::Scalar;

    fn scalar_u8(v: u8) -> Scalar {
        let mut b = [0u8; 66];
        b[65] = v;
        Scalar::from_bytes(&b).unwrap()
    }

    #[test]
    fn gen_one_two_zero() {
        let g = generator();
        let one = mul_generator(&scalar_u8(1)).unwrap();
        assert_eq!(encode_packed66(one), encode_packed66(g));
        let two = mul_generator(&scalar_u8(2)).unwrap();
        let doubled = Jacobian::from_affine(g).double().to_affine().unwrap();
        assert_eq!(encode_packed66(two), encode_packed66(doubled));
        assert!(mul_generator(&Scalar::ZERO).is_none());
        assert!(mul_generator_const(&scalar_u8(1)).is_some());
    }

    #[test]
    fn shamir_matches_sequential() {
        let p = mul_generator(&scalar_u8(2)).unwrap();
        let s = scalar_u8(5);
        let e = scalar_u8(3);
        let shamir = mul_s_g_minus_e_p(&s, &e, p).unwrap();
        // 5G - 3*(2G) = -G
        let expect = crate::group::negate_affine(generator());
        assert_eq!(encode_packed66(shamir), encode_packed66(expect));

        let seq_s = mul_generator(&s).unwrap();
        let seq_e = mul_affine(p, &e).unwrap();
        let seq = Jacobian::from_affine(seq_s)
            .add_affine(crate::group::negate_affine(seq_e))
            .to_affine()
            .unwrap();
        assert_eq!(encode_packed66(shamir), encode_packed66(seq));

        let zero = Scalar::ZERO;
        let one = scalar_u8(1);
        let s0 = mul_s_g_minus_e_p(&zero, &one, generator()).unwrap();
        assert_eq!(
            encode_packed66(s0),
            encode_packed66(crate::group::negate_affine(generator()))
        );
        assert!(mul_s_g_minus_e_p(&one, &one, generator()).is_none());
    }

    #[test]
    fn ladder_matches_vartime_for_small_scalars() {
        for v in 1u8..=16 {
            let k = scalar_u8(v);
            assert_eq!(
                encode_packed66(mul_generator_const(&k).unwrap()),
                encode_packed66(mul_generator(&k).unwrap()),
                "k={v}"
            );
        }
    }
}
