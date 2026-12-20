//! Affine and Jacobian points on P-521 (`y² = x³ − 3x + b`).

use subtle::{Choice, ConditionallySelectable};

use crate::field::{FE_ONE, FE_ZERO, FieldElement, curve_b};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Affine {
    pub x: FieldElement,
    pub y: FieldElement,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Jacobian {
    pub x: FieldElement,
    pub y: FieldElement,
    pub z: FieldElement,
    pub infinity: bool,
}

pub(crate) const JAC_INF: Jacobian = Jacobian {
    x: FE_ZERO,
    y: FE_ZERO,
    z: FE_ZERO,
    infinity: true,
};

impl ConditionallySelectable for Jacobian {
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        let ai = a.infinity as u8;
        let bi = b.infinity as u8;
        Jacobian {
            x: FieldElement::conditional_select(&a.x, &b.x, choice),
            y: FieldElement::conditional_select(&a.y, &b.y, choice),
            z: FieldElement::conditional_select(&a.z, &b.z, choice),
            infinity: u8::conditional_select(&ai, &bi, choice) != 0,
        }
    }
}

impl Jacobian {
    pub(crate) fn from_affine(a: Affine) -> Self {
        Jacobian {
            x: a.x,
            y: a.y,
            z: FE_ONE,
            infinity: false,
        }
    }

    fn infinity_choice(self) -> Choice {
        Choice::from(self.infinity as u8) | self.z.is_zero_choice()
    }

    fn double_inner(self) -> Self {
        let delta = self.z.sqr();
        let gamma = self.y.sqr();
        let beta = self.x.mul(gamma);
        let t = self.x.sub(delta).mul(self.x.add(delta));
        let alpha = t.mul_pow2(1).add(t);
        let x = alpha.sqr().sub(beta.mul_pow2(3));
        let z = self.y.add(self.z).sqr().sub(gamma).sub(delta);
        let y = alpha
            .mul(beta.mul_pow2(2).sub(x))
            .sub(gamma.sqr().mul_pow2(3));
        Jacobian {
            x,
            y,
            z,
            infinity: false,
        }
    }

    /// Complete doubling. Infinity stays infinity; the field ops always run.
    pub(crate) fn double(self) -> Self {
        let doubled = self.double_inner();
        Jacobian::conditional_select(&doubled, &self, self.infinity_choice())
    }

    fn add_affine_inner(self, b: Affine) -> Self {
        let z1z1 = self.z.sqr();
        let u2 = b.x.mul(z1z1);
        let s2 = b.y.mul(self.z.mul(z1z1));
        let h = u2.sub(self.x);
        let r = s2.sub(self.y);
        let hh = h.sqr();
        let hhh = h.mul(hh);
        let v = self.x.mul(hh);
        let x = r.sqr().sub(hhh).sub(v.mul_pow2(1));
        let y = r.mul(v.sub(x)).sub(self.y.mul(hhh));
        let z = self.z.mul(h);
        Jacobian {
            x,
            y,
            z,
            infinity: false,
        }
    }

    /// Complete mixed addition. Always evaluates add, double, and the infinity
    /// cases, then selects with `subtle`.
    pub(crate) fn add_affine(self, b: Affine) -> Self {
        let z1z1 = self.z.sqr();
        let u2 = b.x.mul(z1z1);
        let s2 = b.y.mul(self.z.mul(z1z1));
        let h = u2.sub(self.x);
        let r = s2.sub(self.y);
        let h_zero = h.is_zero_choice();
        let r_zero = r.is_zero_choice();
        let added = self.add_affine_inner(b);
        let doubled = self.double();
        let self_inf = self.infinity_choice();
        let out = Jacobian::conditional_select(&added, &doubled, h_zero & r_zero);
        let out = Jacobian::conditional_select(&out, &JAC_INF, h_zero & !r_zero);
        Jacobian::conditional_select(&out, &Self::from_affine(b), self_inf)
    }

    pub(crate) fn add_jacobian(self, other: Self) -> Self {
        let other_inf = other.infinity_choice();
        let z = FieldElement::conditional_select(&other.z, &FE_ONE, other_inf);
        let zinv = z.inverse();
        let zinv2 = zinv.sqr();
        let aff = Affine {
            x: other.x.mul(zinv2),
            y: other.y.mul(zinv.mul(zinv2)),
        };
        let added = self.add_affine(aff);
        let out = Jacobian::conditional_select(&added, &self, other_inf);
        Jacobian::conditional_select(&out, &other, self.infinity_choice())
    }

    pub(crate) fn to_affine(self) -> Option<Affine> {
        let inf = self.infinity_choice();
        let z = FieldElement::conditional_select(&self.z, &FE_ONE, inf);
        let zinv = z.inverse();
        let zinv2 = zinv.sqr();
        let point = Affine {
            x: self.x.mul(zinv2),
            y: self.y.mul(zinv.mul(zinv2)),
        };
        if bool::from(inf) { None } else { Some(point) }
    }
}

pub(crate) fn generator() -> Affine {
    Affine {
        x: FieldElement::from_bytes(&crate::field::CURVE_GX).expect("valid GX"),
        y: FieldElement::from_bytes(&crate::field::CURVE_GY).expect("valid GY"),
    }
}

pub(crate) fn lift_x_even(x_bytes: &[u8]) -> Option<Affine> {
    lift_x_with_parity_bytes(x_bytes, false)
}

pub(crate) fn lift_x_with_parity(x: FieldElement, odd: bool) -> Option<Affine> {
    let three = FE_ONE.add(FE_ONE).add(FE_ONE);
    let rhs = x.sqr().sub(three).mul(x).add(curve_b());
    let mut y = rhs.sqrt()?;
    if y.is_odd() != odd {
        y = y.negate();
    }
    if y.is_odd() != odd {
        return None;
    }
    Some(Affine { x, y })
}

fn lift_x_with_parity_bytes(x_bytes: &[u8], odd: bool) -> Option<Affine> {
    let x = FieldElement::from_bytes(x_bytes)?;
    lift_x_with_parity(x, odd)
}

pub(crate) fn negate_affine(p: Affine) -> Affine {
    Affine {
        x: p.x,
        y: p.y.negate(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ecmult::mul_generator;
    use crate::field::{CURVE_GX, CURVE_GY};
    use crate::scalar::{CURVE_N, Scalar};

    fn on_curve(p: Affine) -> bool {
        let three = FE_ONE.add(FE_ONE).add(FE_ONE);
        let rhs = p.x.sqr().sub(three).mul(p.x).add(curve_b());
        p.y.sqr().to_bytes() == rhs.to_bytes()
    }

    #[test]
    fn generator_matches_sec2() {
        let g = generator();
        assert_eq!(g.x.to_bytes(), CURVE_GX);
        assert_eq!(g.y.to_bytes(), CURVE_GY);
        assert!(on_curve(g));
        assert!(!g.y.is_odd());
    }

    #[test]
    fn double_matches_add() {
        let g = generator();
        let doubled = Jacobian::from_affine(g).double().to_affine().unwrap();
        let added = Jacobian::from_affine(g).add_affine(g).to_affine().unwrap();
        assert_eq!(doubled.x.to_bytes(), added.x.to_bytes());
        assert_eq!(doubled.y.to_bytes(), added.y.to_bytes());
        assert!(on_curve(doubled));
    }

    #[test]
    fn n_times_g_is_infinity() {
        let mut n1 = CURVE_N;
        n1[65] -= 1;
        let k = Scalar::from_bytes(&n1).unwrap();
        let p = mul_generator(&k).expect("(n-1)G");
        let sum = Jacobian::from_affine(p).add_affine(generator());
        assert!(sum.to_affine().is_none(), "nG must be infinity");
    }

    #[test]
    fn lift_x_recovers_generator_and_negation() {
        let g = generator();
        let even = lift_x_even(&CURVE_GX).unwrap();
        assert_eq!(even.y.to_bytes(), g.y.to_bytes());
        let odd = lift_x_with_parity(g.x, true).unwrap();
        assert_eq!(odd.y.to_bytes(), g.y.negate().to_bytes());
        assert!(on_curve(odd));
    }

    #[test]
    fn x_zero_is_on_curve() {
        let zero = [0u8; 66];
        let p = lift_x_even(&zero).expect("x=0 lifts");
        assert!(on_curve(p));
        assert!(!p.y.is_odd());
    }

    #[test]
    fn complete_add_and_double_cover_infinity_and_inverses() {
        let g = generator();
        let inf_plus_g = JAC_INF.add_affine(g).to_affine().unwrap();
        assert_eq!(inf_plus_g.x.to_bytes(), g.x.to_bytes());
        assert_eq!(inf_plus_g.y.to_bytes(), g.y.to_bytes());
        assert!(JAC_INF.double().to_affine().is_none());
        let two = Jacobian::from_affine(g).double().to_affine().unwrap();
        let two_add = Jacobian::from_affine(g).add_affine(g).to_affine().unwrap();
        assert_eq!(two.x.to_bytes(), two_add.x.to_bytes());
        assert_eq!(two.y.to_bytes(), two_add.y.to_bytes());
        let sum_jj = Jacobian::from_affine(g)
            .add_jacobian(Jacobian::from_affine(g))
            .to_affine()
            .unwrap();
        assert_eq!(sum_jj.x.to_bytes(), two.x.to_bytes());
        assert!(
            JAC_INF
                .add_jacobian(Jacobian::from_affine(g))
                .to_affine()
                .is_some()
        );
        assert!(
            Jacobian::from_affine(g)
                .add_jacobian(JAC_INF)
                .to_affine()
                .is_some()
        );
        let neg = negate_affine(g);
        assert!(
            Jacobian::from_affine(g)
                .add_affine(neg)
                .to_affine()
                .is_none()
        );
    }

    #[test]
    fn jacobian_roundtrip_and_negation() {
        let g = generator();
        let back = Jacobian::from_affine(g).to_affine().unwrap();
        assert_eq!(back.x.to_bytes(), g.x.to_bytes());
        assert_eq!(back.y.to_bytes(), g.y.to_bytes());
        let neg = negate_affine(g);
        assert_eq!(neg.x.to_bytes(), g.x.to_bytes());
        assert_eq!(neg.y.to_bytes(), g.y.negate().to_bytes());
        assert!(on_curve(neg));
        let sum = Jacobian::from_affine(g).add_affine(neg);
        assert!(sum.to_affine().is_none(), "G + (-G) must be infinity");
    }

    #[test]
    fn three_g_on_curve_and_add_commutes() {
        let g = generator();
        let two = Jacobian::from_affine(g).double();
        let three_a = two.add_affine(g).to_affine().unwrap();
        let three_b = Jacobian::from_affine(g).add_affine(two.to_affine().unwrap());
        let three_b = three_b.to_affine().unwrap();
        assert_eq!(three_a.x.to_bytes(), three_b.x.to_bytes());
        assert_eq!(three_a.y.to_bytes(), three_b.y.to_bytes());
        assert!(on_curve(three_a));
    }
}
