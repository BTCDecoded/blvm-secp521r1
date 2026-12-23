//! Affine, homogeneous projective (complete CT), and Jacobian (fast var-time)
//! points on NIST P-521 (`y² = x³ − 3x + b`).
//!
//! Secret paths use [`Projective`] with the Renes–Costello–Batina (2015,
//! ePrint 2015/1060) complete addition and doubling formulas for `a = -3`
//! (Algorithms 4, 5, and 6): zero branches, zero special cases for infinity,
//! doubling, or inverses, and zero per-step inversions.
//!
//! Public verification and multi-scalar multiplication use [`Jacobian`] with
//! fast variable-time formulas (`dbl-2001-b`, `madd-2007-bl`, `add-2007-bl`).

#[cfg(feature = "alloc")]
use alloc::vec::Vec;
use subtle::{Choice, ConditionallySelectable};

use crate::field::{FE_CURVE_B, FE_ONE, FE_THREE, FE_ZERO, FieldElement, curve_b};
#[cfg(any(feature = "alloc", test))]
use crate::field::{FE_GX, FE_GY};

#[derive(Clone, Copy, Debug)]
pub(crate) struct Affine {
    pub x: FieldElement,
    pub y: FieldElement,
}

impl ConditionallySelectable for Affine {
    #[inline]
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        Affine {
            x: FieldElement::conditional_select(&a.x, &b.x, choice),
            y: FieldElement::conditional_select(&a.y, &b.y, choice),
        }
    }
}

/// Compile-time SEC 2 §2.6.1 base point `G`.
#[cfg(any(feature = "alloc", test))]
pub(crate) const AFFINE_G: Affine = Affine { x: FE_GX, y: FE_GY };

#[cfg(any(feature = "alloc", test))]
#[inline]
pub(crate) const fn generator() -> Affine {
    AFFINE_G
}

/// Homogeneous projective point `(X : Y : Z)` with infinity `(0 : 1 : 0)`.
///
/// All operations are mathematically complete and branchless.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Projective {
    pub x: FieldElement,
    pub y: FieldElement,
    pub z: FieldElement,
}

pub(crate) const PROJ_INF: Projective = Projective {
    x: FE_ZERO,
    y: FE_ONE,
    z: FE_ZERO,
};

impl ConditionallySelectable for Projective {
    #[inline]
    fn conditional_select(a: &Self, b: &Self, choice: Choice) -> Self {
        Projective {
            x: FieldElement::conditional_select(&a.x, &b.x, choice),
            y: FieldElement::conditional_select(&a.y, &b.y, choice),
            z: FieldElement::conditional_select(&a.z, &b.z, choice),
        }
    }
}

impl Projective {
    #[inline]
    pub(crate) const fn from_affine(a: Affine) -> Self {
        Projective {
            x: a.x,
            y: a.y,
            z: FE_ONE,
        }
    }

    /// Renes–Costello–Batina (2015) Algorithm 4: complete projective addition
    /// for short Weierstrass curves with `a = -3` (12M + 2m_b).
    #[inline]
    pub(crate) fn add_complete(self, other: Self) -> Self {
        let t0 = self.x.mul(other.x);
        let t1 = self.y.mul(other.y);
        let t2 = self.z.mul(other.z);
        let t3 = self.x.add(self.y);
        let t4 = other.x.add(other.y);
        let t3 = t3.mul(t4);
        let t4 = t0.add(t1);
        let t3 = t3.sub(t4);
        let t4 = self.y.add(self.z);
        let x3 = other.y.add(other.z);
        let t4 = t4.mul(x3);
        let x3 = t1.add(t2);
        let t4 = t4.sub(x3);
        let x3 = self.x.add(self.z);
        let y3 = other.x.add(other.z);
        let x3 = x3.mul(y3);
        let y3 = t0.add(t2);
        let y3 = x3.sub(y3);
        let z3 = FE_CURVE_B.mul(t2);
        let x3 = y3.sub(z3);
        let x3 = x3.mul3();
        let z3 = t1.sub(x3);
        let x3 = t1.add(x3);
        let y3 = FE_CURVE_B.mul(y3);
        let t2 = t2.mul3();
        let y3 = y3.sub(t2).sub(t0).mul3();
        let t0 = t0.mul3().sub(t2);
        let t1 = t4.mul(y3);
        let t2 = t0.mul(y3);
        let y3 = x3.mul(z3).add(t2);
        let x3 = t3.mul(x3).sub(t1);
        let z3 = t4.mul(z3).add(t3.mul(t0));
        Projective {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Renes–Costello–Batina (2015) Algorithm 5: complete mixed addition
    /// (`Z2 = 1`) for `a = -3` (11M + 2m_b).
    #[inline]
    pub(crate) fn add_mixed_complete(self, other: Affine) -> Self {
        let t0 = self.x.mul(other.x);
        let t1 = self.y.mul(other.y);
        let t2 = self.z;
        let t3 = self.x.add(self.y).mul(other.x.add(other.y)).sub(t0.add(t1));
        let t4 = other.y.mul(self.z).add(self.y);
        let y3 = other.x.mul(self.z).add(self.x);
        let z3 = FE_CURVE_B.mul(t2);
        let x3 = y3.sub(z3).mul3();
        let z3 = t1.sub(x3);
        let x3 = t1.add(x3);
        let y3 = FE_CURVE_B.mul(y3);
        let t2 = t2.mul3();
        let y3 = y3.sub(t2).sub(t0).mul3();
        let t0 = t0.mul3().sub(t2);
        let t1 = t4.mul(y3);
        let t2 = t0.mul(y3);
        let y3 = x3.mul(z3).add(t2);
        let x3 = t3.mul(x3).sub(t1);
        let z3 = t4.mul(z3).add(t3.mul(t0));
        Projective {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Renes–Costello–Batina (2015) Algorithm 6: complete projective doubling
    /// for `a = -3` (8M + 3S + 2m_b).
    #[inline]
    pub(crate) fn double_complete(self) -> Self {
        let t0 = self.x.sqr();
        let t1 = self.y.sqr();
        let t2 = self.z.sqr();
        let t3 = self.x.mul(self.y).mul2();
        let z3 = self.x.mul(self.z).mul2();
        let y3 = FE_CURVE_B.mul(t2).sub(z3).mul3();
        let x3 = t1.sub(y3);
        let y3 = t1.add(y3).mul(x3);
        let x3 = x3.mul(t3);
        let t2 = t2.mul3();
        let z3 = FE_CURVE_B.mul(z3).sub(t2).sub(t0).mul3();
        let t0 = t0.mul3().sub(t2).mul(z3);
        let y3 = y3.add(t0);
        let t0 = self.y.mul(self.z).mul2();
        let z3 = t0.mul(z3);
        let x3 = x3.sub(z3);
        let z3 = t0.mul(t1).mul4();
        Projective {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Constant-time conversion to affine (`None` iff infinity).
    pub(crate) fn to_affine(self) -> Option<Affine> {
        let inf = self.z.is_zero_choice();
        let z = FieldElement::conditional_select(&self.z, &FE_ONE, inf);
        let zinv = z.inverse();
        let point = Affine {
            x: self.x.mul(zinv),
            y: self.y.mul(zinv),
        };
        if bool::from(inf) { None } else { Some(point) }
    }
}

/// Fast variable-time Jacobian point `(X : Y : Z)` representing `(X/Z², Y/Z³)`.
///
/// Used only on public data (verification, prepared tables, batch MSM).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Jacobian {
    pub x: FieldElement,
    pub y: FieldElement,
    pub z: FieldElement,
    pub infinity: bool,
}

pub(crate) const JAC_INF: Jacobian = Jacobian {
    x: FE_ZERO,
    y: FE_ONE,
    z: FE_ZERO,
    infinity: true,
};

impl Jacobian {
    #[inline]
    pub(crate) const fn from_affine(a: Affine) -> Self {
        Jacobian {
            x: a.x,
            y: a.y,
            z: FE_ONE,
            infinity: false,
        }
    }

    #[inline]
    pub(crate) fn is_infinity(self) -> bool {
        self.infinity || self.z.is_zero_var()
    }

    /// Variable-time Jacobian doubling (`dbl-2001-b` for `a = -3`, 3M + 5S).
    #[inline]
    pub(crate) fn double_var(mut self) -> Self {
        self.double_assign();
        self
    }

    #[inline]
    pub(crate) fn double_assign(&mut self) {
        if self.infinity {
            *self = JAC_INF;
            return;
        }
        let mut delta = self.z;
        delta.sqr_assign();
        let mut gamma = self.y;
        gamma.sqr_assign();
        let mut beta = self.x;
        beta.mul_assign(&gamma);
        let mut alpha = self.x.sub(delta);
        alpha.mul_assign(&self.x.add_lazy(delta));
        alpha = alpha.mul3();
        let mut x = alpha;
        x.sqr_assign();
        x = x.sub(beta.mul8());
        let mut z = self.y.add_lazy(self.z);
        z.sqr_assign();
        z = z.sub(gamma).sub(delta);
        let mut y = beta.mul4().sub(x);
        y.mul_assign(&alpha);
        let mut gamma2 = gamma;
        gamma2.sqr_assign();
        y = y.sub(gamma2.mul8());
        self.x = x;
        self.y = y;
        self.z = z;
        self.infinity = false;
    }

    /// Variable-time mixed Jacobian + Affine addition (`madd-2007-bl`, 7M + 4S).
    #[inline]
    pub(crate) fn add_affine_var(mut self, b: Affine) -> Self {
        self.add_affine_assign(b);
        self
    }

    #[inline]
    pub(crate) fn add_affine_assign(&mut self, b: Affine) {
        if self.infinity {
            *self = Self::from_affine(b);
            return;
        }
        let mut z1z1 = self.z;
        z1z1.sqr_assign();
        let mut u2 = b.x;
        u2.mul_assign(&z1z1);
        let mut s2 = self.z;
        s2.mul_assign(&z1z1);
        s2.mul_assign(&b.y);
        let h = u2.sub(self.x);
        let r = s2.sub(self.y).mul2();
        if h.is_zero_var() {
            if r.is_zero_var() {
                self.double_assign();
                return;
            }
            *self = JAC_INF;
            return;
        }
        let mut hh = h;
        hh.sqr_assign();
        let i = hh.mul4();
        let mut j = h;
        j.mul_assign(&i);
        let mut v = self.x;
        v.mul_assign(&i);
        let mut x = r;
        x.sqr_assign();
        x = x.sub(j).sub(v.mul2());
        let mut y = v.sub(x);
        y.mul_assign(&r);
        let mut yj = j;
        yj.mul_assign(&self.y);
        y = y.sub(yj.mul2());
        let mut z = self.z.add_lazy(h);
        z.sqr_assign();
        z = z.sub(z1z1).sub(hh);
        self.x = x;
        self.y = y;
        self.z = z;
        self.infinity = false;
    }

    /// Variable-time Jacobian + Jacobian addition (`add-2007-bl`, 11M + 5S).
    #[cfg(any(feature = "alloc", test))]
    #[inline]
    pub(crate) fn add_jacobian_var(self, other: Self) -> Self {
        if self.infinity {
            return other;
        }
        if other.infinity {
            return self;
        }
        let z1z1 = self.z.sqr();
        let z2z2 = other.z.sqr();
        let u1 = self.x.mul(z2z2);
        let u2 = other.x.mul(z1z1);
        let s1 = self.y.mul(other.z).mul(z2z2);
        let s2 = other.y.mul(self.z).mul(z1z1);
        let h = u2.sub(u1);
        let r = s2.sub(s1).mul2();
        if h.is_zero_var() {
            if r.is_zero_var() {
                return self.double_var();
            }
            return JAC_INF;
        }
        let i = h.mul2().sqr();
        let j = h.mul(i);
        let v = u1.mul(i);
        let x = r.sqr().sub(j).sub(v.mul2());
        let y = r.mul(v.sub(x)).sub(s1.mul(j).mul2());
        let z = self.z.add_lazy(other.z).sqr().sub(z1z1).sub(z2z2).mul(h);
        Jacobian {
            x,
            y,
            z,
            infinity: false,
        }
    }

    #[cfg(any(feature = "alloc", test))]
    #[inline]
    pub(crate) fn negate_var(self) -> Self {
        if self.infinity {
            return JAC_INF;
        }
        Jacobian {
            x: self.x,
            y: self.y.negate(),
            z: self.z,
            infinity: false,
        }
    }

    pub(crate) fn to_affine(self) -> Option<Affine> {
        if self.is_infinity() {
            return None;
        }
        let zinv = self.z.inverse_var();
        let zinv2 = zinv.sqr();
        Some(Affine {
            x: self.x.mul(zinv2),
            y: self.y.mul(zinv.mul(zinv2)),
        })
    }

    /// Normalize a batch of non-infinity Jacobian points to Affine using
    /// Montgomery's trick (1 field inversion for the entire slice).
    #[cfg(feature = "alloc")]
    pub(crate) fn batch_normalize(pts: &[Jacobian]) -> Vec<Affine> {
        let n = pts.len();
        if n == 0 {
            return Vec::new();
        }
        let mut prods = Vec::with_capacity(n);
        let mut acc = FE_ONE;
        for p in pts {
            acc = acc.mul(p.z);
            prods.push(acc);
        }
        let mut inv_acc = acc.inverse_var();
        let mut out = alloc::vec![AFFINE_G; n];
        for i in (0..n).rev() {
            let zinv = if i == 0 {
                inv_acc
            } else {
                inv_acc.mul(prods[i - 1])
            };
            inv_acc = inv_acc.mul(pts[i].z);
            let zinv2 = zinv.sqr();
            out[i] = Affine {
                x: pts[i].x.mul(zinv2),
                y: pts[i].y.mul(zinv.mul(zinv2)),
            };
        }
        out
    }
}

pub(crate) fn lift_x_even(x_bytes: &[u8]) -> Option<Affine> {
    let x = FieldElement::from_bytes(x_bytes)?;
    lift_x_with_parity(x, false)
}

pub(crate) fn lift_x_with_parity(x: FieldElement, odd: bool) -> Option<Affine> {
    let rhs = x.sqr().sub(FE_THREE).mul(x).add(curve_b());
    let mut y = rhs.sqrt()?;
    if y.is_odd() != odd {
        y = y.negate();
    }
    if y.is_odd() != odd {
        return None;
    }
    Some(Affine { x, y })
}

#[inline]
pub(crate) fn is_on_curve(x: FieldElement, y: FieldElement) -> bool {
    let rhs = x.sqr().sub(FE_THREE).mul(x).add(curve_b());
    y.sqr().sub(rhs).is_zero_var()
}

#[inline]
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

    #[test]
    fn generator_matches_sec2() {
        let g = generator();
        assert_eq!(g.x.to_bytes(), CURVE_GX);
        assert_eq!(g.y.to_bytes(), CURVE_GY);
        assert!(is_on_curve(g.x, g.y));
        assert!(!g.y.is_odd());
    }

    #[test]
    fn complete_projective_covers_infinity_double_and_inverses() {
        let g = generator();
        let pg = Projective::from_affine(g);
        let neg_g = negate_affine(g);
        let pneg = Projective::from_affine(neg_g);

        assert!(PROJ_INF.double_complete().to_affine().is_none());
        let inf_g = PROJ_INF.add_mixed_complete(g).to_affine().unwrap();
        assert_eq!(inf_g.x.to_bytes(), g.x.to_bytes());
        assert_eq!(inf_g.y.to_bytes(), g.y.to_bytes());
        let g_inf = pg.add_complete(PROJ_INF).to_affine().unwrap();
        assert_eq!(g_inf.x.to_bytes(), g.x.to_bytes());

        let two_dbl = pg.double_complete().to_affine().unwrap();
        let two_madd = pg.add_mixed_complete(g).to_affine().unwrap();
        let two_add = pg.add_complete(pg).to_affine().unwrap();
        let two_jac = Jacobian::from_affine(g).double_var().to_affine().unwrap();
        assert_eq!(two_dbl.x.to_bytes(), two_jac.x.to_bytes());
        assert_eq!(two_dbl.y.to_bytes(), two_jac.y.to_bytes());
        assert_eq!(two_madd.x.to_bytes(), two_jac.x.to_bytes());
        assert_eq!(two_add.x.to_bytes(), two_jac.x.to_bytes());

        assert!(pg.add_mixed_complete(neg_g).to_affine().is_none());
        assert!(pg.add_complete(pneg).to_affine().is_none());
    }

    #[test]
    fn jacobian_var_matches_projective_and_handles_edge_cases() {
        let g = generator();
        let neg = negate_affine(g);
        let two = Jacobian::from_affine(g).double_var();
        let three_madd = two.add_affine_var(g).to_affine().unwrap();
        let three_jadd = Jacobian::from_affine(g)
            .add_jacobian_var(two)
            .to_affine()
            .unwrap();
        assert_eq!(three_madd.x.to_bytes(), three_jadd.x.to_bytes());
        assert_eq!(three_madd.y.to_bytes(), three_jadd.y.to_bytes());
        assert!(Jacobian::from_affine(g).add_affine_var(neg).is_infinity());
        assert!(
            Jacobian::from_affine(g)
                .add_jacobian_var(Jacobian::from_affine(neg))
                .is_infinity()
        );
        let doubled_via_add = Jacobian::from_affine(g)
            .add_affine_var(g)
            .to_affine()
            .unwrap();
        assert_eq!(
            doubled_via_add.x.to_bytes(),
            two.to_affine().unwrap().x.to_bytes()
        );
    }

    #[test]
    fn n_times_g_is_infinity() {
        let mut n1 = CURVE_N;
        n1[65] -= 1;
        let k = Scalar::from_bytes(&n1).unwrap();
        let p = mul_generator(&k).expect("(n-1)G");
        let sum = Jacobian::from_affine(p).add_affine_var(generator());
        assert!(sum.to_affine().is_none(), "nG must be infinity");
    }

    #[test]
    fn lift_x_recovers_generator_and_x_zero() {
        let g = generator();
        let even = lift_x_even(&CURVE_GX).unwrap();
        assert_eq!(even.y.to_bytes(), g.y.to_bytes());
        let odd = lift_x_with_parity(g.x, true).unwrap();
        assert_eq!(odd.y.to_bytes(), g.y.negate().to_bytes());
        let zero = [0u8; 66];
        let p0 = lift_x_even(&zero).expect("x=0 lifts");
        assert!(is_on_curve(p0.x, p0.y));
        assert!(!p0.y.is_odd());
    }
}
