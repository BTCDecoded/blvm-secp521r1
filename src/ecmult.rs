//! Point multiplication and multi-scalar multiplication on P-521.
//!
//! - Secret paths (`mul_generator_const`, `mul_point_const`): constant-time
//!   signed-digit multi-comb (`G`) and 4-bit signed window (`P`), backed by
//!   complete Renes–Costello–Batina projective arithmetic and full `subtle`
//!   table scans.
//! - Public verification (`mul_s_g_minus_e_p`): variable-time Straus wNAF
//!   (`w_G = 9` static affine table, `w_P = 6` affine odd-multiples table).
//! - One-shot verify (`verify_s_g_minus_e_p_eq_r`): half-GCD shortening so
//!   `v·s·G ± u·P − v·R` is checked in 261 doublings with split `G` / `2^261·G`
//!   tables, `w_P = w_R = 6` (16 odd multiples, matching R7 `WINDOW_A`), and no
//!   final inversion.
//! - Prepared verifier (`PreparedComb`): precomputed signed-digit comb for `-P`
//!   interleaved with `GEN_COMB_TABLE` in a single 7-doubling pass.
//! - Batch verification (`ecmult_multi`): joint Straus wNAF for small point
//!   counts, signed-window Pippenger bucket MSM above that.

#[cfg(feature = "alloc")]
use alloc::boxed::Box;
#[cfg(feature = "alloc")]
use alloc::vec::Vec;
use subtle::{Choice, ConditionallySelectable, ConstantTimeEq};

use crate::field::{FE_ONE, FieldElement};
#[cfg(any(feature = "alloc", test))]
use crate::group::generator;
use crate::group::{Affine, JAC_INF, Jacobian, PROJ_INF, Projective, negate_affine};
use crate::scalar::Scalar;
use crate::tables::{
    COMB_BLOCKS, COMB_POINTS, COMB_SCALAR_OFFSET, COMB_SPACING, COMB_TEETH, GEN_COMB_TABLE,
    GEN_WNAF_TABLE, GEN_WNAF_TABLE_261,
};

/// Constant-time `k·G` via signed-digit multi-comb (`B = 11, T = 6, S = 8`).
///
/// Executes exactly 7 complete projective doublings, 87 complete mixed
/// additions, and 1 final inversion with a full 32-entry `subtle` scan per
/// block — zero secret branches, zero secret memory indices, works for all
/// `k in 0..n`.
pub(crate) fn mul_generator_const(k: &Scalar) -> Option<Affine> {
    let d = k.half().add(COMB_SCALAR_OFFSET);
    let mut acc = PROJ_INF;

    for s in (0..COMB_SPACING).rev() {
        if s < COMB_SPACING - 1 {
            acc = acc.double_complete();
        }
        for b in 0..COMB_BLOCKS {
            let mut bits = 0u8;
            for t in 0..COMB_TEETH {
                let bit_pos = (b * COMB_TEETH + t) * COMB_SPACING + s;
                bits |= d.bit_u8(bit_pos) << t;
            }
            let top = (bits >> (COMB_TEETH - 1)) & 1;
            let low = bits & ((COMB_POINTS as u8) - 1);
            // If top == 0, sign is negative and we flip the lower bits to index table.
            let neg_mask = top.wrapping_sub(1); // 0xff when top == 0, 0x00 when top == 1
            let idx = low ^ (neg_mask & ((COMB_POINTS as u8) - 1));
            let neg = Choice::from(1 - top);

            let row = &GEN_COMB_TABLE[b];
            let mut pt = row[0];
            for j in 1..COMB_POINTS {
                let eq = idx.ct_eq(&(j as u8));
                pt = Affine::conditional_select(&pt, &row[j], eq);
            }
            let neg_y = pt.y.negate();
            pt.y = FieldElement::conditional_select(&pt.y, &neg_y, neg);

            if s == COMB_SPACING - 1 && b == 0 {
                acc = Projective::from_affine(pt);
            } else {
                acc = acc.add_mixed_complete(pt);
            }
        }
    }
    acc.to_affine()
}

/// Constant-time variable-base `k·P` using a 4-bit signed Booth window and
/// complete Renes–Costello–Batina projective arithmetic.
///
/// Used for secret-key ECDH (`d·P`).
pub(crate) fn mul_point_const(p: Affine, k: &Scalar) -> Option<Affine> {
    // Build `[1·P, 2·P, ..., 8·P]` in projective coordinates.
    let p_proj = Projective::from_affine(p);
    let mut table = [PROJ_INF; 8];
    table[0] = p_proj;
    table[1] = p_proj.double_complete();
    for i in 2..8 {
        table[i] = table[i - 1].add_mixed_complete(p);
    }

    // Signed radix-16 recoding of 521-bit scalar `< n < 2^521`:
    // 131 nibbles (`0..=130`); top nibble `u_130 <= 1`, so final carry is 0.
    let mut digits = [0i8; 131];
    let mut carry = 0u8;
    for j in 0..131 {
        let bit_base = j * 4;
        let u = k.bit_u8(bit_base)
            | (k.bit_u8(bit_base + 1) << 1)
            | (k.bit_u8(bit_base + 2) << 2)
            | (k.bit_u8(bit_base + 3) << 3);
        let x = u + carry; // 0..=16
        let c_next = (x + 8) >> 4; // 1 if x >= 8, else 0
        digits[j] = (x as i8) - ((c_next as i8) << 4); // in [-8, 7] (j=130 in [0, 2])
        carry = c_next;
    }

    let mut acc = PROJ_INF;
    for j in (0..131).rev() {
        if j < 130 {
            acc = acc.double_complete();
            acc = acc.double_complete();
            acc = acc.double_complete();
            acc = acc.double_complete();
        }
        let d = digits[j];
        let sign_mask = d >> 7; // -1 if d < 0, 0 if d >= 0
        let abs_d = ((d ^ sign_mask).wrapping_sub(sign_mask)) as u8; // 0..=8
        let neg = Choice::from((sign_mask & 1) as u8);
        let is_zero = abs_d.ct_eq(&0);

        let mut pt = table[0];
        for idx in 1..8 {
            let eq = abs_d.ct_eq(&((idx + 1) as u8));
            pt = Projective::conditional_select(&pt, &table[idx], eq);
        }
        let neg_y = pt.y.negate();
        pt.y = FieldElement::conditional_select(&pt.y, &neg_y, neg);

        let sum = acc.add_complete(pt);
        acc = Projective::conditional_select(&sum, &acc, is_zero);
    }
    acc.to_affine()
}

/// Variable-time `k·G` via direct indexing of `GEN_COMB_TABLE` (public scalar only).
pub(crate) fn mul_generator_var(k: &Scalar) -> Jacobian {
    if k.is_zero() {
        return JAC_INF;
    }
    let d = k.half().add(COMB_SCALAR_OFFSET);
    let mut acc = JAC_INF;

    for s in (0..COMB_SPACING).rev() {
        if s < COMB_SPACING - 1 {
            acc.double_assign();
        }
        for b in 0..COMB_BLOCKS {
            let mut bits = 0u8;
            for t in 0..COMB_TEETH {
                let bit_pos = (b * COMB_TEETH + t) * COMB_SPACING + s;
                bits |= d.bit_u8(bit_pos) << t;
            }
            let top = (bits >> (COMB_TEETH - 1)) & 1;
            let low = (bits & ((COMB_POINTS as u8) - 1)) as usize;
            if top == 1 {
                acc.add_affine_signed(&GEN_COMB_TABLE[b][low], false);
            } else {
                acc.add_affine_signed(&GEN_COMB_TABLE[b][low ^ (COMB_POINTS - 1)], true);
            }
        }
    }
    acc
}

/// Variable-time `k·G` returning Affine (used in tests and public tweaking).
pub(crate) fn mul_generator(k: &Scalar) -> Option<Affine> {
    mul_generator_var(k).to_affine()
}

/// Build odd multiples `[1, 3, ..., 2*len-1] * base` up to the shared inversion
/// using Co-Z `DBLU` (`2M + 4S`) + Meloni `ZADDU` (`6M + 2S` per step,
/// `5M + 2S` on last step).
///
/// Writes unnormalized coordinates directly into `pts` and relative Z factors
/// into `zr`, returning the cumulative Z product `Z_{len-1}`.
///
/// Because P-521 has prime order `n >> 2*len-1`, `base` is non-zero, `y != 0`,
/// and no intermediate `h = dx - cx` can vanish for any valid curve point.
fn build_odd_multiples_slice(
    base: Affine,
    pts: &mut [Affine],
    zr: &mut [FieldElement],
) -> FieldElement {
    let n = pts.len();
    debug_assert!(n >= 1 && zr.len() == n);
    // DBLU on affine `base = (x, y)` (a = -3): produces 2*base = (dx, dy)
    // and 1*base = (cx, cy) sharing Z_0 = 2*y (2M + 4S).
    let xx = base.x.sqr_ref(); // mag 1
    let yy = base.y.sqr_ref(); // mag 1
    let yyyy = yy.sqr_ref(); // mag 1
    // m = 3 * (x^2 - 1), mag <= 6
    let m = xx.sub_ref_lazy(&FE_ONE, 1).mul_int_ref_lazy(3);
    let s = base.x.mul_ref(&yy).shl_ref_lazy(2); // 4*x*y^2, mag 4
    let s2 = s.shl_ref_lazy(1); // 8*x*y^2, mag 8
    let mut dx = m.sqr_ref().sub_ref_lazy(&s2, 9);
    dx.carry(); // mag 1

    let yyyy8 = yyyy.shl_ref_lazy(3); // 8*y^4, mag 8
    let mut dy = m.mul_ref(&s.sub_ref_lazy(&dx, 2)).sub_ref_lazy(&yyyy8, 9);
    dy.carry(); // mag 1

    let mut cx = s;
    cx.carry(); // mag 1
    let mut cy = yyyy8;
    cy.carry(); // mag 1

    // Z_0 = 2*y (mag 2, safe input for mul_ref).
    let mut z_prod = base.y.shl_ref_lazy(1);
    pts[0] = base;

    for i in 1..n {
        // Meloni ZADDU: (cx, cy) + (dx, dy) sharing Z_{i-1}.
        let h = dx.sub_ref_lazy(&cx, 2); // mag <= 3
        let r = dy.sub_ref_lazy(&cy, 2); // mag <= 3
        let hh = h.sqr_ref(); // mag 1
        let v1 = cx.mul_ref(&hh); // mag 1
        let v2 = dx.mul_ref(&hh); // mag 1
        let hhh = v2.sub_ref_lazy(&v1, 2); // (dx - cx)*h^2 = h^3, mag <= 3

        let mut nx = r.sqr_ref().sub_two_ref_lazy(&v1, &v2, 3);
        nx.carry(); // mag 1
        let a1 = cy.mul_ref(&hhh); // mag 1
        let mut ny = r.mul_ref(&v1.sub_ref_lazy(&nx, 2)).sub_ref_lazy(&a1, 2);
        ny.carry(); // mag 1

        zr[i] = h;
        z_prod = z_prod.mul_ref(&h);
        pts[i] = Affine { x: nx, y: ny };

        if i + 1 < n {
            dx = v2;
            dy = dy.mul_ref(&hhh);
            cx = nx;
            cy = ny;
        }
    }
    z_prod
}

fn finish_odd_multiples_slice(pts: &mut [Affine], zr: &[FieldElement], mut z_inv: FieldElement) {
    let n = pts.len();
    debug_assert_eq!(zr.len(), n);
    // Walking backwards, `z_inv` equals `(Z_0 * zr[1] * ... * zr[i])^-1` at step `i`,
    // bringing `pts[i]` directly to true affine coordinates. `pts[0]` is already `base`.
    for i in (1..n).rev() {
        let zi2 = z_inv.sqr_ref();
        let zi3 = zi2.mul_ref(&z_inv);
        pts[i].x = pts[i].x.mul_ref(&zi2);
        pts[i].y = pts[i].y.mul_ref(&zi3);
        if i > 1 {
            z_inv = z_inv.mul_ref(&zr[i]);
        }
    }
}

#[inline]
fn build_odd_multiples_into<const N: usize>(
    base: Affine,
    pts: &mut [Affine; N],
    zr: &mut [FieldElement; N],
) -> FieldElement {
    build_odd_multiples_slice(base, pts, zr)
}

#[inline]
fn finish_odd_multiples_into<const N: usize>(
    pts: &mut [Affine; N],
    zr: &[FieldElement; N],
    z_inv: FieldElement,
) {
    finish_odd_multiples_slice(pts, zr, z_inv);
}

#[cfg(feature = "std")]
const GEN_WNAF_W: usize = 12;
#[cfg(not(feature = "std"))]
const GEN_WNAF_W: usize = 9;

/// Lazily initialized `w = 13` odd-multiple tables (`2 × 2048` affine points,
/// ~590 KiB) for `G` and `2^261 · G` on `std` builds, built once in ~0.5 ms
/// via Co-Z + a single shared inversion. Zero binary `.rodata` bloat; `no_std`
/// uses the static `w = 9` tables directly.
#[cfg(feature = "std")]
struct SplitGenTables {
    g: Box<[Affine]>,
    g261: Box<[Affine]>,
}

#[cfg(feature = "std")]
fn split_gen_tables() -> (&'static [Affine], &'static [Affine]) {
    static TABLES: std::sync::OnceLock<SplitGenTables> = std::sync::OnceLock::new();
    let t = TABLES.get_or_init(|| {
        const N: usize = 1 << (GEN_WNAF_W - 2); // 2048
        let g = GEN_WNAF_TABLE[0];
        let g261 = GEN_WNAF_TABLE_261[0];
        let mut pts_g = alloc::vec![g; N];
        let mut pts_g261 = alloc::vec![g261; N];
        let mut zr_g = alloc::vec![FE_ONE; N];
        let mut zr_g261 = alloc::vec![FE_ONE; N];
        let zg = build_odd_multiples_slice(g, &mut pts_g, &mut zr_g);
        let zg261 = build_odd_multiples_slice(g261, &mut pts_g261, &mut zr_g261);
        let inv = zg.mul_ref(&zg261).inverse_var();
        finish_odd_multiples_slice(&mut pts_g, &zr_g, inv.mul_ref(&zg261));
        finish_odd_multiples_slice(&mut pts_g261, &zr_g261, inv.mul_ref(&zg));
        SplitGenTables {
            g: pts_g.into_boxed_slice(),
            g261: pts_g261.into_boxed_slice(),
        }
    });
    (&t.g, &t.g261)
}

#[cfg(not(feature = "std"))]
#[inline]
fn split_gen_tables() -> (&'static [Affine], &'static [Affine]) {
    (&GEN_WNAF_TABLE, &GEN_WNAF_TABLE_261)
}

/// Build true affine odd multiples `[1, 3, ..., 31] * base` using a single
/// field inversion.
fn build_affine_odd_multiples_16(base: Affine) -> [Affine; 16] {
    let mut pts = [base; 16];
    let mut zr = [FE_ONE; 16];
    let z_prod = build_odd_multiples_into::<16>(base, &mut pts, &mut zr);
    let z_inv = z_prod.inverse_var();
    finish_odd_multiples_into(&mut pts, &zr, z_inv);
    pts
}

#[inline]
fn add_wnaf_digit(acc: &mut Jacobian, digit: i16, table: &[Affine]) {
    if digit > 0 {
        acc.add_affine_signed(&table[((digit - 1) >> 1) as usize], false);
    } else if digit < 0 {
        acc.add_affine_signed(&table[((-digit - 1) >> 1) as usize], true);
    }
}

/// Variable-time `s·G − e·P` via Straus wNAF (`w_G = 9` static affine table,
/// `w_P = 6` true affine odd-multiples table via 1 batched inversion). Public data only.
pub(crate) fn mul_s_g_minus_e_p(s: &Scalar, e: &Scalar, p: Affine) -> Option<Affine> {
    let p_table = build_affine_odd_multiples_16(negate_affine(p));
    let (g_table, _) = split_gen_tables();

    let naf_s = s.wnaf(GEN_WNAF_W);
    let naf_e = e.wnaf(6);

    let mut top = 521usize;
    while top > 0 && naf_s[top] == 0 && naf_e[top] == 0 {
        top -= 1;
    }

    let mut acc = JAC_INF;
    for i in (0..=top).rev() {
        acc.double_assign();
        add_wnaf_digit(&mut acc, naf_s[i], g_table);
        add_wnaf_digit(&mut acc, naf_e[i], &p_table);
    }
    acc.to_affine()
}

fn affine_eq(a: Affine, b: Affine) -> bool {
    a.x.to_bytes() == b.x.to_bytes() && a.y.to_bytes() == b.y.to_bytes()
}

/// Check `s·G − e·P == R` using half-GCD shortening when `e != 0`.
///
/// Multiplies the verification equation by `v` (`0 < v < n`) so the MSM is
/// `w·G + (±u)·P + v·(−R)` with 261-bit `u` and `v`, split `w`, and a final
/// infinity test. Falls back to the 521-doubling path if `e == 0` or the
/// half-GCD post-check fails.
pub(crate) fn verify_s_g_minus_e_p_eq_r(s: &Scalar, e: &Scalar, p: Affine, r: Affine) -> bool {
    if !e.is_zero() {
        if let Some((u, u_neg, v)) = e.half_gcd() {
            let w = v.mul(*s);
            return antipa_is_infinity(&w, &u, u_neg, p, &v, r);
        }
    }
    match mul_s_g_minus_e_p(s, e, p) {
        Some(got) => affine_eq(got, r),
        None => false,
    }
}

fn antipa_is_infinity(
    w: &Scalar,
    u: &Scalar,
    u_neg: bool,
    p: Affine,
    v: &Scalar,
    r: Affine,
) -> bool {
    #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
    if let Some(res) = crate::ecmult_ifma::try_antipa_is_infinity_ifma(w, u, u_neg, &p, v, &r) {
        return res;
    }
    let p_eff = if u_neg { p } else { negate_affine(p) };
    let r_eff = negate_affine(r);
    let have_p = !u.is_zero();
    let have_r = !v.is_zero();

    let mut p_table = [p_eff; 16];
    let mut r_table = [r_eff; 16];
    let mut p_zr = [FE_ONE; 16];
    let mut r_zr = [FE_ONE; 16];
    if have_p && have_r {
        let p_z = build_odd_multiples_into::<16>(p_eff, &mut p_table, &mut p_zr);
        let r_z = build_odd_multiples_into::<16>(r_eff, &mut r_table, &mut r_zr);
        let inv = p_z.mul_ref(&r_z).inverse_var();
        finish_odd_multiples_into(&mut p_table, &p_zr, inv.mul_ref(&r_z));
        finish_odd_multiples_into(&mut r_table, &r_zr, inv.mul_ref(&p_z));
    } else if have_p {
        let p_z = build_odd_multiples_into::<16>(p_eff, &mut p_table, &mut p_zr);
        finish_odd_multiples_into(&mut p_table, &p_zr, p_z.inverse_var());
    } else if have_r {
        let r_z = build_odd_multiples_into::<16>(r_eff, &mut r_table, &mut r_zr);
        finish_odd_multiples_into(&mut r_table, &r_zr, r_z.inverse_var());
    }

    let (g_table, g261_table) = split_gen_tables();
    let mut naf_u = [0i16; 266];
    let mut naf_v = [0i16; 266];
    let mut naf_w0 = [0i16; 266];
    let mut naf_w1 = [0i16; 266];
    let bits_u = if have_p {
        u.wnaf_into(&mut naf_u, 6)
    } else {
        0
    };
    let bits_v = if have_r {
        v.wnaf_into(&mut naf_v, 6)
    } else {
        0
    };
    let (w0, w1) = w.split_261();
    let bits_w0 = w0.wnaf_into(&mut naf_w0, GEN_WNAF_W);
    let bits_w1 = w1.wnaf_into(&mut naf_w1, GEN_WNAF_W);

    let bits = bits_u.max(bits_v).max(bits_w0).max(bits_w1);
    let mut acc = JAC_INF;
    for i in (0..bits).rev() {
        acc.double_assign();
        if i < bits_w0 {
            add_wnaf_digit(&mut acc, naf_w0[i], g_table);
        }
        if i < bits_w1 {
            add_wnaf_digit(&mut acc, naf_w1[i], g261_table);
        }
        if i < bits_u {
            add_wnaf_digit(&mut acc, naf_u[i], &p_table);
        }
        if i < bits_v {
            add_wnaf_digit(&mut acc, naf_v[i], &r_table);
        }
    }
    acc.is_infinity()
}

/// Precomputed signed-digit multi-comb table for a public point `Q = -P`.
///
/// Shares the exact `(B = 11, T = 6, S = 8)` geometry of `GEN_COMB_TABLE` so
/// `s·G + e·Q` runs in a single 7-doubling pass (zero 521-step doubling loop).
#[cfg(feature = "alloc")]
#[derive(Clone, Debug)]
pub(crate) struct PreparedComb {
    table: Box<[[Affine; COMB_POINTS]; COMB_BLOCKS]>,
}

#[cfg(feature = "alloc")]
impl PreparedComb {
    /// Build a comb table for `base = -P` using 1 batch field inversion.
    pub(crate) fn build(base: Affine) -> Self {
        let total = COMB_BLOCKS * COMB_POINTS;
        let mut jac_pts = Vec::with_capacity(total);

        // Compute `w[b][t] = 2^((b * T + t) * S) * base`.
        let mut cur = Jacobian::from_affine(base);
        for _b in 0..COMB_BLOCKS {
            let mut teeth = [JAC_INF; COMB_TEETH];
            for t in 0..COMB_TEETH {
                teeth[t] = cur;
                for _ in 0..COMB_SPACING {
                    cur = cur.double_var();
                }
            }
            let neg_teeth: [Jacobian; COMB_TEETH - 1] =
                core::array::from_fn(|t| teeth[t].negate_var());

            // Base point for idx = 0: `teeth[T-1] - sum_{t=0..T-1} teeth[t]`.
            let mut base_sum = teeth[COMB_TEETH - 1];
            for neg_t in &neg_teeth {
                base_sum = base_sum.add_jacobian_var(*neg_t);
            }

            // Build all 32 points for this block in 1 add per entry using binary
            // tree / bit-flip progression from `teeth[t] * 2`.
            let double_teeth: [Jacobian; COMB_TEETH - 1] =
                core::array::from_fn(|t| teeth[t].double_var());

            let block_start = jac_pts.len();
            jac_pts.push(base_sum);
            for idx in 1..COMB_POINTS {
                let lsb = idx.trailing_zeros() as usize;
                let prev = idx ^ (1 << lsb);
                let pt = jac_pts[block_start + prev].add_jacobian_var(double_teeth[lsb]);
                jac_pts.push(pt);
            }
        }

        let aff = Jacobian::batch_normalize(&jac_pts);
        let mut table = Box::new([[generator(); COMB_POINTS]; COMB_BLOCKS]);
        for b in 0..COMB_BLOCKS {
            for j in 0..COMB_POINTS {
                table[b][j] = aff[b * COMB_POINTS + j];
            }
        }
        PreparedComb { table }
    }

    /// Variable-time `s·G + e·Q` (where `Q = -P`), sharing 7 doublings.
    pub(crate) fn mul_s_g_plus_e_q(&self, s: &Scalar, e: &Scalar) -> Option<Affine> {
        #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
        if let Some(res) = crate::ecmult_ifma::try_prepared_comb_mul_ifma(s, e, &self.table) {
            return res;
        }
        let ds = s.half().add(COMB_SCALAR_OFFSET);
        let de = e.half().add(COMB_SCALAR_OFFSET);
        let mut acc = JAC_INF;

        for step in (0..COMB_SPACING).rev() {
            if step < COMB_SPACING - 1 {
                acc.double_assign();
            }
            for b in 0..COMB_BLOCKS {
                let mut bits_s = 0u8;
                let mut bits_e = 0u8;
                for t in 0..COMB_TEETH {
                    let bit_pos = (b * COMB_TEETH + t) * COMB_SPACING + step;
                    bits_s |= ds.bit_u8(bit_pos) << t;
                    bits_e |= de.bit_u8(bit_pos) << t;
                }

                let top_s = (bits_s >> (COMB_TEETH - 1)) & 1;
                let low_s = (bits_s & ((COMB_POINTS as u8) - 1)) as usize;
                if top_s == 1 {
                    acc.add_affine_signed(&GEN_COMB_TABLE[b][low_s], false);
                } else {
                    acc.add_affine_signed(&GEN_COMB_TABLE[b][low_s ^ (COMB_POINTS - 1)], true);
                }

                let top_e = (bits_e >> (COMB_TEETH - 1)) & 1;
                let low_e = (bits_e & ((COMB_POINTS as u8) - 1)) as usize;
                if top_e == 1 {
                    acc.add_affine_signed(&self.table[b][low_e], false);
                } else {
                    acc.add_affine_signed(&self.table[b][low_e ^ (COMB_POINTS - 1)], true);
                }
            }
        }
        acc.to_affine()
    }
}

/// Point count at which `ecmult_multi` switches from joint wNAF to Pippenger.
///
/// Measured on this host, release, CPU pinned. Unique-key batches contribute
/// two points per signature. Joint wNAF beat Pippenger through 48 points
/// (batch of 24: 2.62 ms vs 2.84 ms). At 64 points the two were tied
/// (3.51 ms vs 3.48 ms), so 64 and above stay on Pippenger.
#[cfg(feature = "alloc")]
const STRAUSS_MAX_POINTS: usize = 48;

/// Variable-time joint Straus wNAF:
/// `g_scalar·G + Σ scalars[i]·points[i]`.
///
/// `G` uses the static width-8 table. Each variable point uses a width-6
/// true-affine odd-multiple table (one inversion per point).
#[cfg(feature = "alloc")]
fn ecmult_strauss(g_scalar: &Scalar, scalars: &[Scalar], points: &[Affine]) -> Jacobian {
    let n = scalars.len();
    let (g_table, _) = split_gen_tables();
    let naf_g = g_scalar.wnaf(GEN_WNAF_W);
    let mut nafs = Vec::with_capacity(n);
    let mut tables = Vec::with_capacity(n);
    for (sc, pt) in scalars.iter().zip(points.iter()) {
        nafs.push(sc.wnaf(6));
        tables.push(build_affine_odd_multiples_16(*pt));
    }

    let mut top = 521usize;
    while top > 0 && naf_g[top] == 0 && nafs.iter().all(|naf| naf[top] == 0) {
        top -= 1;
    }

    let mut acc = JAC_INF;
    for i in (0..=top).rev() {
        acc.double_assign();
        add_wnaf_digit(&mut acc, naf_g[i], g_table);
        for (naf, table) in nafs.iter().zip(tables.iter()) {
            add_wnaf_digit(&mut acc, naf[i], table);
        }
    }
    acc
}

/// Variable-time multi-scalar multiplication:
/// `g_scalar * G + sum_i scalars[i] * points[i]`.
///
/// Small point counts use joint Straus wNAF. Larger counts use signed-window
/// Pippenger bucket accumulation. Public data only.
#[cfg(feature = "alloc")]
pub(crate) fn ecmult_multi(g_scalar: &Scalar, scalars: &[Scalar], points: &[Affine]) -> Jacobian {
    debug_assert_eq!(scalars.len(), points.len());
    #[cfg(all(feature = "std", target_arch = "x86_64", has_stable_avx512))]
    if let Some(res) = crate::ecmult_ifma::try_ecmult_multi_ifma(g_scalar, scalars, points) {
        return res;
    }
    let n = scalars.len();
    if n > 0 && n <= STRAUSS_MAX_POINTS {
        return ecmult_strauss(g_scalar, scalars, points);
    }
    let g_term = mul_generator_var(g_scalar);
    if n == 0 {
        return g_term;
    }

    // Select window width `c` for signed Pippenger (`2^(c-1)` buckets).
    // Accounts for 2*2^(c-1) Jacobian bucket-reduction adds per window and
    // half-width (256-bit) `R_i` weights in batch verification.
    let c: usize = if n <= 6 {
        3
    } else if n <= 32 {
        4
    } else if n <= 96 {
        5
    } else if n <= 384 {
        6
    } else if n <= 1280 {
        7
    } else {
        8
    };

    let half: usize = 1 << (c - 1);
    let full: i32 = 1 << c;
    // Extra top window guarantees final carry is absorbed cleanly for all `c`.
    let num_windows: usize = 521 / c + 1;

    // Pre-recode all scalars into signed digits in `[-half, +half]`.
    let mut digits = alloc::vec![0i16; n * num_windows];
    for (idx, sc) in scalars.iter().enumerate() {
        let base = idx * num_windows;
        let mut carry = 0i32;
        for w in 0..num_windows {
            let raw = sc.window_u32(w * c, c) as i32 + carry;
            if raw > half as i32 {
                digits[base + w] = (raw - full) as i16;
                carry = 1;
            } else {
                digits[base + w] = raw as i16;
                carry = 0;
            }
        }
        debug_assert_eq!(carry, 0);
    }

    let mut buckets = alloc::vec![JAC_INF; half];
    let mut total = JAC_INF;

    for w in (0..num_windows).rev() {
        if !total.infinity {
            for _ in 0..c {
                total.double_assign();
            }
        }
        buckets.fill(JAC_INF);
        for idx in 0..n {
            let d = digits[idx * num_windows + w];
            if d > 0 {
                let bi = (d - 1) as usize;
                buckets[bi].add_affine_signed(&points[idx], false);
            } else if d < 0 {
                let bi = (-d - 1) as usize;
                buckets[bi].add_affine_signed(&points[idx], true);
            }
        }

        // Running-sum bucket reduction: `sum_{b=1..=half} b * buckets[b-1]`.
        let mut running = JAC_INF;
        let mut win_sum = JAC_INF;
        for b in (0..half).rev() {
            running = running.add_jacobian_var(buckets[b]);
            win_sum = win_sum.add_jacobian_var(running);
        }
        total = total.add_jacobian_var(win_sum);
    }

    total.add_jacobian_var(g_term)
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

    /// Naive reference double-and-add (used solely to verify tables & fast paths).
    fn naive_mul(p: Affine, k: &Scalar) -> Option<Affine> {
        let mut acc = JAC_INF;
        for i in (0..521).rev() {
            acc = acc.double_var();
            if k.bit(i) {
                acc = acc.add_affine_var(p);
            }
        }
        acc.to_affine()
    }

    #[test]
    fn static_tables_match_naive_group_law() {
        let g = generator();
        // Verify GEN_WNAF_TABLE[i] == (2*i + 1) * G.
        let mut cur = Jacobian::from_affine(g);
        let two_g = cur.double_var();
        for (i, &entry) in GEN_WNAF_TABLE.iter().enumerate() {
            let exp = cur.to_affine().unwrap();
            assert_eq!(encode_packed66(entry), encode_packed66(exp), "wnaf[{i}]");
            cur = cur.add_jacobian_var(two_g);
        }

        // Verify GEN_WNAF_TABLE_261[i] == (2*i + 1) * 2^261 * G.
        let mut g261 = Jacobian::from_affine(g);
        for _ in 0..261 {
            g261 = g261.double_var();
        }
        let two_g261 = g261.double_var();
        let mut cur261 = g261;
        for (i, &entry) in GEN_WNAF_TABLE_261.iter().enumerate() {
            let exp = cur261.to_affine().unwrap();
            assert_eq!(encode_packed66(entry), encode_packed66(exp), "wnaf261[{i}]");
            cur261 = cur261.add_jacobian_var(two_g261);
        }

        // Verify GEN_COMB_TABLE entries match naive tooth sums.
        for b in 0..COMB_BLOCKS {
            let mut teeth = [g; COMB_TEETH];
            for t in 0..COMB_TEETH {
                let exp_pow = (b * COMB_TEETH + t) * COMB_SPACING;
                let mut pt = Jacobian::from_affine(g);
                for _ in 0..exp_pow {
                    pt = pt.double_var();
                }
                teeth[t] = pt.to_affine().unwrap();
            }
            for idx in 0..COMB_POINTS {
                let mut acc = Jacobian::from_affine(teeth[COMB_TEETH - 1]);
                for t in 0..(COMB_TEETH - 1) {
                    if (idx >> t) & 1 != 0 {
                        acc = acc.add_affine_var(teeth[t]);
                    } else {
                        acc = acc.add_affine_var(negate_affine(teeth[t]));
                    }
                }
                let exp = acc.to_affine().unwrap();
                assert_eq!(
                    encode_packed66(GEN_COMB_TABLE[b][idx]),
                    encode_packed66(exp),
                    "comb[{b}][{idx}]"
                );
            }
        }
    }

    #[test]
    fn comb_and_point_const_match_naive() {
        let g = generator();
        assert!(mul_generator_const(&Scalar::ZERO).is_none());
        assert!(mul_point_const(g, &Scalar::ZERO).is_none());

        for v in 1u8..=24 {
            let k = scalar_u8(v);
            let exp = encode_packed66(naive_mul(g, &k).unwrap());
            assert_eq!(
                encode_packed66(mul_generator_const(&k).unwrap()),
                exp,
                "comb k={v}"
            );
            assert_eq!(
                encode_packed66(mul_generator(&k).unwrap()),
                exp,
                "var k={v}"
            );
            assert_eq!(
                encode_packed66(mul_point_const(g, &k).unwrap()),
                exp,
                "pt k={v}"
            );
        }

        let mut rnd = [0u8; 66];
        rnd[1] = 0x42;
        rnd[19] = 0xff;
        rnd[41] = 0x07;
        rnd[65] = 0xa4;
        let k = Scalar::from_bytes(&rnd).unwrap();
        let exp = encode_packed66(naive_mul(g, &k).unwrap());
        assert_eq!(encode_packed66(mul_generator_const(&k).unwrap()), exp);
        assert_eq!(encode_packed66(mul_point_const(g, &k).unwrap()), exp);

        // Also test k = n - 1.
        let n1 = Scalar::ONE.negate();
        let exp_n1 = encode_packed66(negate_affine(g));
        assert_eq!(encode_packed66(mul_generator_const(&n1).unwrap()), exp_n1);
        assert_eq!(encode_packed66(mul_point_const(g, &n1).unwrap()), exp_n1);
    }

    #[test]
    fn shamir_and_prepared_comb_match_sequential() {
        let p = mul_generator(&scalar_u8(2)).unwrap();
        let s = scalar_u8(5);
        let e = scalar_u8(3);
        let shamir = mul_s_g_minus_e_p(&s, &e, p).unwrap();
        let expect = negate_affine(generator());
        assert_eq!(encode_packed66(shamir), encode_packed66(expect));

        #[cfg(feature = "alloc")]
        {
            let prep = PreparedComb::build(negate_affine(p));
            let via_prep = prep.mul_s_g_plus_e_q(&s, &e).unwrap();
            assert_eq!(encode_packed66(via_prep), encode_packed66(expect));

            // Full-width random scalars.
            let mut sb = [0u8; 66];
            sb[1] = 0x91;
            sb[33] = 0xde;
            sb[65] = 0x55;
            let mut eb = [0u8; 66];
            eb[1] = 0x17;
            eb[22] = 0xab;
            eb[65] = 0x09;
            let s_big = Scalar::from_bytes(&sb).unwrap();
            let e_big = Scalar::from_bytes(&eb).unwrap();
            let r1 = mul_s_g_minus_e_p(&s_big, &e_big, p).unwrap();
            let r2 = prep.mul_s_g_plus_e_q(&s_big, &e_big).unwrap();
            assert_eq!(encode_packed66(r1), encode_packed66(r2));
        }

        let zero = Scalar::ZERO;
        let one = scalar_u8(1);
        let s0 = mul_s_g_minus_e_p(&zero, &one, generator()).unwrap();
        assert_eq!(
            encode_packed66(s0),
            encode_packed66(negate_affine(generator()))
        );
        assert!(mul_s_g_minus_e_p(&one, &one, generator()).is_none());

        assert!(verify_s_g_minus_e_p_eq_r(
            &s,
            &e,
            p,
            negate_affine(generator())
        ));
        assert!(!verify_s_g_minus_e_p_eq_r(&s, &e, p, generator()));
        assert!(verify_s_g_minus_e_p_eq_r(
            &zero,
            &one,
            generator(),
            negate_affine(generator())
        ));
        assert!(!verify_s_g_minus_e_p_eq_r(
            &one,
            &one,
            generator(),
            generator()
        ));
    }

    #[cfg(feature = "alloc")]
    #[test]
    fn pippenger_msm_matches_naive_across_sizes() {
        let g = generator();
        for n in [1usize, 3, 5, 16, 48, 49, 50] {
            let mut scalars = Vec::with_capacity(n);
            let mut points = Vec::with_capacity(n);
            let mut g_scalar = Scalar::ZERO;

            for i in 0..n {
                let mut sb = [0u8; 66];
                sb[1] = ((i * 37 + 13) & 0xff) as u8;
                sb[32] = ((i * 91 + 7) & 0xff) as u8;
                sb[65] = (i as u8).wrapping_add(3);
                let sc = Scalar::from_bytes(&sb).unwrap();
                let pk_k = scalar_u8((i as u8).wrapping_add(2));
                let pt = mul_generator(&pk_k).unwrap();
                // Expect: sc * pt = (sc * pk_k) * G.
                g_scalar = g_scalar.add(sc.mul(pk_k).negate());
                scalars.push(sc);
                points.push(pt);
            }
            // g_scalar * G + sum(sc * pt) must equal O!
            let res = ecmult_multi(&g_scalar, &scalars, &points);
            assert!(res.is_infinity(), "pippenger n={n} failed zero check");
            // Check non-zero sum too: add 1*G.
            let g_plus_1 = g_scalar.add(Scalar::ONE);
            let res1 = ecmult_multi(&g_plus_1, &scalars, &points)
                .to_affine()
                .unwrap();
            assert_eq!(
                encode_packed66(res1),
                encode_packed66(g),
                "pippenger n={n} != G"
            );
        }
    }
}
