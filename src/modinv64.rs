//! Variable-time safegcd / Bernstein-Yang inversion, 62-bit signed limbs.
//!
//! Port of the public-data `modinv64_var` path used by libsecp256k1 and R7.
//! Constant-time inversion stays on the Fermat path in `field.rs`.

const LIMBS: usize = 9;
const M62: u64 = u64::MAX >> 2;
const M62_I: i64 = (u64::MAX >> 2) as i64;

/// P-521 field modulus `2^521 - 1` in signed62 limbs.
const MODULUS: [i64; LIMBS] = [
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x3fff_ffff_ffff_ffff,
    0x0000_0000_01ff_ffff,
];
/// `modulus^{-1} mod 2^62`.
const MODULUS_INV62: u64 = 0x3fff_ffff_ffff_ffff;

#[derive(Clone, Copy)]
struct Signed62 {
    v: [i64; LIMBS],
}

#[derive(Clone, Copy)]
struct Trans2x2 {
    u: i64,
    v: i64,
    q: i64,
    r: i64,
}

#[inline]
fn i128_to_u64(c: i128) -> u64 {
    c as u64
}

#[inline]
fn i128_to_i64(c: i128) -> i64 {
    c as i64
}

#[allow(dead_code)]
fn mul_62(r: &mut Signed62, a: &Signed62, alen: usize, factor: i64) {
    let mut c: i128 = 0;
    for i in 0..(LIMBS - 1) {
        if i < alen {
            c += (a.v[i] as i128) * (factor as i128);
        }
        r.v[i] = (i128_to_u64(c) & M62) as i64;
        c >>= 62;
    }
    if LIMBS - 1 < alen {
        c += (a.v[LIMBS - 1] as i128) * (factor as i128);
    }
    r.v[LIMBS - 1] = i128_to_i64(c);
}

fn normalize_62(r: &mut Signed62, sign: i64) {
    let mut t = r.v;
    let cond_add = t[LIMBS - 1] >> 63;
    for i in 0..LIMBS {
        t[i] += MODULUS[i] & cond_add;
    }
    let cond_negate = sign >> 63;
    for i in 0..LIMBS {
        t[i] = (t[i] ^ cond_negate) - cond_negate;
    }
    for i in 0..(LIMBS - 1) {
        t[i + 1] += t[i] >> 62;
        t[i] &= M62_I;
    }
    let cond_add = t[LIMBS - 1] >> 63;
    for i in 0..LIMBS {
        t[i] += MODULUS[i] & cond_add;
    }
    for i in 0..(LIMBS - 1) {
        t[i + 1] += t[i] >> 62;
        t[i] &= M62_I;
    }
    r.v = t;
}

fn divsteps_62_var(mut eta: i64, f0: u64, g0: u64, t: &mut Trans2x2) -> i64 {
    let mut u = 1u64;
    let mut v = 0u64;
    let mut q = 0u64;
    let mut r = 1u64;
    let mut f = f0;
    let mut g = g0;
    let mut i = 62i32;
    loop {
        let zeros = (g | (u64::MAX << i)).trailing_zeros() as i32;
        g >>= zeros;
        u <<= zeros;
        v <<= zeros;
        eta -= zeros as i64;
        i -= zeros;
        if i == 0 {
            break;
        }
        if eta < 0 {
            eta = -eta;
            let tmp = f;
            f = g;
            g = tmp.wrapping_neg();
            let tmp = u;
            u = q;
            q = tmp.wrapping_neg();
            let tmp = v;
            v = r;
            r = tmp.wrapping_neg();
            let limit = if (eta as i32 + 1) > i {
                i
            } else {
                eta as i32 + 1
            };
            let m = (u64::MAX >> (64 - limit)) & 63;
            let w = f
                .wrapping_mul(g)
                .wrapping_mul(f.wrapping_mul(f).wrapping_sub(2))
                & m;
            g = g.wrapping_add(f.wrapping_mul(w));
            q = q.wrapping_add(u.wrapping_mul(w));
            r = r.wrapping_add(v.wrapping_mul(w));
        } else {
            let limit = if (eta as i32 + 1) > i {
                i
            } else {
                eta as i32 + 1
            };
            let m = (u64::MAX >> (64 - limit)) & 15;
            let mut w = f.wrapping_add((f.wrapping_add(1) & 4) << 1);
            w = w.wrapping_neg().wrapping_mul(g) & m;
            g = g.wrapping_add(f.wrapping_mul(w));
            q = q.wrapping_add(u.wrapping_mul(w));
            r = r.wrapping_add(v.wrapping_mul(w));
        }
    }
    t.u = u as i64;
    t.v = v as i64;
    t.q = q as i64;
    t.r = r as i64;
    eta
}

fn update_de_62(d: &mut Signed62, e: &mut Signed62, t: &Trans2x2) {
    let u = t.u;
    let v = t.v;
    let q = t.q;
    let r = t.r;
    let sd = d.v[LIMBS - 1] >> 63;
    let se = e.v[LIMBS - 1] >> 63;
    let mut md = (u & sd) + (v & se);
    let mut me = (q & sd) + (r & se);
    let di = d.v[0];
    let ei = e.v[0];
    let mut cd = (u as i128) * (di as i128) + (v as i128) * (ei as i128);
    let mut ce = (q as i128) * (di as i128) + (r as i128) * (ei as i128);
    md -= ((MODULUS_INV62
        .wrapping_mul(i128_to_u64(cd))
        .wrapping_add(md as u64))
        & M62) as i64;
    me -= ((MODULUS_INV62
        .wrapping_mul(i128_to_u64(ce))
        .wrapping_add(me as u64))
        & M62) as i64;
    cd += (MODULUS[0] as i128) * (md as i128);
    ce += (MODULUS[0] as i128) * (me as i128);
    cd >>= 62;
    ce >>= 62;
    for i in 1..LIMBS {
        let di = d.v[i];
        let ei = e.v[i];
        cd += (u as i128) * (di as i128) + (v as i128) * (ei as i128);
        ce += (q as i128) * (di as i128) + (r as i128) * (ei as i128);
        cd += (MODULUS[i] as i128) * (md as i128);
        ce += (MODULUS[i] as i128) * (me as i128);
        d.v[i - 1] = (i128_to_u64(cd) & M62) as i64;
        e.v[i - 1] = (i128_to_u64(ce) & M62) as i64;
        cd >>= 62;
        ce >>= 62;
    }
    d.v[LIMBS - 1] = i128_to_i64(cd);
    e.v[LIMBS - 1] = i128_to_i64(ce);
}

fn update_fg_62_var(len: usize, f: &mut Signed62, g: &mut Signed62, t: &Trans2x2) {
    let u = t.u;
    let v = t.v;
    let q = t.q;
    let r = t.r;
    let fi = f.v[0];
    let gi = g.v[0];
    let mut cf = (u as i128) * (fi as i128) + (v as i128) * (gi as i128);
    let mut cg = (q as i128) * (fi as i128) + (r as i128) * (gi as i128);
    cf >>= 62;
    cg >>= 62;
    for i in 1..len {
        let fi = f.v[i];
        let gi = g.v[i];
        cf += (u as i128) * (fi as i128) + (v as i128) * (gi as i128);
        cg += (q as i128) * (fi as i128) + (r as i128) * (gi as i128);
        f.v[i - 1] = (i128_to_u64(cf) & M62) as i64;
        g.v[i - 1] = (i128_to_u64(cg) & M62) as i64;
        cf >>= 62;
        cg >>= 62;
    }
    f.v[len - 1] = i128_to_i64(cf);
    g.v[len - 1] = i128_to_i64(cg);
}

fn modinv64_var(x: &mut Signed62) {
    let mut d = Signed62 { v: [0; LIMBS] };
    let mut e = Signed62 {
        v: [1, 0, 0, 0, 0, 0, 0, 0, 0],
    };
    let mut f = Signed62 { v: MODULUS };
    let mut g = *x;
    let mut len = LIMBS;
    let mut eta = -1i64;
    loop {
        let mut t = Trans2x2 {
            u: 0,
            v: 0,
            q: 0,
            r: 0,
        };
        eta = divsteps_62_var(eta, f.v[0] as u64, g.v[0] as u64, &mut t);
        update_de_62(&mut d, &mut e, &t);
        update_fg_62_var(len, &mut f, &mut g, &t);
        if g.v[0] == 0 {
            let mut cond = 0i64;
            for j in 1..len {
                cond |= g.v[j];
            }
            if cond == 0 {
                break;
            }
        }
        let fn_ = f.v[len - 1];
        let gn = g.v[len - 1];
        let mut cond = ((len as i64) - 2) >> 63;
        cond |= fn_ ^ (fn_ >> 63);
        cond |= gn ^ (gn >> 63);
        if cond == 0 {
            f.v[len - 2] |= ((fn_ as u64) << 62) as i64;
            g.v[len - 2] |= ((gn as u64) << 62) as i64;
            len -= 1;
        }
    }
    normalize_62(&mut d, f.v[len - 1]);
    *x = d;
}

/// Invert a 9×58 field element modulo `2^521 - 1`. Zero maps to zero.
pub(crate) fn inv_var_limbs(n: [u64; 9]) -> [u64; 9] {
    if n.iter().all(|&x| x == 0) {
        return [0; 9];
    }
    let mut s = Signed62 { v: [0; LIMBS] };
    s.v[0] = ((n[0] | (n[1] << 58)) & M62) as i64;
    s.v[1] = (((n[1] >> 4) | (n[2] << 54)) & M62) as i64;
    s.v[2] = (((n[2] >> 8) | (n[3] << 50)) & M62) as i64;
    s.v[3] = (((n[3] >> 12) | (n[4] << 46)) & M62) as i64;
    s.v[4] = (((n[4] >> 16) | (n[5] << 42)) & M62) as i64;
    s.v[5] = (((n[5] >> 20) | (n[6] << 38)) & M62) as i64;
    s.v[6] = (((n[6] >> 24) | (n[7] << 34)) & M62) as i64;
    s.v[7] = (((n[7] >> 28) | (n[8] << 30)) & M62) as i64;
    s.v[8] = (n[8] >> 32) as i64;
    modinv64_var(&mut s);
    let v0 = s.v[0] as u64;
    let v1 = s.v[1] as u64;
    let v2 = s.v[2] as u64;
    let v3 = s.v[3] as u64;
    let v4 = s.v[4] as u64;
    let v5 = s.v[5] as u64;
    let v6 = s.v[6] as u64;
    let v7 = s.v[7] as u64;
    let v8 = s.v[8] as u64;
    const FE_M: u64 = (1u64 << 58) - 1;
    [
        v0 & FE_M,
        ((v0 >> 58) | (v1 << 4)) & FE_M,
        ((v1 >> 54) | (v2 << 8)) & FE_M,
        ((v2 >> 50) | (v3 << 12)) & FE_M,
        ((v3 >> 46) | (v4 << 16)) & FE_M,
        ((v4 >> 42) | (v5 << 20)) & FE_M,
        ((v5 >> 38) | (v6 << 24)) & FE_M,
        ((v6 >> 34) | (v7 << 28)) & FE_M,
        (v7 >> 30) | (v8 << 32),
    ]
}
