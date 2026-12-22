#pragma once
#include "p521_field.cuh"

struct Ge {
    Fe x, y;
};

struct Gej {
    Fe x, y, z;
    int infinity;
};

P521_HD void gej_set_inf(Gej* r) {
    fe_set0(&r->x);
    fe_set1(&r->y);
    fe_set0(&r->z);
    r->infinity = 1;
}

P521_HD void gej_set_xy(Gej* r, const Fe* x, const Fe* y) {
    fe_copy(&r->x, x);
    fe_copy(&r->y, y);
    fe_set1(&r->z);
    r->infinity = 0;
}

P521_HD void gej_set_g(Gej* r) {
    Fe x, y;
    fe_set_gx(&x);
    fe_set_gy(&y);
    gej_set_xy(r, &x, &y);
}

P521_HD void gej_double(Gej* r, const Gej* p) {
    if (p->infinity) {
        gej_set_inf(r);
        return;
    }
    Fe delta, gamma, beta, alpha, t, x, y, z;
    fe_sqr(&delta, &p->z);
    fe_sqr(&gamma, &p->y);
    fe_mul(&beta, &p->x, &gamma);
    fe_sub(&t, &p->x, &delta);
    Fe xp;
    fe_add(&xp, &p->x, &delta);
    fe_mul(&alpha, &t, &xp);
    fe_add(&t, &alpha, &alpha);
    fe_add(&alpha, &t, &alpha); /* 3*(x-z^2)*(x+z^2) */
    fe_sqr(&x, &alpha);
    Fe b8;
    fe_add(&t, &beta, &beta);
    fe_add(&t, &t, &t);
    fe_add(&b8, &t, &t); /* 8*beta */
    fe_sub(&x, &x, &b8);
    fe_add(&t, &p->y, &p->z);
    fe_sqr(&z, &t);
    fe_sub(&z, &z, &gamma);
    fe_sub(&z, &z, &delta);
    Fe b4, g2;
    fe_add(&b4, &beta, &beta);
    fe_add(&b4, &b4, &b4);
    fe_sub(&t, &b4, &x);
    fe_mul(&y, &alpha, &t);
    fe_sqr(&g2, &gamma);
    fe_add(&t, &g2, &g2);
    fe_add(&t, &t, &t);
    fe_add(&t, &t, &t);
    fe_sub(&y, &y, &t);
    fe_copy(&r->x, &x);
    fe_copy(&r->y, &y);
    fe_copy(&r->z, &z);
    r->infinity = 0;
}

P521_HD void gej_add_affine(Gej* r, const Gej* p, const Ge* q) {
    if (p->infinity) {
        gej_set_xy(r, &q->x, &q->y);
        return;
    }
    Fe z1z1, u2, s2, h, rr, hh, i, j, v, x, y, z, t;
    fe_sqr(&z1z1, &p->z);
    fe_mul(&u2, &q->x, &z1z1);
    fe_mul(&t, &p->z, &z1z1);
    fe_mul(&s2, &q->y, &t);
    fe_sub(&h, &u2, &p->x);
    fe_sub(&t, &s2, &p->y);
    fe_add(&rr, &t, &t);
    fe_normalize(&h);
    fe_normalize(&rr);
    if (fe_is0(&h)) {
        if (fe_is0(&rr)) {
            gej_double(r, p);
        } else {
            gej_set_inf(r);
        }
        return;
    }
    fe_sqr(&hh, &h);
    fe_add(&i, &hh, &hh);
    fe_add(&i, &i, &i);
    fe_mul(&j, &h, &i);
    fe_mul(&v, &p->x, &i);
    fe_sqr(&x, &rr);
    fe_sub(&x, &x, &j);
    fe_sub(&x, &x, &v);
    fe_sub(&x, &x, &v);
    fe_sub(&t, &v, &x);
    fe_mul(&y, &rr, &t);
    fe_mul(&t, &p->y, &j);
    fe_sub(&y, &y, &t);
    fe_sub(&y, &y, &t);
    fe_add(&t, &p->z, &h);
    fe_sqr(&z, &t);
    fe_sub(&z, &z, &z1z1);
    fe_sub(&z, &z, &hh);
    fe_copy(&r->x, &x);
    fe_copy(&r->y, &y);
    fe_copy(&r->z, &z);
    r->infinity = 0;
}

P521_HD int gej_to_affine(Ge* r, const Gej* p) {
    if (p->infinity) return 0;
    Fe z, zinv, z2, z3;
    fe_copy(&z, &p->z);
    fe_normalize(&z);
    if (fe_is0(&z)) return 0;
    fe_inv(&zinv, &z);
    fe_sqr(&z2, &zinv);
    fe_mul(&z3, &z2, &zinv);
    fe_mul(&r->x, &p->x, &z2);
    fe_mul(&r->y, &p->y, &z3);
    fe_normalize(&r->x);
    fe_normalize(&r->y);
    return 1;
}

P521_HD int ge_lift_x(Ge* r, const uint8_t x66[66], int odd) {
    Fe x, rhs, y, t, b, three;
    if (!fe_from_be66(&x, x66)) return 0;
    fe_sqr(&t, &x);
    fe_set0(&three);
    three.d[0] = 3;
    fe_sub(&rhs, &t, &three);
    fe_mul(&rhs, &rhs, &x);
    fe_set_b(&b);
    fe_add(&rhs, &rhs, &b);
    if (!fe_sqrt(&y, &rhs)) return 0;
    if (fe_is_odd(&y) != odd) fe_neg(&y, &y);
    if (fe_is_odd(&y) != odd) return 0;
    fe_copy(&r->x, &x);
    fe_copy(&r->y, &y);
    return 1;
}

struct Sc {
    uint64_t d[9];
};

P521_HD void sc_from_be66(Sc* r, const uint8_t b[66]) {
    uint8_t le[66];
    for (int i = 0; i < 66; ++i) le[i] = b[65 - i];
    for (int i = 0; i < 8; ++i) {
        uint64_t w = 0;
        for (int k = 0; k < 8; ++k) w |= (uint64_t)le[i * 8 + k] << (8 * k);
        r->d[i] = w;
    }
    r->d[8] = (uint64_t)le[64] | ((uint64_t)le[65] << 8);
}

P521_HD int sc_lt_n(const Sc* s) {
    static const uint64_t N[9] = {
        0xbb6fb71e91386409ULL, 0x3bb5c9b8899c47aeULL, 0x7fcc0148f709a5d0ULL,
        0x51868783bf2f966bULL, 0xfffffffffffffffaULL, 0xffffffffffffffffULL,
        0xffffffffffffffffULL, 0xffffffffffffffffULL, 0x00000000000001ffULL};
    for (int i = 8; i >= 0; --i) {
        if (s->d[i] < N[i]) return 1;
        if (s->d[i] > N[i]) return 0;
    }
    return 0;
}

P521_HD int sc_bit(const Sc* s, int bit) {
    return (int)((s->d[bit >> 6] >> (bit & 63)) & 1);
}

P521_HD void gej_shamir(Gej* r, const Sc* s, const Sc* e, const Ge* p) {
    Ge g, negp;
    fe_set_gx(&g.x);
    fe_set_gy(&g.y);
    fe_copy(&negp.x, &p->x);
    fe_neg(&negp.y, &p->y);
    Gej acc;
    gej_set_inf(&acc);
    for (int bit = 520; bit >= 0; --bit) {
        Gej tmp;
        gej_double(&tmp, &acc);
        acc = tmp;
        if (sc_bit(s, bit)) {
            gej_add_affine(&tmp, &acc, &g);
            acc = tmp;
        }
        if (sc_bit(e, bit)) {
            gej_add_affine(&tmp, &acc, &negp);
            acc = tmp;
        }
    }
    *r = acc;
}
