/* NIST P-521 field GF(2^521 - 1), 9 little-endian u64 limbs. */
#pragma once
#include "p521_hd.h"
#include <stdint.h>

struct Fe {
    uint64_t d[9];
};

P521_HD_INLINE void fe_set0(Fe* r) {
    for (int i = 0; i < 9; ++i) r->d[i] = 0;
}

P521_HD_INLINE void fe_set1(Fe* r) {
    fe_set0(r);
    r->d[0] = 1;
}

P521_HD_INLINE void fe_copy(Fe* r, const Fe* a) {
    for (int i = 0; i < 9; ++i) r->d[i] = a->d[i];
}

P521_HD_INLINE int fe_is0(const Fe* a) {
    uint64_t acc = 0;
    for (int i = 0; i < 9; ++i) acc |= a->d[i];
    return acc == 0;
}

P521_HD_INLINE int fe_eq(const Fe* a, const Fe* b) {
    uint64_t acc = 0;
    for (int i = 0; i < 9; ++i) acc |= a->d[i] ^ b->d[i];
    return acc == 0;
}

P521_HD_INLINE int fe_is_odd(const Fe* a) { return (int)(a->d[0] & 1); }

P521_HD void fe_normalize(Fe* r) {
    for (int pass = 0; pass < 3; ++pass) {
        uint64_t c = r->d[8] >> 9;
        r->d[8] &= 0x1ff;
        if (c == 0) break;
        unsigned __int128 s = (unsigned __int128)r->d[0] + c;
        r->d[0] = (uint64_t)s;
        uint64_t k = (uint64_t)(s >> 64);
        for (int i = 1; i < 8; ++i) {
            s = (unsigned __int128)r->d[i] + k;
            r->d[i] = (uint64_t)s;
            k = (uint64_t)(s >> 64);
        }
        r->d[8] += k;
    }
    uint64_t all = r->d[8] ^ 0x1ff;
    for (int i = 0; i < 8; ++i) all |= r->d[i] ^ 0xffffffffffffffffULL;
    if (all == 0) fe_set0(r);
}

P521_HD void fe_add(Fe* r, const Fe* a, const Fe* b) {
    unsigned __int128 s = 0;
    for (int i = 0; i < 9; ++i) {
        s += (unsigned __int128)a->d[i] + b->d[i];
        r->d[i] = (uint64_t)s;
        s >>= 64;
    }
    fe_normalize(r);
}

P521_HD void fe_sub(Fe* r, const Fe* a, const Fe* b) {
    Fe nb;
    for (int i = 0; i < 8; ++i) nb.d[i] = ~b->d[i];
    nb.d[8] = (~b->d[8]) & 0x1ff;
    fe_add(r, a, &nb);
}

P521_HD void fe_neg(Fe* r, const Fe* a) {
    Fe z;
    fe_set0(&z);
    fe_sub(r, &z, a);
}

P521_HD void fe_mul(Fe* r, const Fe* a, const Fe* b) {
    uint64_t t[18];
    for (int i = 0; i < 18; ++i) t[i] = 0;
    for (int i = 0; i < 9; ++i) {
        unsigned __int128 carry = 0;
        for (int j = 0; j < 9; ++j) {
            unsigned __int128 p = (unsigned __int128)a->d[i] * b->d[j] + t[i + j] + carry;
            t[i + j] = (uint64_t)p;
            carry = p >> 64;
        }
        int k = i + 9;
        while (carry && k < 18) {
            unsigned __int128 s = (unsigned __int128)t[k] + (uint64_t)carry;
            t[k] = (uint64_t)s;
            carry = (carry >> 64) + (s >> 64);
            ++k;
        }
    }
    Fe lo, hi;
    for (int i = 0; i < 8; ++i) lo.d[i] = t[i];
    lo.d[8] = t[8] & 0x1ff;
    hi.d[0] = (t[8] >> 9) | (t[9] << 55);
    for (int i = 1; i < 8; ++i) hi.d[i] = (t[8 + i] >> 9) | (t[9 + i] << 55);
    hi.d[8] = (t[16] >> 9) | (t[17] << 55);
    fe_add(r, &lo, &hi);
}

P521_HD void fe_sqr(Fe* r, const Fe* a) { fe_mul(r, a, a); }

P521_HD void fe_sqr_n(Fe* r, const Fe* a, int n) {
    fe_copy(r, a);
    for (int i = 0; i < n; ++i) fe_sqr(r, r);
}

P521_HD void fe_inv(Fe* r, const Fe* a) {
    Fe base, acc;
    fe_copy(&base, a);
    fe_set1(&acc);
    /* p-2 = 2^521-3: bits 2..520 = 1, bit 1 = 0, bit 0 = 1. */
    for (int bit = 520; bit >= 0; --bit) {
        fe_sqr(&acc, &acc);
        if (bit != 1) fe_mul(&acc, &acc, &base);
    }
    if (fe_is0(a)) fe_set0(&acc);
    fe_copy(r, &acc);
}

P521_HD int fe_sqrt(Fe* r, const Fe* a) {
    Fe root, chk, aa;
    fe_sqr_n(&root, a, 519);
    fe_sqr(&chk, &root);
    fe_copy(&aa, a);
    fe_normalize(&chk);
    fe_normalize(&aa);
    if (!fe_eq(&chk, &aa)) return 0;
    fe_copy(r, &root);
    return 1;
}

P521_HD int fe_from_be66(Fe* r, const uint8_t b[66]) {
    if (b[0] > 1) return 0;
    uint8_t le[66];
    for (int i = 0; i < 66; ++i) le[i] = b[65 - i];
    for (int i = 0; i < 8; ++i) {
        uint64_t w = 0;
        for (int k = 0; k < 8; ++k) w |= (uint64_t)le[i * 8 + k] << (8 * k);
        r->d[i] = w;
    }
    r->d[8] = ((uint64_t)le[64] | ((uint64_t)le[65] << 8)) & 0x1ff;
    uint64_t all = r->d[8] ^ 0x1ff;
    for (int i = 0; i < 8; ++i) all |= r->d[i] ^ 0xffffffffffffffffULL;
    return all != 0;
}

P521_HD void fe_to_be66(uint8_t b[66], const Fe* a) {
    Fe t;
    fe_copy(&t, a);
    fe_normalize(&t);
    uint8_t le[66];
    for (int i = 0; i < 66; ++i) le[i] = 0;
    for (int i = 0; i < 8; ++i) {
        for (int k = 0; k < 8; ++k) le[i * 8 + k] = (uint8_t)(t.d[i] >> (8 * k));
    }
    le[64] = (uint8_t)(t.d[8] & 0xff);
    le[65] = (uint8_t)((t.d[8] >> 8) & 0x01);
    for (int i = 0; i < 66; ++i) b[i] = le[65 - i];
}

P521_HD void fe_set_b(Fe* r) {
    static const uint8_t B[66] = {
        0x00, 0x51, 0x95, 0x3e, 0xb9, 0x61, 0x8e, 0x1c, 0x9a, 0x1f, 0x92, 0x9a, 0x21, 0xa0, 0xb6, 0x85,
        0x40, 0xee, 0xa2, 0xda, 0x72, 0x5b, 0x99, 0xb3, 0x15, 0xf3, 0xb8, 0xb4, 0x89, 0x91, 0x8e, 0xf1,
        0x09, 0xe1, 0x56, 0x19, 0x39, 0x51, 0xec, 0x7e, 0x93, 0x7b, 0x16, 0x52, 0xc0, 0xbd, 0x3b, 0xb1,
        0xbf, 0x07, 0x35, 0x73, 0xdf, 0x88, 0x3d, 0x2c, 0x34, 0xf1, 0xef, 0x45, 0x1f, 0xd4, 0x6b, 0x50,
        0x3f, 0x00};
    fe_from_be66(r, B);
}

P521_HD void fe_set_gx(Fe* r) {
    static const uint8_t X[66] = {
        0x00, 0xc6, 0x85, 0x8e, 0x06, 0xb7, 0x04, 0x04, 0xe9, 0xcd, 0x9e, 0x3e, 0xcb, 0x66, 0x23, 0x95,
        0xb4, 0x42, 0x9c, 0x64, 0x81, 0x39, 0x05, 0x3f, 0xb5, 0x21, 0xf8, 0x28, 0xaf, 0x60, 0x6b, 0x4d,
        0x3d, 0xba, 0xa1, 0x4b, 0x5e, 0x77, 0xef, 0xe7, 0x59, 0x28, 0xfe, 0x1d, 0xc1, 0x27, 0xa2, 0xff,
        0xa8, 0xde, 0x33, 0x48, 0xb3, 0xc1, 0x85, 0x6a, 0x42, 0x9b, 0xf9, 0x7e, 0x7e, 0x31, 0xc2, 0xe5,
        0xbd, 0x66};
    fe_from_be66(r, X);
}

P521_HD void fe_set_gy(Fe* r) {
    static const uint8_t Y[66] = {
        0x01, 0x18, 0x39, 0x29, 0x6a, 0x78, 0x9a, 0x3b, 0xc0, 0x04, 0x5c, 0x8a, 0x5f, 0xb4, 0x2c, 0x7d,
        0x1b, 0xd9, 0x98, 0xf5, 0x44, 0x49, 0x57, 0x9b, 0x44, 0x68, 0x17, 0xaf, 0xbd, 0x17, 0x27, 0x3e,
        0x66, 0x2c, 0x97, 0xee, 0x72, 0x99, 0x5e, 0xf4, 0x26, 0x40, 0xc5, 0x50, 0xb9, 0x01, 0x3f, 0xad,
        0x07, 0x61, 0x35, 0x3c, 0x70, 0x86, 0xa2, 0x72, 0xc2, 0x40, 0x88, 0xbe, 0x94, 0x76, 0x9f, 0xd1,
        0x66, 0x50};
    fe_from_be66(r, Y);
}
