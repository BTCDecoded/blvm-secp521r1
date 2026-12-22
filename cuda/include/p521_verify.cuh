#pragma once
#include "p521_point.cuh"

P521_HD int packed66_syntax_ok(const uint8_t enc[66]) {
    if (enc[0] & 0x7e) return 0;
    uint8_t x[66];
    for (int i = 0; i < 66; ++i) x[i] = enc[i];
    x[0] &= 0x01;
    Fe fe;
    return fe_from_be66(&fe, x);
}

P521_HD int hashstone_verify_one(const uint8_t pk[66], const uint8_t sig[132],
                                 const uint8_t e66[66]) {
    if (!packed66_syntax_ok(pk) || !packed66_syntax_ok(sig)) return 0;
    Sc s, e;
    sc_from_be66(&s, sig + 66);
    if (!sc_lt_n(&s)) return 0;
    sc_from_be66(&e, e66);
    Ge P;
    uint8_t px[66];
    for (int i = 0; i < 66; ++i) px[i] = pk[i];
    int odd = (px[0] & 0x80) != 0;
    px[0] &= 0x01;
    if (!ge_lift_x(&P, px, odd)) return 0;
    Gej R;
    gej_shamir(&R, &s, &e, &P);
    Ge A;
    if (!gej_to_affine(&A, &R)) return 0;
    uint8_t enc[66];
    fe_to_be66(enc, &A.x);
    enc[0] |= (uint8_t)(fe_is_odd(&A.y) << 7);
    for (int i = 0; i < 66; ++i) {
        if (enc[i] != sig[i]) return 0;
    }
    return 1;
}

P521_HD int delving_verify_one(const uint8_t pk[66], const uint8_t sig[132],
                               const uint8_t e66[66]) {
    Fe rfe;
    if (!fe_from_be66(&rfe, sig)) return 0;
    Sc s, e;
    sc_from_be66(&s, sig + 66);
    if (!sc_lt_n(&s)) return 0;
    sc_from_be66(&e, e66);
    Ge P;
    if (!ge_lift_x(&P, pk, 0)) return 0;
    Gej R;
    gej_shamir(&R, &s, &e, &P);
    Ge A;
    if (!gej_to_affine(&A, &R)) return 0;
    if (fe_is_odd(&A.y)) return 0;
    uint8_t xb[66];
    fe_to_be66(xb, &A.x);
    for (int i = 0; i < 66; ++i) {
        if (xb[i] != sig[i]) return 0;
    }
    return 1;
}

#ifdef __CUDACC__
extern "C" {
__global__ void blvm_p521_hashstone_verify_batch_kernel(const uint8_t* pks, const uint8_t* sigs,
                                                        const uint8_t* challenges, uint8_t* out,
                                                        size_t n) {
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    out[i] = (uint8_t)hashstone_verify_one(pks + i * 66, sigs + i * 132, challenges + i * 66);
}

__global__ void blvm_p521_delving_verify_batch_kernel(const uint8_t* pks, const uint8_t* sigs,
                                                      const uint8_t* challenges, uint8_t* out,
                                                      size_t n) {
    size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    out[i] = (uint8_t)delving_verify_one(pks + i * 66, sigs + i * 132, challenges + i * 66);
}
}
#endif
