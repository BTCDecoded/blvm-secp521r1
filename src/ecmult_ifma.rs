//! Native `12×44` AVX-512 IFMA (`vpmadd52luq` / `vpmadd52huq`) public-verification
//! engine for GF(2^521 - 1) and P-521.
//!
//! Runtime CPUID dispatched (via `crate::field_x86_64::has_avx512_ifma()`) so the
//! compiled binary remains 100% portable to baseline x86-64 CPUs, while `no_std`
//! builds never compile this module and retain `#![forbid(unsafe_code)]`.
//!
//! All field arithmetic (`mul`, `sqr`, `add`, `sub`, `neg`) is straight-line
//! constant-time ALU/SIMD code with zero secret-dependent branches or loads.
//!
//! Representation: 12 limbs in radix `2^44` (`12 * 44 = 528 = 521 + 7`), so
//! `2^528 ≡ 128 (mod 2^521 - 1)`. Every normalized `Fe44` satisfies `limb[i] < 2^45`
//! for all `i ∈ 0..12`, so wrapped limbs (`limb[i] << 7 < 2^52`) fit directly
//! inside 52-bit `vpmadd52` operands.

#![allow(unsafe_code)]
// `build.rs` only sets `cfg(has_stable_avx512)` on `rustc >= 1.89`, where
// AVX-512 target features and `_mm512_*` intrinsics are stable.
#![allow(clippy::incompatible_msrv)]

use crate::field::FieldElement;
use crate::group::{Affine, JAC_INF, Jacobian};
use crate::scalar::Scalar;
use crate::tables::{
    COMB_BLOCKS, COMB_POINTS, COMB_SCALAR_OFFSET, COMB_SPACING, COMB_TEETH, GEN_COMB_TABLE,
};
use core::arch::asm;
use core::mem::MaybeUninit;
use std::boxed::Box;
use std::sync::OnceLock;
use std::vec;
use std::vec::Vec;

const M44: u64 = (1u64 << 44) - 1;
const M37: u64 = (1u64 << 37) - 1;
const M58: u64 = (1u64 << 58) - 1;
const M57: u64 = (1u64 << 57) - 1;

/// 12×44 field element in GF(2^521 - 1), 64-byte aligned for single-cycle `zmm` + `ymm` loads.
/// Invariant: every limb is `< 2^45`.
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct Fe44(pub [u64; 12]);

const FE44_ZERO: Fe44 = Fe44([0; 12]);
const FE44_ONE: Fe44 = Fe44([1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);

#[repr(C, align(64))]
struct WrapIdx([u64; 8]);

// vpermt2q(c_hi << 7, CARRY_WRAP_IDX, c_lo) -> [c11 << 7, c0, c1, c2, c3, c4, c5, c6]
static CARRY_WRAP_IDX: WrapIdx = WrapIdx([3, 8, 9, 10, 11, 12, 13, 14]);

// Even/odd squaring carry wrap & interleave indices:
// vpermt2q(o_c << 7, EO_WRAP_IDX, o_c) -> [o_c[5] << 7, o_c[0..4], 0, 0]
static EO_WRAP_IDX: WrapIdx = WrapIdx([5, 8, 9, 10, 11, 12, 0, 0]);
// vpermi2q(EO_LO_IDX, e_fin, o_fin) -> [e0, o0, e1, o1, e2, o2, e3, o3]
static EO_LO_IDX: WrapIdx = WrapIdx([0, 8, 1, 9, 2, 10, 3, 11]);
// vpermi2q(EO_HI_IDX, e_fin, o_fin) -> [e4, o4, e5, o5, _, _, _, _]
static EO_HI_IDX: WrapIdx = WrapIdx([4, 12, 5, 13, 0, 0, 0, 0]);

// Aligned subtraction biases (multiples of 128*p = 2^528 - 128)
const Q4: u64 = 4 * M44;
const Q16: u64 = 16 * M44;
const Q32: u64 = 32 * M44;
static Q4_LO: WrapIdx = WrapIdx([Q4 - 508, Q4, Q4, Q4, Q4, Q4, Q4, Q4]);
static Q16_LO: WrapIdx = WrapIdx([Q16 - 16 * 127, Q16, Q16, Q16, Q16, Q16, Q16, Q16]);
static Q32_LO: WrapIdx = WrapIdx([Q32 - 32 * 127, Q32, Q32, Q32, Q32, Q32, Q32, Q32]);

impl Fe44 {
    /// Convert a 9×58 `FieldElement` (any valid magnitude) to canonical `Fe44` (`< 2^44`).
    pub(crate) fn from_fe(fe: &FieldElement) -> Self {
        let mut norm = *fe;
        norm.normalize();
        let t = norm.0;
        // Pack 9×58 -> 9×64 -> 12×44
        let w = [
            t[0] | (t[1] << 58),
            (t[1] >> 6) | (t[2] << 52),
            (t[2] >> 12) | (t[3] << 46),
            (t[3] >> 18) | (t[4] << 40),
            (t[4] >> 24) | (t[5] << 34),
            (t[5] >> 30) | (t[6] << 28),
            (t[6] >> 36) | (t[7] << 22),
            (t[7] >> 42) | (t[8] << 16),
            t[8] >> 48,
        ];
        Fe44([
            w[0] & M44,
            ((w[0] >> 44) | (w[1] << 20)) & M44,
            ((w[1] >> 24) | (w[2] << 40)) & M44,
            (w[2] >> 4) & M44,
            ((w[2] >> 48) | (w[3] << 16)) & M44,
            ((w[3] >> 28) | (w[4] << 36)) & M44,
            (w[4] >> 8) & M44,
            ((w[4] >> 52) | (w[5] << 12)) & M44,
            ((w[5] >> 32) | (w[6] << 32)) & M44,
            (w[6] >> 12) & M44,
            ((w[6] >> 56) | (w[7] << 8)) & M44,
            ((w[7] >> 36) | (w[8] << 28)) & M37,
        ])
    }

    /// Convert `Fe44` (`< 2^45`) back to canonical 9×58 `FieldElement`.
    pub(crate) fn to_fe(self) -> FieldElement {
        let mut t = self.0;
        let mut c = 0u64;
        for i in 0..11 {
            t[i] += c;
            c = t[i] >> 44;
            t[i] &= M44;
        }
        t[11] += c;
        let top = t[11] >> 37;
        t[11] &= M37;
        t[0] += top;
        let mut c = 0u64;
        for i in 0..11 {
            t[i] += c;
            c = t[i] >> 44;
            t[i] &= M44;
        }
        t[11] += c;
        let top2 = t[11] >> 37;
        t[11] &= M37;
        t[0] += top2;
        let w = [
            t[0] | (t[1] << 44),
            (t[1] >> 20) | (t[2] << 24),
            (t[2] >> 40) | (t[3] << 4) | (t[4] << 48),
            (t[4] >> 16) | (t[5] << 28),
            (t[5] >> 36) | (t[6] << 8) | (t[7] << 52),
            (t[7] >> 12) | (t[8] << 32),
            (t[8] >> 32) | (t[9] << 12) | (t[10] << 56),
            (t[10] >> 8) | (t[11] << 36),
            t[11] >> 28,
        ];
        let mut fe = FieldElement([
            w[0] & M58,
            ((w[0] >> 58) | (w[1] << 6)) & M58,
            ((w[1] >> 52) | (w[2] << 12)) & M58,
            ((w[2] >> 46) | (w[3] << 18)) & M58,
            ((w[3] >> 40) | (w[4] << 24)) & M58,
            ((w[4] >> 34) | (w[5] << 30)) & M58,
            ((w[5] >> 28) | (w[6] << 36)) & M58,
            ((w[6] >> 22) | (w[7] << 42)) & M58,
            ((w[7] >> 16) | (w[8] << 48)) & M57,
        ]);
        fe.normalize();
        fe
    }

    #[inline]
    fn is_zero_var(&self) -> bool {
        // 3-cycle fast path: for any 0 (mod 2^521-1) with limbs < 2^45, limb 2 plus
        // carry from limb 1 must lie within {M44-1, M44, 0} (mod 2^44).
        if ((self.0[2] + (self.0[1] >> 44) + 2) & M44) > 2 {
            return false;
        }
        // Carry-reduce once; fast early exit when limb 0 is neither 0 nor M44.
        let mut t = self.0;
        let top = t[11] >> 37;
        t[11] &= M37;
        t[0] += top;
        let mut c = 0u64;
        for i in 0..11 {
            t[i] += c;
            c = t[i] >> 44;
            t[i] &= M44;
        }
        t[11] += c;
        let top2 = t[11] >> 37;
        t[11] &= M37;
        t[0] += top2;
        if t[0] >= (1u64 << 44) {
            let mut c = 0u64;
            for i in 0..11 {
                t[i] += c;
                c = t[i] >> 44;
                t[i] &= M44;
            }
            t[11] += c;
        }
        let l0 = t[0];
        if l0 != 0 && l0 != M44 {
            return false;
        }
        let mut all_zero = t[11];
        let mut diff_p = t[11] ^ M37;
        for i in 0..11 {
            all_zero |= t[i];
            diff_p |= t[i] ^ M44;
        }
        all_zero == 0 || diff_p == 0
    }

    #[inline]
    fn invert_var(&self) -> Self {
        Fe44::from_fe(&self.to_fe().inverse_var())
    }
}

/// 48-IFMA `12×44` AVX-512 IFMA cyclic multiplication (`valignq` + `{1to8}`/`{1to4}`,
/// dual accumulators, zero table permutes in hot rows).
/// Inputs: `a[0..11] < 2^45`, `b[0..11] < 2^48`. Output: `out[0..11] < 2^45`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn mul_44_uninit(out: &mut MaybeUninit<Fe44>, a: &Fe44, b: &Fe44) {
    let wrap_ptr = (&CARRY_WRAP_IDX as *const WrapIdx).cast::<u8>();
    unsafe {
        asm!(
            "vmovdqa64 zmm10, zmmword ptr [rsi]",      // a_lo  = [a0..a7]
            "vmovdqa64 ymm12, ymmword ptr [rsi + 64]", // a_hi8 = [a8..a11, 0,0,0,0]
            "valignq zmm11, zmm12, zmm10, 4",          // a_hi  = [a4..a11] (zero STLF stall!)
            "vpsllq zmm13, zmm10, 7",                  // w_lo  = 128*[a0..a7]
            "vpsllq zmm14, zmm11, 7",                  // w_hi  = 128*[a4..a11]
            "vpsllq ymm15, ymm12, 7",                  // w_hi8 = 128*[a8..a11, 0,0,0,0]

            // Dual accumulators: (zmm0/1, ymm2/3) for even r, (zmm4/5, ymm6/7) for odd r
            "vpxorq zmm0, zmm0, zmm0",
            "vpxorq zmm1, zmm1, zmm1",
            "vpxorq ymm2, ymm2, ymm2",
            "vpxorq ymm3, ymm3, ymm3",
            "vpxorq zmm4, zmm4, zmm4",
            "vpxorq zmm5, zmm5, zmm5",
            "vpxorq ymm6, ymm6, ymm6",
            "vpxorq ymm7, ymm7, ymm7",

            // r = 0 (even)
            "vpmadd52luq zmm0, zmm10, qword ptr [rdx]{{1to8}}",
            "vpmadd52huq zmm1, zmm10, qword ptr [rdx]{{1to8}}",
            "vpmadd52luq ymm2, ymm12, qword ptr [rdx]{{1to4}}",
            "vpmadd52huq ymm3, ymm12, qword ptr [rdx]{{1to4}}",

            // r = 1 (odd) — save zmm16 for r=9 hi
            "valignq zmm16, zmm10, zmm14, 7",
            "valignq zmm20, zmm12, zmm10, 7",
            "vpmadd52luq zmm4, zmm16, qword ptr [rdx + 8]{{1to8}}",
            "vpmadd52huq zmm5, zmm16, qword ptr [rdx + 8]{{1to8}}",
            "vpmadd52luq ymm6, ymm20, qword ptr [rdx + 8]{{1to4}}",
            "vpmadd52huq ymm7, ymm20, qword ptr [rdx + 8]{{1to4}}",

            // r = 2 (even) — save zmm17 for r=10 hi
            "valignq zmm17, zmm10, zmm14, 6",
            "valignq zmm20, zmm12, zmm10, 6",
            "vpmadd52luq zmm0, zmm17, qword ptr [rdx + 16]{{1to8}}",
            "vpmadd52huq zmm1, zmm17, qword ptr [rdx + 16]{{1to8}}",
            "vpmadd52luq ymm2, ymm20, qword ptr [rdx + 16]{{1to4}}",
            "vpmadd52huq ymm3, ymm20, qword ptr [rdx + 16]{{1to4}}",

            // r = 3 (odd) — save zmm18 for r=11 hi
            "valignq zmm18, zmm10, zmm14, 5",
            "valignq zmm20, zmm12, zmm10, 5",
            "vpmadd52luq zmm4, zmm18, qword ptr [rdx + 24]{{1to8}}",
            "vpmadd52huq zmm5, zmm18, qword ptr [rdx + 24]{{1to8}}",
            "vpmadd52luq ymm6, ymm20, qword ptr [rdx + 24]{{1to4}}",
            "vpmadd52huq ymm7, ymm20, qword ptr [rdx + 24]{{1to4}}",

            // r = 4 (even) — hi is ymm11 ([a4..a7])
            "valignq zmm19, zmm10, zmm14, 4",
            "vpmadd52luq zmm0, zmm19, qword ptr [rdx + 32]{{1to8}}",
            "vpmadd52huq zmm1, zmm19, qword ptr [rdx + 32]{{1to8}}",
            "vpmadd52luq ymm2, ymm11, qword ptr [rdx + 32]{{1to4}}",
            "vpmadd52huq ymm3, ymm11, qword ptr [rdx + 32]{{1to4}}",

            // r = 5 (odd)
            "valignq zmm21, zmm10, zmm14, 3",
            "valignq zmm20, zmm12, zmm10, 3",
            "vpmadd52luq zmm4, zmm21, qword ptr [rdx + 40]{{1to8}}",
            "vpmadd52huq zmm5, zmm21, qword ptr [rdx + 40]{{1to8}}",
            "vpmadd52luq ymm6, ymm20, qword ptr [rdx + 40]{{1to4}}",
            "vpmadd52huq ymm7, ymm20, qword ptr [rdx + 40]{{1to4}}",

            // r = 6 (even)
            "valignq zmm19, zmm10, zmm14, 2",
            "valignq zmm20, zmm12, zmm10, 2",
            "vpmadd52luq zmm0, zmm19, qword ptr [rdx + 48]{{1to8}}",
            "vpmadd52huq zmm1, zmm19, qword ptr [rdx + 48]{{1to8}}",
            "vpmadd52luq ymm2, ymm20, qword ptr [rdx + 48]{{1to4}}",
            "vpmadd52huq ymm3, ymm20, qword ptr [rdx + 48]{{1to4}}",

            // r = 7 (odd)
            "valignq zmm21, zmm10, zmm14, 1",
            "valignq zmm20, zmm12, zmm10, 1",
            "vpmadd52luq zmm4, zmm21, qword ptr [rdx + 56]{{1to8}}",
            "vpmadd52huq zmm5, zmm21, qword ptr [rdx + 56]{{1to8}}",
            "vpmadd52luq ymm6, ymm20, qword ptr [rdx + 56]{{1to4}}",
            "vpmadd52huq ymm7, ymm20, qword ptr [rdx + 56]{{1to4}}",

            // r = 8 (even) — lo is zmm14 (w_hi), hi is ymm10 ([a0..a3])
            "vpmadd52luq zmm0, zmm14, qword ptr [rdx + 64]{{1to8}}",
            "vpmadd52huq zmm1, zmm14, qword ptr [rdx + 64]{{1to8}}",
            "vpmadd52luq ymm2, ymm10, qword ptr [rdx + 64]{{1to4}}",
            "vpmadd52huq ymm3, ymm10, qword ptr [rdx + 64]{{1to4}}",

            // r = 9 (odd) — hi reuses ymm16
            "valignq zmm21, zmm15, zmm13, 3",
            "vpmadd52luq zmm4, zmm21, qword ptr [rdx + 72]{{1to8}}",
            "vpmadd52huq zmm5, zmm21, qword ptr [rdx + 72]{{1to8}}",
            "vpmadd52luq ymm6, ymm16, qword ptr [rdx + 72]{{1to4}}",
            "vpmadd52huq ymm7, ymm16, qword ptr [rdx + 72]{{1to4}}",

            // r = 10 (even) — hi reuses ymm17
            "valignq zmm19, zmm15, zmm13, 2",
            "vpmadd52luq zmm0, zmm19, qword ptr [rdx + 80]{{1to8}}",
            "vpmadd52huq zmm1, zmm19, qword ptr [rdx + 80]{{1to8}}",
            "vpmadd52luq ymm2, ymm17, qword ptr [rdx + 80]{{1to4}}",
            "vpmadd52huq ymm3, ymm17, qword ptr [rdx + 80]{{1to4}}",

            // r = 11 (odd) — hi reuses ymm18
            "valignq zmm21, zmm15, zmm13, 1",
            "vpmadd52luq zmm4, zmm21, qword ptr [rdx + 88]{{1to8}}",
            "vpmadd52huq zmm5, zmm21, qword ptr [rdx + 88]{{1to8}}",
            "vpmadd52luq ymm6, ymm18, qword ptr [rdx + 88]{{1to4}}",
            "vpmadd52huq ymm7, ymm18, qword ptr [rdx + 88]{{1to4}}",

            // Merge dual accumulators
            "vpaddq zmm0, zmm0, zmm4",
            "vpaddq zmm1, zmm1, zmm5",
            "vpaddq ymm2, ymm2, ymm6",
            "vpaddq ymm3, ymm3, ymm7",

            // ---- Vector Carry Pass 1 ----
            "vpbroadcastq zmm30, {m44}",
            "vmovdqa64 zmm28, zmmword ptr [{wrap}]",
            "vpsrlq zmm4, zmm0, 44",
            "vpsllq zmm1, zmm1, 8",
            "vpaddq zmm4, zmm4, zmm1",
            "vpandq zmm0, zmm0, zmm30",

            "vpsrlq ymm5, ymm2, 44",
            "vpsllq ymm3, ymm3, 8",
            "vpaddq ymm5, ymm5, ymm3",
            "vpandq ymm2, ymm2, ymm30",

            "valignq zmm6, zmm5, zmm4, 7",
            "vpaddq ymm2, ymm2, ymm6",
            "vpsllq ymm7, ymm5, 7",
            "vpermt2q zmm7, zmm28, zmm4",
            "vpaddq zmm0, zmm0, zmm7",

            // ---- Vector Carry Pass 2 ----
            "vpsrlq zmm4, zmm0, 44",
            "vpandq zmm0, zmm0, zmm30",
            "vpsrlq ymm5, ymm2, 44",
            "vpandq ymm2, ymm2, ymm30",

            "valignq zmm6, zmm5, zmm4, 7",
            "vpaddq ymm2, ymm2, ymm6",
            "vpsllq ymm7, ymm5, 7",
            "vpermt2q zmm7, zmm28, zmm4",
            "vpaddq zmm0, zmm0, zmm7",

            "vmovdqa64 zmmword ptr [rdi], zmm0",
            "vmovdqa64 ymmword ptr [rdi + 64], ymm2",

            m44 = in(reg) M44,
            wrap = in(reg) wrap_ptr,
            in("rdi") out.as_mut_ptr(),
            in("rsi") a.0.as_ptr(),
            in("rdx") b.0.as_ptr(),
            out("zmm0") _, out("zmm1") _, out("zmm2") _, out("zmm3") _,
            out("zmm4") _, out("zmm5") _, out("zmm6") _, out("zmm7") _,
            out("zmm10") _, out("zmm11") _, out("zmm12") _, out("zmm13") _,
            out("zmm14") _, out("zmm15") _, out("zmm16") _, out("zmm17") _,
            out("zmm18") _, out("zmm19") _, out("zmm20") _, out("zmm21") _,
            out("zmm28") _, out("zmm30") _,
            options(nostack),
        );
    }
}

/// 26-IFMA Even/Odd `12×44` AVX-512 IFMA squaring (shared `valignq` slices,
/// dual accumulators, zero bias, 100% vector carry).
/// Input: `a[0..11] < 2^45`. Output: `out[0..11] < 2^45`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn sqr_44_uninit(out: &mut MaybeUninit<Fe44>, a: &Fe44) {
    let eo_wrap_ptr = (&EO_WRAP_IDX as *const WrapIdx).cast::<u8>();
    let eo_lo_ptr = (&EO_LO_IDX as *const WrapIdx).cast::<u8>();
    let eo_hi_ptr = (&EO_HI_IDX as *const WrapIdx).cast::<u8>();
    unsafe {
        asm!(
            "vmovdqa64 zmm10, zmmword ptr [rsi]",      // va_lo  = [a0..a7]
            "vmovdqa64 ymm12, ymmword ptr [rsi + 64]", // va_hi8 = [a8..a11, 0,0,0,0]
            "valignq zmm11, zmm12, zmm10, 4",          // va_hi  = [a4..a11] (zero STLF stall!)
            "vpsllq zmm14, zmm11, 7",                  // w_hi   = 128*[a4..a11]
            "vpaddq zmm13, zmm10, zmm10",              // two_lo = 2*[a0..a7]
            "vpaddq zmm15, zmm11, zmm11",              // two_hi = 2*[a4..a11] (= R3)
            "vpaddq ymm16, ymm12, ymm12",              // two_hi8= 2*[a8..a11, 0,0,0,0]

            // Shared left/right slices for even (k=0,2,4,6,8,10) and odd (k=1,3,5,7,9,11)
            "valignq zmm17, zmm11, zmm11, 2",          // D_hi   = [a6..a11, ..]
            "valignq zmm18, zmm14, zmm14, 2",          // w_D_hi = 128*[a6..a11, ..]
            "valignq zmm19, zmm16, zmm13, 1",          // R0     = 2*[a1..a8]
            "valignq zmm20, zmm10, zmm14, 7",          // L1     = [128*a11, a0..a6]
            "valignq zmm21, zmm16, zmm13, 2",          // R1     = 2*[a2..a9]
            "valignq zmm22, zmm10, zmm14, 6",          // L2     = [128*a10, 128*a11, a0..a5]
            "valignq zmm23, zmm16, zmm13, 3",          // R2     = 2*[a3..a10]
            "valignq zmm24, zmm10, zmm14, 5",          // L3     = [128*a9..128*a11, a0..a4]
            "valignq zmm25, zmm10, zmm14, 4",          // L4     = [128*a8..128*a11, a0..a3]
            "valignq zmm26, zmm16, zmm13, 5",          // R4     = 2*[a5..a11, _]
            "valignq zmm27, zmm10, zmm14, 3",          // L5     = [128*a7..128*a11, a0..a2]
            "valignq zmm28, zmm16, zmm13, 6",          // R5     = 2*[a6..a11, _, _]

            // Dual accumulators: Even = (zmm0/1 + zmm4/5), Odd = (zmm2/3 + zmm6/7)
            "vpxorq zmm0, zmm0, zmm0",
            "vpxorq zmm1, zmm1, zmm1",
            "vpxorq zmm2, zmm2, zmm2",
            "vpxorq zmm3, zmm3, zmm3",
            "vpxorq zmm4, zmm4, zmm4",
            "vpxorq zmm5, zmm5, zmm5",
            "vpxorq zmm6, zmm6, zmm6",
            "vpxorq zmm7, zmm7, zmm7",

            // Interleaved independent chains (depth <= 4)
            "vpmadd52luq zmm0, zmm10, zmm10",          // Even A: a[m]^2
            "vpmadd52huq zmm1, zmm10, zmm10",
            "vpmadd52luq zmm4, zmm18, zmm17",          // Even B: 128*a[m+6]^2
            "vpmadd52huq zmm5, zmm18, zmm17",
            "vpmadd52luq zmm2, zmm10, zmm19",          // Odd  A: L0*R0
            "vpmadd52huq zmm3, zmm10, zmm19",
            "vpmadd52luq zmm6, zmm20, zmm21",          // Odd  B: L1*R1
            "vpmadd52huq zmm7, zmm20, zmm21",

            "vpmadd52luq zmm0, zmm20, zmm19",          // Even A: L1*R0
            "vpmadd52huq zmm1, zmm20, zmm19",
            "vpmadd52luq zmm4, zmm22, zmm21",          // Even B: L2*R1
            "vpmadd52huq zmm5, zmm22, zmm21",
            "vpmadd52luq zmm2, zmm22, zmm23",          // Odd  A: L2*R2
            "vpmadd52huq zmm3, zmm22, zmm23",
            "vpmadd52luq zmm6, zmm24, zmm15",          // Odd  B: L3*R3
            "vpmadd52huq zmm7, zmm24, zmm15",

            "vpmadd52luq zmm0, zmm24, zmm23",          // Even A: L3*R2
            "vpmadd52huq zmm1, zmm24, zmm23",
            "vpmadd52luq zmm4, zmm25, zmm15",          // Even B: L4*R3
            "vpmadd52huq zmm5, zmm25, zmm15",
            "vpmadd52luq zmm2, zmm25, zmm26",          // Odd  A: L4*R4
            "vpmadd52huq zmm3, zmm25, zmm26",
            "vpmadd52luq zmm6, zmm27, zmm28",          // Odd  B: L5*R5
            "vpmadd52huq zmm7, zmm27, zmm28",

            "vpmadd52luq zmm0, zmm27, zmm26",          // Even A: L5*R4
            "vpmadd52huq zmm1, zmm27, zmm26",

            // Merge dual accumulators
            "vpaddq zmm0, zmm0, zmm4",                 // lo_e
            "vpaddq zmm1, zmm1, zmm5",                 // hi_e
            "vpaddq zmm2, zmm2, zmm6",                 // lo_o
            "vpaddq zmm3, zmm3, zmm7",                 // hi_o

            // ---- Vector Carry Pass 1 ----
            "vpbroadcastq zmm30, {m44}",
            "vmovdqa64 zmm29, zmmword ptr [{eo_wrap}]",

            "vpsrlq zmm4, zmm0, 44",
            "vpsllq zmm1, zmm1, 8",
            "vpaddq zmm4, zmm4, zmm1",                 // e_c
            "vpandq zmm0, zmm0, zmm30",                // e_l

            "vpsrlq zmm5, zmm2, 44",
            "vpsllq zmm3, zmm3, 8",
            "vpaddq zmm5, zmm5, zmm3",                 // o_c
            "vpandq zmm2, zmm2, zmm30",                // o_l

            // o_sum = o_l + e_c ; e_sum = e_l + [o_c[5]<<7, o_c[0..4]]
            "vpaddq zmm2, zmm2, zmm4",
            "vpsllq zmm6, zmm5, 7",
            "vpermt2q zmm6, zmm29, zmm5",
            "vpaddq zmm0, zmm0, zmm6",

            // ---- Vector Carry Pass 2 ----
            "vpsrlq zmm4, zmm0, 44",                   // e_c2
            "vpandq zmm0, zmm0, zmm30",                // e_l2
            "vpsrlq zmm5, zmm2, 44",                   // o_c2
            "vpandq zmm2, zmm2, zmm30",                // o_l2

            "vpaddq zmm2, zmm2, zmm4",                 // o_fin
            "vpsllq zmm6, zmm5, 7",
            "vpermt2q zmm6, zmm29, zmm5",
            "vpaddq zmm0, zmm0, zmm6",                 // e_fin

            // Interleave even (zmm0) and odd (zmm2) -> [c0..c7], [c8..c11]
            "vmovdqa64 zmm4, zmmword ptr [{eo_lo}]",
            "vmovdqa64 zmm5, zmmword ptr [{eo_hi}]",
            "vpermi2q zmm4, zmm0, zmm2",
            "vpermi2q zmm5, zmm0, zmm2",

            "vmovdqa64 zmmword ptr [rdi], zmm4",
            "vmovdqa64 ymmword ptr [rdi + 64], ymm5",

            m44 = in(reg) M44,
            eo_wrap = in(reg) eo_wrap_ptr,
            eo_lo = in(reg) eo_lo_ptr,
            eo_hi = in(reg) eo_hi_ptr,
            in("rdi") out.as_mut_ptr(),
            in("rsi") a.0.as_ptr(),
            out("zmm0") _, out("zmm1") _, out("zmm2") _, out("zmm3") _,
            out("zmm4") _, out("zmm5") _, out("zmm6") _, out("zmm7") _,
            out("zmm10") _, out("zmm11") _, out("zmm12") _, out("zmm13") _,
            out("zmm14") _, out("zmm15") _, out("zmm16") _, out("zmm17") _,
            out("zmm18") _, out("zmm19") _, out("zmm20") _, out("zmm21") _,
            out("zmm22") _, out("zmm23") _, out("zmm24") _, out("zmm25") _,
            out("zmm26") _, out("zmm27") _, out("zmm28") _, out("zmm29") _,
            out("zmm30") _,
            options(nostack),
        );
    }
}

#[inline(always)]
unsafe fn mul44(a: &Fe44, b: &Fe44) -> Fe44 {
    let mut out = MaybeUninit::<Fe44>::uninit();
    unsafe {
        mul_44_uninit(&mut out, a, b);
        out.assume_init()
    }
}

#[inline(always)]
unsafe fn sqr44(a: &Fe44) -> Fe44 {
    let mut out = MaybeUninit::<Fe44>::uninit();
    unsafe {
        sqr_44_uninit(&mut out, a);
        out.assume_init()
    }
}

/// Register-resident `n`-step squaring in `12×44` AVX-512 IFMA (26-IFMA Even/Odd).
/// Zero memory traffic inside the `n`-iteration loop.
#[inline(never)]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn sqr_n_44_ifma(a: &mut Fe44, n: usize) {
    if n == 0 {
        return;
    }
    let eo_wrap_ptr = (&EO_WRAP_IDX as *const WrapIdx).cast::<u8>();
    let eo_lo_ptr = (&EO_LO_IDX as *const WrapIdx).cast::<u8>();
    let eo_hi_ptr = (&EO_HI_IDX as *const WrapIdx).cast::<u8>();
    unsafe {
        asm!(
            "vmovdqa64 zmm0, zmmword ptr [rdi]",       // a_lo  = [a0..a7]
            "vmovdqa64 ymm1, ymmword ptr [rdi + 64]",  // a_hi8 = [a8..a11, 0..0]
            "vpbroadcastq zmm27, {m44}",
            "vmovdqa64 zmm28, zmmword ptr [{eo_wrap}]",
            "vmovdqa64 zmm29, zmmword ptr [{eo_lo}]",
            "vmovdqa64 zmm30, zmmword ptr [{eo_hi}]",
            ".p2align 5",
            "2:",
            "valignq zmm4, zmm1, zmm0, 4",             // va_hi   = [a4..a11]
            "vpsllq zmm5, zmm4, 7",                    // w_hi    = 128*[a4..a11]
            "vpaddq zmm6, zmm0, zmm0",                 // two_lo  = 2*[a0..a7]
            "vpaddq zmm7, zmm4, zmm4",                 // two_hi  = 2*[a4..a11] (= R3)
            "vpaddq ymm8, ymm1, ymm1",                 // two_hi8 = 2*[a8..a11, 0..0]

            "valignq zmm17, zmm4, zmm4, 2",            // D_hi
            "valignq zmm18, zmm5, zmm5, 2",            // w_D_hi
            "valignq zmm19, zmm8, zmm6, 1",            // R0
            "valignq zmm20, zmm0, zmm5, 7",            // L1
            "valignq zmm21, zmm8, zmm6, 2",            // R1
            "valignq zmm22, zmm0, zmm5, 6",            // L2
            "valignq zmm23, zmm8, zmm6, 3",            // R2
            "valignq zmm24, zmm0, zmm5, 5",            // L3
            "valignq zmm25, zmm0, zmm5, 4",            // L4
            "valignq zmm26, zmm8, zmm6, 5",            // R4

            "vpxorq zmm9,  zmm9,  zmm9",
            "vpxorq zmm10, zmm10, zmm10",
            "vpxorq zmm11, zmm11, zmm11",
            "vpxorq zmm12, zmm12, zmm12",
            "vpxorq zmm13, zmm13, zmm13",
            "vpxorq zmm14, zmm14, zmm14",
            "vpxorq zmm15, zmm15, zmm15",
            "vpxorq zmm16, zmm16, zmm16",

            "vpmadd52luq zmm9,  zmm0,  zmm0",          // Even A: a[m]^2
            "vpmadd52huq zmm10, zmm0,  zmm0",
            "vpmadd52luq zmm13, zmm18, zmm17",         // Even B: 128*a[m+6]^2
            "vpmadd52huq zmm14, zmm18, zmm17",
            "vpmadd52luq zmm11, zmm0,  zmm19",         // Odd  A: L0*R0
            "vpmadd52huq zmm12, zmm0,  zmm19",
            "vpmadd52luq zmm15, zmm20, zmm21",         // Odd  B: L1*R1
            "vpmadd52huq zmm16, zmm20, zmm21",

            "valignq zmm17, zmm0, zmm5, 3",            // L5
            "valignq zmm18, zmm8, zmm6, 6",            // R5

            "vpmadd52luq zmm9,  zmm20, zmm19",         // Even A: L1*R0
            "vpmadd52huq zmm10, zmm20, zmm19",
            "vpmadd52luq zmm13, zmm22, zmm21",         // Even B: L2*R1
            "vpmadd52huq zmm14, zmm22, zmm21",
            "vpmadd52luq zmm11, zmm22, zmm23",         // Odd  A: L2*R2
            "vpmadd52huq zmm12, zmm22, zmm23",
            "vpmadd52luq zmm15, zmm24, zmm7",          // Odd  B: L3*R3
            "vpmadd52huq zmm16, zmm24, zmm7",

            "vpmadd52luq zmm9,  zmm24, zmm23",         // Even A: L3*R2
            "vpmadd52huq zmm10, zmm24, zmm23",
            "vpmadd52luq zmm13, zmm25, zmm7",          // Even B: L4*R3
            "vpmadd52huq zmm14, zmm25, zmm7",
            "vpmadd52luq zmm11, zmm25, zmm26",         // Odd  A: L4*R4
            "vpmadd52huq zmm12, zmm25, zmm26",
            "vpmadd52luq zmm15, zmm17, zmm18",         // Odd  B: L5*R5
            "vpmadd52huq zmm16, zmm17, zmm18",

            "vpmadd52luq zmm9,  zmm17, zmm26",         // Even A: L5*R4
            "vpmadd52huq zmm10, zmm17, zmm26",

            "vpaddq zmm9,  zmm9,  zmm13",              // lo_e
            "vpaddq zmm10, zmm10, zmm14",              // hi_e
            "vpaddq zmm11, zmm11, zmm15",              // lo_o
            "vpaddq zmm12, zmm12, zmm16",              // hi_o

            // Carry Pass 1
            "vpsrlq zmm13, zmm9,  44",
            "vpsllq zmm10, zmm10, 8",
            "vpaddq zmm13, zmm13, zmm10",              // e_c
            "vpandq zmm9,  zmm9,  zmm27",              // e_l

            "vpsrlq zmm14, zmm11, 44",
            "vpsllq zmm12, zmm12, 8",
            "vpaddq zmm14, zmm14, zmm12",              // o_c
            "vpandq zmm11, zmm11, zmm27",              // o_l

            "vpaddq zmm11, zmm11, zmm13",              // o_sum
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",              // e_sum

            // Carry Pass 2
            "vpsrlq zmm13, zmm9,  44",
            "vpandq zmm9,  zmm9,  zmm27",
            "vpsrlq zmm14, zmm11, 44",
            "vpandq zmm11, zmm11, zmm27",

            "vpaddq zmm11, zmm11, zmm13",              // o_fin
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",              // e_fin

            // Interleave directly into next iteration state (zmm0, zmm1)
            "vmovdqa64 zmm0, zmm29",
            "vmovdqa64 zmm1, zmm30",
            "vpermi2q zmm0, zmm9, zmm11",
            "vpermi2q zmm1, zmm9, zmm11",

            "dec {cnt}",
            "jnz 2b",

            "vmovdqa64 zmmword ptr [rdi], zmm0",
            "vmovdqa64 ymmword ptr [rdi + 64], ymm1",

            m44 = in(reg) M44,
            eo_wrap = in(reg) eo_wrap_ptr,
            eo_lo = in(reg) eo_lo_ptr,
            eo_hi = in(reg) eo_hi_ptr,
            cnt = inout(reg) n => _,
            in("rdi") a.0.as_mut_ptr(),
            out("zmm0") _, out("zmm1") _,
            out("zmm4") _, out("zmm5") _, out("zmm6") _, out("zmm7") _,
            out("zmm8") _, out("zmm9") _, out("zmm10") _, out("zmm11") _,
            out("zmm12") _, out("zmm13") _, out("zmm14") _, out("zmm15") _,
            out("zmm16") _, out("zmm17") _, out("zmm18") _, out("zmm19") _,
            out("zmm20") _, out("zmm21") _, out("zmm22") _, out("zmm23") _,
            out("zmm24") _, out("zmm25") _, out("zmm26") _, out("zmm27") _,
            out("zmm28") _, out("zmm29") _, out("zmm30") _,
            options(nostack),
        );
    }
}

/// 2-way register-resident `n`-step squaring in `12×44` AVX-512 IFMA:
/// computes `a = a^(2^n)` AND `b = b^(2^n)` simultaneously in one loop so the
/// two independent dependency chains overlap across Zen 5's 2 IFMA pipes + ROB.
#[inline(never)]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn sqr_n_2x_44_ifma(a: &mut Fe44, b: &mut Fe44, n: usize) {
    if n == 0 {
        return;
    }
    let eo_wrap_ptr = (&EO_WRAP_IDX as *const WrapIdx).cast::<u8>();
    let eo_lo_ptr = (&EO_LO_IDX as *const WrapIdx).cast::<u8>();
    let eo_hi_ptr = (&EO_HI_IDX as *const WrapIdx).cast::<u8>();
    unsafe {
        asm!(
            "vmovdqa64 zmm0, zmmword ptr [rdi]",       // A_lo
            "vmovdqa64 ymm1, ymmword ptr [rdi + 64]",  // A_hi8
            "vmovdqa64 zmm2, zmmword ptr [rsi]",       // B_lo
            "vmovdqa64 ymm3, ymmword ptr [rsi + 64]",  // B_hi8
            "vpbroadcastq zmm27, {m44}",
            "vmovdqa64 zmm28, zmmword ptr [{eo_wrap}]",
            "vmovdqa64 zmm29, zmmword ptr [{eo_lo}]",
            "vmovdqa64 zmm30, zmmword ptr [{eo_hi}]",
            ".p2align 5",
            "2:",
            // ---- Chain A step (zmm0, ymm1) ----
            "valignq zmm4, zmm1, zmm0, 4",
            "vpsllq zmm5, zmm4, 7",
            "vpaddq zmm6, zmm0, zmm0",
            "vpaddq zmm7, zmm4, zmm4",
            "vpaddq ymm8, ymm1, ymm1",

            "valignq zmm17, zmm4, zmm4, 2",
            "valignq zmm18, zmm5, zmm5, 2",
            "valignq zmm19, zmm8, zmm6, 1",
            "valignq zmm20, zmm0, zmm5, 7",
            "valignq zmm21, zmm8, zmm6, 2",
            "valignq zmm22, zmm0, zmm5, 6",
            "valignq zmm23, zmm8, zmm6, 3",
            "valignq zmm24, zmm0, zmm5, 5",
            "valignq zmm25, zmm0, zmm5, 4",
            "valignq zmm26, zmm8, zmm6, 5",

            "vpxorq zmm9,  zmm9,  zmm9",
            "vpxorq zmm10, zmm10, zmm10",
            "vpxorq zmm11, zmm11, zmm11",
            "vpxorq zmm12, zmm12, zmm12",
            "vpxorq zmm13, zmm13, zmm13",
            "vpxorq zmm14, zmm14, zmm14",
            "vpxorq zmm15, zmm15, zmm15",
            "vpxorq zmm16, zmm16, zmm16",

            "vpmadd52luq zmm9,  zmm0,  zmm0",
            "vpmadd52huq zmm10, zmm0,  zmm0",
            "vpmadd52luq zmm13, zmm18, zmm17",
            "vpmadd52huq zmm14, zmm18, zmm17",
            "vpmadd52luq zmm11, zmm0,  zmm19",
            "vpmadd52huq zmm12, zmm0,  zmm19",
            "vpmadd52luq zmm15, zmm20, zmm21",
            "vpmadd52huq zmm16, zmm20, zmm21",

            "valignq zmm17, zmm0, zmm5, 3",
            "valignq zmm18, zmm8, zmm6, 6",

            "vpmadd52luq zmm9,  zmm20, zmm19",
            "vpmadd52huq zmm10, zmm20, zmm19",
            "vpmadd52luq zmm13, zmm22, zmm21",
            "vpmadd52huq zmm14, zmm22, zmm21",
            "vpmadd52luq zmm11, zmm22, zmm23",
            "vpmadd52huq zmm12, zmm22, zmm23",
            "vpmadd52luq zmm15, zmm24, zmm7",
            "vpmadd52huq zmm16, zmm24, zmm7",

            "vpmadd52luq zmm9,  zmm24, zmm23",
            "vpmadd52huq zmm10, zmm24, zmm23",
            "vpmadd52luq zmm13, zmm25, zmm7",
            "vpmadd52huq zmm14, zmm25, zmm7",
            "vpmadd52luq zmm11, zmm25, zmm26",
            "vpmadd52huq zmm12, zmm25, zmm26",
            "vpmadd52luq zmm15, zmm17, zmm18",
            "vpmadd52huq zmm16, zmm17, zmm18",

            "vpmadd52luq zmm9,  zmm17, zmm26",
            "vpmadd52huq zmm10, zmm17, zmm26",

            "vpaddq zmm9,  zmm9,  zmm13",
            "vpaddq zmm10, zmm10, zmm14",
            "vpaddq zmm11, zmm11, zmm15",
            "vpaddq zmm12, zmm12, zmm16",

            "vpsrlq zmm13, zmm9,  44",
            "vpsllq zmm10, zmm10, 8",
            "vpaddq zmm13, zmm13, zmm10",
            "vpandq zmm9,  zmm9,  zmm27",
            "vpsrlq zmm14, zmm11, 44",
            "vpsllq zmm12, zmm12, 8",
            "vpaddq zmm14, zmm14, zmm12",
            "vpandq zmm11, zmm11, zmm27",
            "vpaddq zmm11, zmm11, zmm13",
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",

            "vpsrlq zmm13, zmm9,  44",
            "vpandq zmm9,  zmm9,  zmm27",
            "vpsrlq zmm14, zmm11, 44",
            "vpandq zmm11, zmm11, zmm27",
            "vpaddq zmm11, zmm11, zmm13",
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",

            "vmovdqa64 zmm0, zmm29",
            "vmovdqa64 zmm1, zmm30",
            "vpermi2q zmm0, zmm9, zmm11",
            "vpermi2q zmm1, zmm9, zmm11",

            // ---- Chain B step (zmm2, ymm3) — independent of Chain A! ----
            "valignq zmm4, zmm3, zmm2, 4",
            "vpsllq zmm5, zmm4, 7",
            "vpaddq zmm6, zmm2, zmm2",
            "vpaddq zmm7, zmm4, zmm4",
            "vpaddq ymm8, ymm3, ymm3",

            "valignq zmm17, zmm4, zmm4, 2",
            "valignq zmm18, zmm5, zmm5, 2",
            "valignq zmm19, zmm8, zmm6, 1",
            "valignq zmm20, zmm2, zmm5, 7",
            "valignq zmm21, zmm8, zmm6, 2",
            "valignq zmm22, zmm2, zmm5, 6",
            "valignq zmm23, zmm8, zmm6, 3",
            "valignq zmm24, zmm2, zmm5, 5",
            "valignq zmm25, zmm2, zmm5, 4",
            "valignq zmm26, zmm8, zmm6, 5",

            "vpxorq zmm9,  zmm9,  zmm9",
            "vpxorq zmm10, zmm10, zmm10",
            "vpxorq zmm11, zmm11, zmm11",
            "vpxorq zmm12, zmm12, zmm12",
            "vpxorq zmm13, zmm13, zmm13",
            "vpxorq zmm14, zmm14, zmm14",
            "vpxorq zmm15, zmm15, zmm15",
            "vpxorq zmm16, zmm16, zmm16",

            "vpmadd52luq zmm9,  zmm2,  zmm2",
            "vpmadd52huq zmm10, zmm2,  zmm2",
            "vpmadd52luq zmm13, zmm18, zmm17",
            "vpmadd52huq zmm14, zmm18, zmm17",
            "vpmadd52luq zmm11, zmm2,  zmm19",
            "vpmadd52huq zmm12, zmm2,  zmm19",
            "vpmadd52luq zmm15, zmm20, zmm21",
            "vpmadd52huq zmm16, zmm20, zmm21",

            "valignq zmm17, zmm2, zmm5, 3",
            "valignq zmm18, zmm8, zmm6, 6",

            "vpmadd52luq zmm9,  zmm20, zmm19",
            "vpmadd52huq zmm10, zmm20, zmm19",
            "vpmadd52luq zmm13, zmm22, zmm21",
            "vpmadd52huq zmm14, zmm22, zmm21",
            "vpmadd52luq zmm11, zmm22, zmm23",
            "vpmadd52huq zmm12, zmm22, zmm23",
            "vpmadd52luq zmm15, zmm24, zmm7",
            "vpmadd52huq zmm16, zmm24, zmm7",

            "vpmadd52luq zmm9,  zmm24, zmm23",
            "vpmadd52huq zmm10, zmm24, zmm23",
            "vpmadd52luq zmm13, zmm25, zmm7",
            "vpmadd52huq zmm14, zmm25, zmm7",
            "vpmadd52luq zmm11, zmm25, zmm26",
            "vpmadd52huq zmm12, zmm25, zmm26",
            "vpmadd52luq zmm15, zmm17, zmm18",
            "vpmadd52huq zmm16, zmm17, zmm18",

            "vpmadd52luq zmm9,  zmm17, zmm26",
            "vpmadd52huq zmm10, zmm17, zmm26",

            "vpaddq zmm9,  zmm9,  zmm13",
            "vpaddq zmm10, zmm10, zmm14",
            "vpaddq zmm11, zmm11, zmm15",
            "vpaddq zmm12, zmm12, zmm16",

            "vpsrlq zmm13, zmm9,  44",
            "vpsllq zmm10, zmm10, 8",
            "vpaddq zmm13, zmm13, zmm10",
            "vpandq zmm9,  zmm9,  zmm27",
            "vpsrlq zmm14, zmm11, 44",
            "vpsllq zmm12, zmm12, 8",
            "vpaddq zmm14, zmm14, zmm12",
            "vpandq zmm11, zmm11, zmm27",
            "vpaddq zmm11, zmm11, zmm13",
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",

            "vpsrlq zmm13, zmm9,  44",
            "vpandq zmm9,  zmm9,  zmm27",
            "vpsrlq zmm14, zmm11, 44",
            "vpandq zmm11, zmm11, zmm27",
            "vpaddq zmm11, zmm11, zmm13",
            "vpsllq zmm15, zmm14, 7",
            "vpermt2q zmm15, zmm28, zmm14",
            "vpaddq zmm9,  zmm9,  zmm15",

            "vmovdqa64 zmm2, zmm29",
            "vmovdqa64 zmm3, zmm30",
            "vpermi2q zmm2, zmm9, zmm11",
            "vpermi2q zmm3, zmm9, zmm11",

            "dec {cnt}",
            "jnz 2b",

            "vmovdqa64 zmmword ptr [rdi], zmm0",
            "vmovdqa64 ymmword ptr [rdi + 64], ymm1",
            "vmovdqa64 zmmword ptr [rsi], zmm2",
            "vmovdqa64 ymmword ptr [rsi + 64], ymm3",

            m44 = in(reg) M44,
            eo_wrap = in(reg) eo_wrap_ptr,
            eo_lo = in(reg) eo_lo_ptr,
            eo_hi = in(reg) eo_hi_ptr,
            cnt = inout(reg) n => _,
            in("rdi") a.0.as_mut_ptr(),
            in("rsi") b.0.as_mut_ptr(),
            out("zmm0") _, out("zmm1") _, out("zmm2") _, out("zmm3") _,
            out("zmm4") _, out("zmm5") _, out("zmm6") _, out("zmm7") _,
            out("zmm8") _, out("zmm9") _, out("zmm10") _, out("zmm11") _,
            out("zmm12") _, out("zmm13") _, out("zmm14") _, out("zmm15") _,
            out("zmm16") _, out("zmm17") _, out("zmm18") _, out("zmm19") _,
            out("zmm20") _, out("zmm21") _, out("zmm22") _, out("zmm23") _,
            out("zmm24") _, out("zmm25") _, out("zmm26") _, out("zmm27") _,
            out("zmm28") _, out("zmm29") _, out("zmm30") _,
            options(nostack),
        );
    }
}

/// Safe wrapper: `a^(2^n)` via 26-IFMA Even/Odd loop when AVX-512 IFMA is present.
#[inline]
pub(crate) fn try_sqr_n_ifma(a: &FieldElement, n: usize) -> Option<FieldElement> {
    if n < 16 || !crate::field_x86_64::has_avx512_ifma() {
        return None;
    }
    let mut x = Fe44::from_fe(a);
    // SAFETY: `has_avx512_ifma()` verified `avx512f + avx512vl + avx512ifma`.
    unsafe { sqr_n_44_ifma(&mut x, n) };
    Some(x.to_fe())
}

/// Safe wrapper: simultaneous `(a^(2^n), b^(2^n))` via 2-way interleaved 26-IFMA Even/Odd loop.
#[inline]
pub(crate) fn try_sqr_n_2x_ifma(
    a: &FieldElement,
    b: &FieldElement,
    n: usize,
) -> Option<(FieldElement, FieldElement)> {
    if n < 16 || !crate::field_x86_64::has_avx512_ifma() {
        return None;
    }
    let mut x = Fe44::from_fe(a);
    let mut y = Fe44::from_fe(b);
    // SAFETY: `has_avx512_ifma()` verified `avx512f + avx512vl + avx512ifma`.
    unsafe { sqr_n_2x_44_ifma(&mut x, &mut y, n) };
    Some((x.to_fe(), y.to_fe()))
}

/// Direct AVX-512 single-pass carry reduction on `(lo: [0..7], hi: [8..11])` (< 2^52) -> every limb `< 2^45`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn store_carry44(lo: core::arch::x86_64::__m512i, hi: core::arch::x86_64::__m256i) -> Fe44 {
    use core::arch::x86_64::*;
    let m44_512 = _mm512_set1_epi64(M44 as i64);
    let m44_256 = _mm512_castsi512_si256(m44_512);
    let c_lo = _mm512_srli_epi64::<44>(lo);
    let l_lo = _mm512_and_si512(lo, m44_512);
    let c_hi = _mm256_srli_epi64::<44>(hi);
    let l_hi = _mm256_and_si256(hi, m44_256);

    let c_hi_512 = _mm512_castsi256_si512(c_hi);
    let hi_add = _mm512_castsi512_si256(_mm512_alignr_epi64::<7>(c_hi_512, c_lo));
    let out_hi = _mm256_add_epi64(l_hi, hi_add);

    let c_hi_shl7 = _mm512_castsi256_si512(_mm256_slli_epi64::<7>(c_hi));
    let wrap_idx = unsafe { _mm512_load_si512(CARRY_WRAP_IDX.0.as_ptr().cast()) };
    let lo_add = _mm512_permutex2var_epi64(c_hi_shl7, wrap_idx, c_lo);
    let out_lo = _mm512_add_epi64(l_lo, lo_add);

    let mut out = MaybeUninit::<Fe44>::uninit();
    let ptr = out.as_mut_ptr().cast::<u64>();
    unsafe {
        _mm512_store_si512(ptr.cast(), out_lo);
        _mm256_store_si256(ptr.add(8).cast(), out_hi);
        out.assume_init()
    }
}

#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn load44(a: &Fe44) -> (core::arch::x86_64::__m512i, core::arch::x86_64::__m256i) {
    use core::arch::x86_64::*;
    let p = a.0.as_ptr();
    unsafe {
        (
            _mm512_load_si512(p.cast()),
            _mm256_load_si256(p.add(8).cast()),
        )
    }
}

#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn add44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        store_carry44(_mm512_add_epi64(al, bl), _mm256_add_epi64(ah, bh))
    }
}

/// `a - b (mod p)` using `Q_4 = 512*p`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn sub44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let ql = _mm512_load_si512(Q4_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q4 as i64);
        store_carry44(
            _mm512_sub_epi64(_mm512_add_epi64(al, ql), bl),
            _mm256_sub_epi64(_mm256_add_epi64(ah, qh), bh),
        )
    }
}

/// `-a (mod p)` using `Q_4 = 512*p`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn neg44(a: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let ql = _mm512_load_si512(Q4_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q4 as i64);
        store_carry44(_mm512_sub_epi64(ql, al), _mm256_sub_epi64(qh, ah))
    }
}

/// `a << sh (mod p)` for `sh <= 3`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn shl44(a: &Fe44, sh: u32) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let cnt = _mm_cvtsi32_si128(sh as i32);
        store_carry44(_mm512_sll_epi64(al, cnt), _mm256_sll_epi64(ah, cnt))
    }
}

/// `3 * a (mod p)`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn mul3_44(a: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        store_carry44(
            _mm512_add_epi64(_mm512_slli_epi64::<1>(al), al),
            _mm256_add_epi64(_mm256_slli_epi64::<1>(ah), ah),
        )
    }
}

/// `a - (b << sh) (mod p)` for `sh <= 3` using `Q_16 = 2048*p`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn sub_shl44(a: &Fe44, b: &Fe44, sh: u32) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let ql = _mm512_load_si512(Q16_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q16 as i64);
        let cnt = _mm_cvtsi32_si128(sh as i32);
        store_carry44(
            _mm512_sub_epi64(_mm512_add_epi64(al, ql), _mm512_sll_epi64(bl, cnt)),
            _mm256_sub_epi64(_mm256_add_epi64(ah, qh), _mm256_sll_epi64(bh, cnt)),
        )
    }
}

/// `a - b - (c << sh) (mod p)` for `sh <= 3` using `Q_32 = 4096*p`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn sub_two_shl44(a: &Fe44, b: &Fe44, c: &Fe44, sh: u32) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let (cl, ch) = load44(c);
        let ql = _mm512_load_si512(Q32_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q32 as i64);
        let cnt = _mm_cvtsi32_si128(sh as i32);
        store_carry44(
            _mm512_sub_epi64(
                _mm512_sub_epi64(_mm512_add_epi64(al, ql), bl),
                _mm512_sll_epi64(cl, cnt),
            ),
            _mm256_sub_epi64(
                _mm256_sub_epi64(_mm256_add_epi64(ah, qh), bh),
                _mm256_sll_epi64(ch, cnt),
            ),
        )
    }
}

/// Store raw `(lo, hi)` without carry (valid as operand `b < 2^48` of `mul_44_uninit`).
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn store_raw44(lo: core::arch::x86_64::__m512i, hi: core::arch::x86_64::__m256i) -> Fe44 {
    use core::arch::x86_64::*;
    let mut out = MaybeUninit::<Fe44>::uninit();
    let ptr = out.as_mut_ptr().cast::<u64>();
    unsafe {
        _mm512_store_si512(ptr.cast(), lo);
        _mm256_store_si256(ptr.add(8).cast(), hi);
        out.assume_init()
    }
}

/// Raw `a << 2` without carry -> `< 2^47` (valid as operand `b` of `mul_44`).
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn shl2_raw44(a: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        store_raw44(_mm512_slli_epi64::<2>(al), _mm256_slli_epi64::<2>(ah))
    }
}

/// Raw `3 * (a + b)` without carry -> `< 6 * 2^45 < 2^48` (valid as operand `b` of `mul_44`).
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn mul3_add_raw44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let sl = _mm512_add_epi64(al, bl);
        let sh = _mm256_add_epi64(ah, bh);
        store_raw44(
            _mm512_add_epi64(_mm512_slli_epi64::<1>(sl), sl),
            _mm256_add_epi64(_mm256_slli_epi64::<1>(sh), sh),
        )
    }
}

/// `(a << 2) - b (mod p)` in a single carry pass using `Q4`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn shl2_sub44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let ql = _mm512_load_si512(Q4_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q4 as i64);
        store_carry44(
            _mm512_sub_epi64(_mm512_add_epi64(_mm512_slli_epi64::<2>(al), ql), bl),
            _mm256_sub_epi64(_mm256_add_epi64(_mm256_slli_epi64::<2>(ah), qh), bh),
        )
    }
}

/// `2 * (a - b) (mod p)` in a single carry pass.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn sub_shl1_44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let ql = _mm512_load_si512(Q4_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q4 as i64);
        let dl = _mm512_sub_epi64(_mm512_add_epi64(al, ql), bl);
        let dh = _mm256_sub_epi64(_mm256_add_epi64(ah, qh), bh);
        store_carry44(_mm512_slli_epi64::<1>(dl), _mm256_slli_epi64::<1>(dh))
    }
}

/// `2 * (-a - b) (mod p)` in a single carry pass using `Q16`.
#[inline]
#[target_feature(enable = "avx512f,avx512vl")]
unsafe fn neg_add_shl1_44(a: &Fe44, b: &Fe44) -> Fe44 {
    use core::arch::x86_64::*;
    unsafe {
        let (al, ah) = load44(a);
        let (bl, bh) = load44(b);
        let ql = _mm512_load_si512(Q16_LO.0.as_ptr().cast());
        let qh = _mm256_set1_epi64x(Q16 as i64);
        let dl = _mm512_sub_epi64(_mm512_sub_epi64(ql, al), bl);
        let dh = _mm256_sub_epi64(_mm256_sub_epi64(qh, ah), bh);
        store_carry44(_mm512_slli_epi64::<1>(dl), _mm256_slli_epi64::<1>(dh))
    }
}

// ---------------------------------------------------------------------------
// Native 12×44 group ops (`Affine44`, `Jacobian44`) & Co-Z odd multiples
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Affine44 {
    x: Fe44,
    y: Fe44,
}

#[derive(Clone, Copy)]
struct Jacobian44 {
    x: Fe44,
    y: Fe44,
    z: Fe44,
    infinity: bool,
}

impl Jacobian44 {
    const INFINITY: Self = Self {
        x: FE44_ONE,
        y: FE44_ONE,
        z: FE44_ZERO,
        infinity: true,
    };

    #[inline(always)]
    fn from_affine(p: &Affine44) -> Self {
        Self {
            x: p.x,
            y: p.y,
            z: FE44_ONE,
            infinity: false,
        }
    }

    /// `3M + 4S` Jacobian doubling for `a = -3` (`P-521`), native `12×44` IFMA:
    /// uses raw `3*(X+delta)` directly into `mul44` and fused `(4*beta - x3)`.
    #[inline(never)]
    #[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
    unsafe fn double_assign(&mut self) {
        if self.infinity {
            return;
        }
        unsafe {
            // Wave 1 (3 independent squarings: delta, gamma, (y+z)^2)
            let delta = sqr44(&self.z);
            let gamma = sqr44(&self.y);
            let y_plus_z = add44(&self.y, &self.z);
            let yz2 = sqr44(&y_plus_z);

            // Wave 2 (3 independent ops: beta, alpha, gamma2)
            let beta = mul44(&self.x, &gamma);
            let x_minus_delta = sub44(&self.x, &delta);
            let three_x_plus_delta = mul3_add_raw44(&self.x, &delta);
            let alpha = mul44(&x_minus_delta, &three_x_plus_delta);
            let gamma2 = sqr44(&gamma);

            // Wave 3
            let alpha2 = sqr44(&alpha);
            let x3 = sub_shl44(&alpha2, &beta, 3); // alpha^2 - 8*beta
            let z3 = sub_two_shl44(&yz2, &gamma, &delta, 0); // (y+z)^2 - gamma - delta

            let fb_minus_x3 = shl2_sub44(&beta, &x3); // 4*beta - x3
            let y_term = mul44(&alpha, &fb_minus_x3);
            let y3 = sub_shl44(&y_term, &gamma2, 3); // alpha*(4*beta - x3) - 8*gamma^2

            self.x = x3;
            self.y = y3;
            self.z = z3;
        }
    }

    /// `7M + 4S` mixed Jacobian + signed Affine addition, native `12×44` IFMA:
    /// avoids `neg44(q.y)` on hot path and passes raw `4*hh` directly as `b` of `mul44`.
    #[inline(never)]
    #[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
    unsafe fn add_affine_signed(&mut self, q: &Affine44, neg: bool) {
        unsafe {
            if self.infinity {
                self.x = q.x;
                self.y = if neg { neg44(&q.y) } else { q.y };
                self.z = FE44_ONE;
                self.infinity = false;
                return;
            }
            let z1z1 = sqr44(&self.z);
            let u2 = mul44(&q.x, &z1z1);
            let z1_cubed = mul44(&self.z, &z1z1);
            let s2 = mul44(&q.y, &z1_cubed);

            let h = sub44(&u2, &self.x);
            let r = if neg {
                neg_add_shl1_44(&s2, &self.y)
            } else {
                sub_shl1_44(&s2, &self.y)
            };

            if h.is_zero_var() {
                if r.is_zero_var() {
                    self.double_assign();
                } else {
                    *self = Self::INFINITY;
                }
                return;
            }

            let hh = sqr44(&h);
            let i_raw = shl2_raw44(&hh); // < 2^47, valid as b of mul44
            let j = mul44(&h, &i_raw);
            let v = mul44(&self.x, &i_raw);
            let r2 = sqr44(&r);
            let z_plus_h = add44(&self.z, &h);
            let zh2 = sqr44(&z_plus_h);

            let x3 = sub_two_shl44(&r2, &j, &v, 1); // r^2 - j - 2*v
            let z3 = sub_two_shl44(&zh2, &z1z1, &hh, 0); // (z+h)^2 - z1z1 - hh

            let v_minus_x3 = sub44(&v, &x3);
            let rv = mul44(&r, &v_minus_x3);
            let y1j = mul44(&self.y, &j);
            let y3 = sub_shl44(&rv, &y1j, 1); // r*(v - x3) - 2*y1*j

            self.x = x3;
            self.y = y3;
            self.z = z3;
        }
    }

    /// `11M + 5S` Jacobian + Jacobian addition (`self += other`), native `12×44` IFMA.
    #[inline(never)]
    #[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
    unsafe fn add_jacobian_assign(&mut self, other: &Jacobian44) {
        if other.infinity {
            return;
        }
        if self.infinity {
            *self = *other;
            return;
        }
        unsafe {
            let z1z1 = sqr44(&self.z);
            let z2z2 = sqr44(&other.z);
            let u1 = mul44(&self.x, &z2z2);
            let u2 = mul44(&other.x, &z1z1);
            let z2_cubed = mul44(&other.z, &z2z2);
            let s1 = mul44(&self.y, &z2_cubed);
            let z1_cubed = mul44(&self.z, &z1z1);
            let s2 = mul44(&other.y, &z1_cubed);

            let h = sub44(&u2, &u1);
            let r = sub_shl1_44(&s2, &s1);

            if h.is_zero_var() {
                if r.is_zero_var() {
                    self.double_assign();
                } else {
                    *self = Self::INFINITY;
                }
                return;
            }

            let i_val = sqr44(&shl44(&h, 1));
            let j = mul44(&h, &i_val);
            let v = mul44(&u1, &i_val);
            let r2 = sqr44(&r);

            let x3 = sub_two_shl44(&r2, &j, &v, 1);
            let v_minus_x3 = sub44(&v, &x3);
            let rv = mul44(&r, &v_minus_x3);
            let s1j = mul44(&s1, &j);
            let y3 = sub_shl44(&rv, &s1j, 1);

            let z1_plus_z2 = add44(&self.z, &other.z);
            let zz2 = sqr44(&z1_plus_z2);
            let z_mid = sub_two_shl44(&zz2, &z1z1, &z2z2, 0);
            let z3 = mul44(&z_mid, &h);

            self.x = x3;
            self.y = y3;
            self.z = z3;
        }
    }

    #[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
    unsafe fn to_affine(self) -> Option<Affine> {
        if self.infinity || self.z.is_zero_var() {
            return None;
        }
        unsafe {
            let z_inv = self.z.invert_var();
            let z2 = sqr44(&z_inv);
            let z3 = mul44(&z2, &z_inv);
            let x = mul44(&self.x, &z2).to_fe();
            let y = mul44(&self.y, &z3).to_fe();
            Some(Affine { x, y })
        }
    }

    fn to_jacobian(self) -> Jacobian {
        if self.infinity {
            return JAC_INF;
        }
        Jacobian {
            x: self.x.to_fe(),
            y: self.y.to_fe(),
            z: self.z.to_fe(),
            infinity: false,
        }
    }
}

/// Exact Co-Z odd multiples with `dz` backward rescaling (matching `ecmult::build_odd_multiples_slice`).
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn build_and_finish_coz_44(p: &Affine44, out: &mut [Affine44], dz: &mut [Fe44]) -> Fe44 {
    let count = out.len();
    debug_assert!(count >= 2 && dz.len() >= count);
    unsafe {
        // Co-Z DBLU on P (Z = 1): 2M + 4S
        let xx = sqr44(&p.x);
        let yy = sqr44(&p.y);
        let yyyy = sqr44(&yy);
        let x_plus_yy = add44(&p.x, &yy);
        let xyy2 = sqr44(&x_plus_yy);
        let s_half = sub_two_shl44(&xyy2, &xx, &yyyy, 0);
        let s = shl44(&s_half, 1);
        let xx_minus_1 = sub44(&xx, &FE44_ONE);
        let m = mul3_44(&xx_minus_1);
        let m2 = sqr44(&m);
        let x2 = sub_shl44(&m2, &s, 1);
        let s_minus_x2 = sub44(&s, &x2);
        let ms = mul44(&m, &s_minus_x2);
        let y2 = sub_shl44(&ms, &yyyy, 3);
        let x1 = s;
        let y1 = shl44(&yyyy, 3);
        let mut z = shl44(&p.y, 1);

        out[0] = Affine44 { x: x1, y: y1 };
        dz[0] = FE44_ONE;

        // Track current odd multiple A = (2i-1)*P and step B = 2*P, Co-Z at current Z.
        // At i=1: A = P (x1, y1), B = 2P (x2, y2).
        let mut ax = x1;
        let mut ay = y1;
        let mut bx = x2;
        let mut by = y2;

        for i in 1..count {
            let is_last = i + 1 == count;
            // ZADDU(B, A): compute A' = A + B = (2i+1)P and updated B' = 2P with common Z' = Z * (bx - ax).
            let dx = sub44(&ax, &bx);
            let c = sqr44(&dx);
            let w1 = mul44(&ax, &c);
            let w2 = mul44(&bx, &c);
            let dw = sub44(&w1, &w2);
            let dy = sub44(&ay, &by);
            let d = sqr44(&dy);
            let a1 = mul44(&ay, &dw);
            let x3 = sub_two_shl44(&d, &w1, &w2, 0);
            let y3 = sub44(&mul44(&dy, &sub44(&w1, &x3)), &a1);

            out[i] = Affine44 { x: x3, y: y3 };
            dz[i] = dx;
            z = mul44(&z, &dx);

            if !is_last {
                // New B = 2P at Z' = Z * dx has X = w2, Y = by * dx^3 = by * (w1 - w2) / (ax - bx)...
                // WAIT: CHECK SIGN! dx = ax - bx => w1 - w2 = (ax - bx)*dx^2 = dx^3!
                // So by' = by * dx^3 = by * (w1 - w2) = by * dw!!
                // Check: (ax, ay) at Z -> at Z*dx: (ax*dx^2, ay*dx^3) = (w1, ay*dw) = (w1, a1)!
                // And (bx, by) at Z -> at Z*dx: (bx*dx^2, by*dx^3) = (w2, by*dw)!
                // Slope lambda = (ay - by) / (ax - bx) = dy / dx.
                // x3_scaled = Z'^2 * (lambda^2 - (ax + bx)/Z^2) = dy^2 - (ax + bx)*dx^2 = d - w1 - w2!
                // y3_scaled = Z'^3 * (lambda*(ax/Z^2 - x3/Z'^2) - ay/Z^3) = dy*(w1 - x3) - ay*dx^3 = dy*(w1 - x3) - a1!
                // 100% EXACT!!
                bx = w2;
                by = mul44(&by, &dw);
            }
            ax = x3;
            ay = y3;
        }
        z
    }
}

/// Convert Co-Z table `out` + per-step `dz` to affine given `z_inv = 1 / z_final`.
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn finish_coz_44(out: &mut [Affine44], dz: &[Fe44], z_inv: Fe44) {
    let mut zi = z_inv;
    let mut i = out.len();
    unsafe {
        while i > 0 {
            i -= 1;
            let zi2 = sqr44(&zi);
            let zi3 = mul44(&zi2, &zi);
            out[i].x = mul44(&out[i].x, &zi2);
            out[i].y = mul44(&out[i].y, &zi3);
            if i > 0 {
                zi = mul44(&zi, &dz[i]);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Lazy OnceLock split-G tables in native 12×44 (`w_G = 12`, 2 × 1024 pts)
// ---------------------------------------------------------------------------

const SPLIT_G_W_IFMA: usize = 12;
const SPLIT_G_COUNT_IFMA: usize = 1 << (SPLIT_G_W_IFMA - 2); // 1024

struct SplitGenTables44 {
    lo: Box<[Affine44]>,
    hi: Box<[Affine44]>,
}

static SPLIT_GEN_44: OnceLock<SplitGenTables44> = OnceLock::new();

#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn init_split_gen_44() -> SplitGenTables44 {
    let g_aff = crate::group::generator();
    let g44 = Affine44 {
        x: Fe44::from_fe(&g_aff.x),
        y: Fe44::from_fe(&g_aff.y),
    };
    // Compute G_hi = 2^261 * G in Fe44
    let mut j_hi = Jacobian44::from_affine(&g44);
    unsafe {
        for _ in 0..261 {
            j_hi.double_assign();
        }
        let z_hi_inv = j_hi.z.invert_var();
        let z2 = sqr44(&z_hi_inv);
        let z3 = mul44(&z2, &z_hi_inv);
        let g_hi44 = Affine44 {
            x: mul44(&j_hi.x, &z2),
            y: mul44(&j_hi.y, &z3),
        };

        let mut lo = vec![
            Affine44 {
                x: FE44_ZERO,
                y: FE44_ZERO
            };
            SPLIT_G_COUNT_IFMA
        ]
        .into_boxed_slice();
        let mut hi = vec![
            Affine44 {
                x: FE44_ZERO,
                y: FE44_ZERO
            };
            SPLIT_G_COUNT_IFMA
        ]
        .into_boxed_slice();
        let mut dz_lo = vec![FE44_ONE; SPLIT_G_COUNT_IFMA];
        let mut dz_hi = vec![FE44_ONE; SPLIT_G_COUNT_IFMA];

        let z_lo = build_and_finish_coz_44(&g44, &mut lo, &mut dz_lo);
        let z_hi = build_and_finish_coz_44(&g_hi44, &mut hi, &mut dz_hi);

        // Single Montgomery trick inversion for both tables!
        let prod_inv = mul44(&z_lo, &z_hi).invert_var();
        let z_lo_inv = mul44(&prod_inv, &z_hi);
        let z_hi_inv = mul44(&prod_inv, &z_lo);

        finish_coz_44(&mut lo, &dz_lo, z_lo_inv);
        finish_coz_44(&mut hi, &dz_hi, z_hi_inv);

        SplitGenTables44 { lo, hi }
    }
}

#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn split_gen_tables_44() -> &'static SplitGenTables44 {
    SPLIT_GEN_44.get_or_init(|| unsafe { init_split_gen_44() })
}

// ---------------------------------------------------------------------------
// Public verification entry point: `s*G - e*P == R` via Antipa half-GCD in 12×44
// ---------------------------------------------------------------------------

/// Verify `w*G + (±u)*P + v*(-R) == 0` natively in `12×44` AVX-512 IFMA when available.
/// Returns `None` on CPUs without AVX-512 IFMA so the caller falls back to baseline x86-64.
#[inline]
pub(crate) fn try_antipa_is_infinity_ifma(
    w: &Scalar,
    u: &Scalar,
    u_neg: bool,
    p: &Affine,
    v: &Scalar,
    r: &Affine,
) -> Option<bool> {
    if !crate::field_x86_64::has_avx512_ifma() {
        return None;
    }
    // SAFETY: `has_avx512_ifma()` verified `avx512f + avx512vl + avx512ifma`.
    Some(unsafe { antipa_is_infinity_ifma(w, u, u_neg, p, v, r) })
}

/// Verify `w*G + (±u)*P + v*(-R) == 0` natively in `12×44` AVX-512 IFMA.
/// Caller must verify `crate::field_x86_64::has_avx512_ifma()`.
#[inline(never)]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn antipa_is_infinity_ifma(
    w: &Scalar,
    u: &Scalar,
    u_neg: bool,
    p: &Affine,
    v: &Scalar,
    r: &Affine,
) -> bool {
    let (s0, s1) = w.split_261();

    let mut w_s0 = [0i16; 266];
    let mut w_s1 = [0i16; 266];
    let mut w_p = [0i16; 266];
    let mut w_r = [0i16; 266];
    let len_s0 = s0.wnaf_into(&mut w_s0, SPLIT_G_W_IFMA);
    let len_s1 = s1.wnaf_into(&mut w_s1, SPLIT_G_W_IFMA);
    let len_p = u.wnaf_into(&mut w_p, 5);
    let len_r = v.wnaf_into(&mut w_r, 5);

    let max_len = len_s0.max(len_s1).max(len_p).max(len_r);
    if max_len == 0 {
        return true;
    }

    let have_p = len_p > 0;
    let have_r = len_r > 0;
    let p_sign = !u_neg; // true => negate P

    let p44 = Affine44 {
        x: Fe44::from_fe(&p.x),
        y: {
            let y = Fe44::from_fe(&p.y);
            if p_sign { unsafe { neg44(&y) } } else { y }
        },
    };
    let r44 = Affine44 {
        x: Fe44::from_fe(&r.x),
        y: unsafe { neg44(&Fe44::from_fe(&r.y)) },
    };

    const ODD_COUNT: usize = 8; // w = 5 -> 8 odd multiples
    let mut p_tbl = [Affine44 {
        x: FE44_ZERO,
        y: FE44_ZERO,
    }; ODD_COUNT];
    let mut r_tbl = [Affine44 {
        x: FE44_ZERO,
        y: FE44_ZERO,
    }; ODD_COUNT];
    let mut dz_p = [FE44_ONE; ODD_COUNT];
    let mut dz_r = [FE44_ONE; ODD_COUNT];

    unsafe {
        if have_p && have_r {
            let z_p = build_and_finish_coz_44(&p44, &mut p_tbl, &mut dz_p);
            let z_r = build_and_finish_coz_44(&r44, &mut r_tbl, &mut dz_r);

            // Single Montgomery-trick inversion for BOTH P and R Co-Z tables!
            let prod_inv = mul44(&z_p, &z_r).invert_var();
            let z_p_inv = mul44(&prod_inv, &z_r);
            let z_r_inv = mul44(&prod_inv, &z_p);
            finish_coz_44(&mut p_tbl, &dz_p, z_p_inv);
            finish_coz_44(&mut r_tbl, &dz_r, z_r_inv);
        } else if have_p {
            let z_p = build_and_finish_coz_44(&p44, &mut p_tbl, &mut dz_p);
            finish_coz_44(&mut p_tbl, &dz_p, z_p.invert_var());
        } else if have_r {
            let z_r = build_and_finish_coz_44(&r44, &mut r_tbl, &mut dz_r);
            finish_coz_44(&mut r_tbl, &dz_r, z_r.invert_var());
        }

        let g_tables = split_gen_tables_44();
        let mut acc = Jacobian44::INFINITY;

        for i in (0..max_len).rev() {
            acc.double_assign();

            let d0 = w_s0[i];
            if d0 != 0 {
                let idx = (d0.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&g_tables.lo[idx], d0 < 0);
            }
            let d1 = w_s1[i];
            if d1 != 0 {
                let idx = (d1.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&g_tables.hi[idx], d1 < 0);
            }
            let dp = w_p[i];
            if dp != 0 {
                let idx = (dp.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&p_tbl[idx], dp < 0);
            }
            let dr = w_r[i];
            if dr != 0 {
                let idx = (dr.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&r_tbl[idx], dr < 0);
            }
        }

        acc.infinity
    }
}

// ---------------------------------------------------------------------------
// Prepared comb `s*G + e*Q` & Pippenger/Straus `ecmult_multi` in native 12×44
// ---------------------------------------------------------------------------

static GEN_COMB_44: OnceLock<Box<[[Affine44; COMB_POINTS]; COMB_BLOCKS]>> = OnceLock::new();

fn gen_comb_tables_44() -> &'static [[Affine44; COMB_POINTS]; COMB_BLOCKS] {
    GEN_COMB_44.get_or_init(|| {
        let mut tbl = Box::new(
            [[Affine44 {
                x: FE44_ZERO,
                y: FE44_ZERO,
            }; COMB_POINTS]; COMB_BLOCKS],
        );
        for b in 0..COMB_BLOCKS {
            for j in 0..COMB_POINTS {
                let pt = GEN_COMB_TABLE[b][j];
                tbl[b][j] = Affine44 {
                    x: Fe44::from_fe(&pt.x),
                    y: Fe44::from_fe(&pt.y),
                };
            }
        }
        tbl
    })
}

/// Variable-time `s*G + e*Q` using `GEN_COMB_TABLE` and a prepared comb table for `Q`,
/// executed natively in `12×44` AVX-512 IFMA.
#[inline]
pub(crate) fn try_prepared_comb_mul_ifma(
    s: &Scalar,
    e: &Scalar,
    q_table: &[[Affine; COMB_POINTS]; COMB_BLOCKS],
) -> Option<Option<Affine>> {
    if !crate::field_x86_64::has_avx512_ifma() {
        return None;
    }
    // SAFETY: `has_avx512_ifma()` verified `avx512f + avx512vl + avx512ifma`.
    Some(unsafe { prepared_comb_mul_ifma(s, e, q_table) })
}

#[inline(never)]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn prepared_comb_mul_ifma(
    s: &Scalar,
    e: &Scalar,
    q_table: &[[Affine; COMB_POINTS]; COMB_BLOCKS],
) -> Option<Affine> {
    let ds = s.half().add(COMB_SCALAR_OFFSET);
    let de = e.half().add(COMB_SCALAR_OFFSET);
    let g_tbl = gen_comb_tables_44();
    let mut acc = Jacobian44::INFINITY;

    unsafe {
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
                    acc.add_affine_signed(&g_tbl[b][low_s], false);
                } else {
                    acc.add_affine_signed(&g_tbl[b][low_s ^ (COMB_POINTS - 1)], true);
                }

                let top_e = (bits_e >> (COMB_TEETH - 1)) & 1;
                let low_e = (bits_e & ((COMB_POINTS as u8) - 1)) as usize;
                let (q_pt, q_neg) = if top_e == 1 {
                    (q_table[b][low_e], false)
                } else {
                    (q_table[b][low_e ^ (COMB_POINTS - 1)], true)
                };
                let q44 = Affine44 {
                    x: Fe44::from_fe(&q_pt.x),
                    y: Fe44::from_fe(&q_pt.y),
                };
                acc.add_affine_signed(&q44, q_neg);
            }
        }
        acc.to_affine()
    }
}

/// Variable-time `g_scalar*G + sum_i scalars[i]*points[i]` in native `12×44` AVX-512 IFMA.
#[inline]
pub(crate) fn try_ecmult_multi_ifma(
    g_scalar: &Scalar,
    scalars: &[Scalar],
    points: &[Affine],
) -> Option<Jacobian> {
    if !crate::field_x86_64::has_avx512_ifma() {
        return None;
    }
    // SAFETY: `has_avx512_ifma()` verified `avx512f + avx512vl + avx512ifma`.
    Some(unsafe { ecmult_multi_ifma(g_scalar, scalars, points) })
}

#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn mul_generator_var_44(k: &Scalar) -> Jacobian44 {
    let (s0, s1) = k.split_261();
    let mut w0 = [0i16; 266];
    let mut w1 = [0i16; 266];
    let len0 = s0.wnaf_into(&mut w0, SPLIT_G_W_IFMA);
    let len1 = s1.wnaf_into(&mut w1, SPLIT_G_W_IFMA);
    let max_len = len0.max(len1);
    if max_len == 0 {
        return Jacobian44::INFINITY;
    }
    let g_tables = unsafe { split_gen_tables_44() };
    let mut acc = Jacobian44::INFINITY;
    unsafe {
        for i in (0..max_len).rev() {
            acc.double_assign();
            let d0 = w0[i];
            if d0 != 0 {
                let idx = (d0.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&g_tables.lo[idx], d0 < 0);
            }
            let d1 = w1[i];
            if d1 != 0 {
                let idx = (d1.unsigned_abs() as usize - 1) >> 1;
                acc.add_affine_signed(&g_tables.hi[idx], d1 < 0);
            }
        }
    }
    acc
}

#[inline(never)]
#[target_feature(enable = "avx512f,avx512vl,avx512ifma")]
unsafe fn ecmult_multi_ifma(g_scalar: &Scalar, scalars: &[Scalar], points: &[Affine]) -> Jacobian {
    let n = scalars.len();
    let g_term = unsafe { mul_generator_var_44(g_scalar) };
    if n == 0 {
        return g_term.to_jacobian();
    }

    let pts44: Vec<Affine44> = points
        .iter()
        .map(|p| Affine44 {
            x: Fe44::from_fe(&p.x),
            y: Fe44::from_fe(&p.y),
        })
        .collect();

    // Small-to-medium point counts (<= 160): joint Straus wNAF with w = 5 (8 odd multiples/point)
    // and one Montgomery-trick batch inversion for all Co-Z tables. Avoids Pippenger's
    // `521/c * 2^c` bucket-reduction Jacobian-Jacobian additions until `n > 160`.
    if n <= 160 {
        const W: usize = 5;
        const CNT: usize = 1 << (W - 2);
        let mut nafs = Vec::with_capacity(n);
        let mut tables = vec![
            [Affine44 {
                x: FE44_ZERO,
                y: FE44_ZERO
            }; CNT];
            n
        ];
        let mut dzs = vec![[FE44_ONE; CNT]; n];
        let mut zs = Vec::with_capacity(n);
        let mut max_len = 0usize;

        unsafe {
            for i in 0..n {
                let mut w = [0i16; 523];
                let len = scalars[i].wnaf_into(&mut w, W);
                if len > max_len {
                    max_len = len;
                }
                nafs.push((w, len));
                zs.push(build_and_finish_coz_44(
                    &pts44[i],
                    &mut tables[i],
                    &mut dzs[i],
                ));
            }
            // Single Montgomery-trick batch inversion for all `n` Co-Z tables!
            let mut prefix = Vec::with_capacity(n);
            let mut acc_z = FE44_ONE;
            for z in &zs {
                prefix.push(acc_z);
                acc_z = mul44(&acc_z, z);
            }
            let mut inv = acc_z.invert_var();
            for i in (0..n).rev() {
                let zi = mul44(&inv, &prefix[i]);
                inv = mul44(&inv, &zs[i]);
                finish_coz_44(&mut tables[i], &dzs[i], zi);
            }

            let mut acc = Jacobian44::INFINITY;
            for bit in (0..max_len).rev() {
                acc.double_assign();
                for i in 0..n {
                    let d = nafs[i].0[bit];
                    if d != 0 {
                        let idx = (d.unsigned_abs() as usize - 1) >> 1;
                        acc.add_affine_signed(&tables[i][idx], d < 0);
                    }
                }
            }
            acc.add_jacobian_assign(&g_term);
            return acc.to_jacobian();
        }
    }

    // Signed-window Pippenger bucket MSM for larger batches (`n > 160`).
    let c: usize = if n <= 640 {
        6
    } else if n <= 1536 {
        7
    } else {
        8
    };
    let half: usize = 1 << (c - 1);
    let full: i32 = 1 << c;
    let num_windows: usize = 521 / c + 1;

    let mut digits = vec![0i16; n * num_windows];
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
    }

    let mut buckets = vec![Jacobian44::INFINITY; half];
    let mut total = Jacobian44::INFINITY;

    unsafe {
        for w in (0..num_windows).rev() {
            if !total.infinity {
                for _ in 0..c {
                    total.double_assign();
                }
            }
            buckets.fill(Jacobian44::INFINITY);
            for idx in 0..n {
                let d = digits[idx * num_windows + w];
                if d > 0 {
                    buckets[(d - 1) as usize].add_affine_signed(&pts44[idx], false);
                } else if d < 0 {
                    buckets[(-d - 1) as usize].add_affine_signed(&pts44[idx], true);
                }
            }
            let mut running = Jacobian44::INFINITY;
            let mut win_sum = Jacobian44::INFINITY;
            for b in (0..half).rev() {
                running.add_jacobian_assign(&buckets[b]);
                win_sum.add_jacobian_assign(&running);
            }
            total.add_jacobian_assign(&win_sum);
        }
        total.add_jacobian_assign(&g_term);
    }
    total.to_jacobian()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field_x86_64::has_avx512_ifma;
    use std::eprintln;

    fn require_ifma(test: &str) -> bool {
        if has_avx512_ifma() {
            return true;
        }
        let reason = if crate::field_x86_64::cpu_has_avx512_ifma() {
            "AVX-512 IFMA path forced off"
        } else {
            "CPU lacks avx512ifma"
        };
        eprintln!("skipped {test}: {reason}");
        if std::env::var("BLVM_P521_REQUIRE_IFMA").ok().as_deref() == Some("1") {
            panic!("{test} required IFMA ({reason})");
        }
        false
    }

    #[test]
    fn fe44_mul_sqr_match_field_element() {
        if !require_ifma("fe44_mul_sqr_match_field_element") {
            return;
        }
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for iter in 0..1000 {
            let mut a58 = [0u64; 9];
            let mut b58 = [0u64; 9];
            for i in 0..8 {
                a58[i] = next() & M58;
                b58[i] = next() & M58;
            }
            a58[8] = next() & M57;
            b58[8] = next() & M57;
            let fa = FieldElement(a58);
            let fb = FieldElement(b58);
            let a44 = Fe44::from_fe(&fa);
            let b44 = Fe44::from_fe(&fb);
            unsafe {
                let m44 = mul44(&a44, &b44);
                let s44 = sqr44(&a44);
                let mut want_m = fa.mul_ref(&fb);
                want_m.normalize();
                let mut want_s = fa.sqr_ref();
                want_s.normalize();
                assert_eq!(m44.to_fe().0, want_m.0, "mul44 mismatch at {iter}");
                assert_eq!(s44.to_fe().0, want_s.0, "sqr44 mismatch at {iter}");
            }
        }
    }

    #[test]
    fn sqr_n_and_2x_match_baseline() {
        if !require_ifma("sqr_n_and_2x_match_baseline") {
            return;
        }
        let g = crate::group::generator();
        let a = g.x;
        let b = g.y;
        for &n in &[16usize, 64, 519] {
            let mut want_a = a.0;
            let mut want_b = b.0;
            crate::field_x86_64::sqr_n_asm(&mut want_a, n);
            crate::field_x86_64::sqr_n_asm(&mut want_b, n);
            let mut want_a_fe = FieldElement(want_a);
            let mut want_b_fe = FieldElement(want_b);
            want_a_fe.normalize();
            want_b_fe.normalize();

            let got_1 = try_sqr_n_ifma(&a, n).unwrap();
            let (got_2a, got_2b) = try_sqr_n_2x_ifma(&a, &b, n).unwrap();
            assert_eq!(got_1.0, want_a_fe.0, "sqr_n mismatch at n={n}");
            assert_eq!(got_2a.0, want_a_fe.0, "sqr_n_2x(a) mismatch at n={n}");
            assert_eq!(got_2b.0, want_b_fe.0, "sqr_n_2x(b) mismatch at n={n}");
        }
    }

    #[test]
    fn fe44_is_zero_var_handles_noncanonical_zeroes() {
        assert!(FE44_ZERO.is_zero_var());
        assert!(!FE44_ONE.is_zero_var());
        // p = 2^521 - 1 in 12×44
        let mut p44 = [M44; 12];
        p44[11] = M37;
        assert!(Fe44(p44).is_zero_var());
        // 2*p with carries pushed into < 2^45 limbs
        let mut two_p = [M44; 12];
        two_p[0] = M44 - 1;
        two_p[11] = (M37 << 1) | 1;
        assert!(Fe44(two_p).is_zero_var());
        two_p[0] += 1;
        assert!(!Fe44(two_p).is_zero_var());
    }
}
