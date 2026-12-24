//! Constant-time x86-64 inline assembly for GF(2^521 - 1) 9×58-bit field
//! multiplication and squaring.
//!
//! Straight-line ALU instructions only: zero branches on data, zero data-dependent
//! memory accesses, zero stack spills. Safe inputs have limb magnitudes
//! `ma, mb <= 8` (`15 * ma * mb * 2^116 < 2^128`), matching the portable kernel
//! in `field.rs`.
//!
//! Also hosts the cached runtime CPUID probe (`has_avx512_ifma`) used by
//! `ecmult_ifma` to dispatch native `12×44` AVX-512 IFMA verification and
//! squaring chains while keeping baseline x86-64 binaries 100% portable.
//!
//! Test-only force-portable: `BLVM_P521_FORCE_PORTABLE` is read once, and only
//! when `debug_assertions` or feature `p521-path-test` is on. Release builds
//! without that feature ignore the env var, so it cannot change consensus
//! dispatch in production.

#![allow(unsafe_code)]

use core::arch::asm;
use core::mem::MaybeUninit;
#[cfg(has_stable_avx512)]
use core::sync::atomic::{AtomicU8, Ordering};

const LIMB_MASK: u64 = (1u64 << 58) - 1;

// 0 = uninitialized, 1 = baseline x86-64, 2 = AVX-512 IFMA
#[cfg(has_stable_avx512)]
static HAS_AVX512_IFMA: AtomicU8 = AtomicU8::new(0);

/// Test/debug override: 0 = follow env+CPUID, 1 = force portable, 2 = allow IFMA.
#[cfg(all(has_stable_avx512, any(debug_assertions, feature = "p521-path-test")))]
static PATH_OVERRIDE: AtomicU8 = AtomicU8::new(0);

/// Env `BLVM_P521_FORCE_PORTABLE` cached once: 0 = unread, 1 = off, 2 = on.
#[cfg(all(has_stable_avx512, any(debug_assertions, feature = "p521-path-test")))]
static ENV_FORCE_PORTABLE: AtomicU8 = AtomicU8::new(0);

#[cfg(all(feature = "std", target_arch = "x86_64"))]
#[cfg_attr(not(has_stable_avx512), allow(dead_code))]
pub(crate) fn cpu_has_avx512_ifma() -> bool {
    std::is_x86_feature_detected!("avx512f")
        && std::is_x86_feature_detected!("avx512vl")
        && std::is_x86_feature_detected!("avx512ifma")
}

#[cfg(all(has_stable_avx512, any(debug_assertions, feature = "p521-path-test")))]
fn env_force_portable() -> bool {
    let cached = ENV_FORCE_PORTABLE.load(Ordering::Relaxed);
    if cached != 0 {
        return cached == 2;
    }
    let on = match std::env::var("BLVM_P521_FORCE_PORTABLE") {
        Ok(v) => {
            let v = v.trim();
            v == "1" || v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("yes")
        }
        Err(_) => false,
    };
    ENV_FORCE_PORTABLE.store(if on { 2 } else { 1 }, Ordering::Relaxed);
    on
}

#[cfg(all(has_stable_avx512, any(debug_assertions, feature = "p521-path-test")))]
fn force_portable() -> bool {
    match PATH_OVERRIDE.load(Ordering::Relaxed) {
        1 => true,
        2 => false,
        _ => env_force_portable(),
    }
}

#[cfg(all(
    has_stable_avx512,
    not(any(debug_assertions, feature = "p521-path-test"))
))]
fn force_portable() -> bool {
    false
}

/// In-process path switch for differential tests and fuzzing.
///
/// Compiled only with `debug_assertions` or feature `p521-path-test`.
#[cfg(all(has_stable_avx512, any(debug_assertions, feature = "p521-path-test")))]
pub(crate) fn set_force_portable(force: bool) {
    PATH_OVERRIDE.store(if force { 1 } else { 2 }, Ordering::Relaxed);
    HAS_AVX512_IFMA.store(0, Ordering::Relaxed);
}

#[cfg(has_stable_avx512)]
#[cold]
#[inline(never)]
fn detect_avx512_ifma() -> bool {
    let ok = !force_portable() && cpu_has_avx512_ifma();
    HAS_AVX512_IFMA.store(if ok { 2 } else { 1 }, Ordering::Relaxed);
    ok
}

#[cfg(has_stable_avx512)]
#[inline(always)]
pub(crate) fn has_avx512_ifma() -> bool {
    let v = HAS_AVX512_IFMA.load(Ordering::Relaxed);
    if v != 0 {
        return v == 2;
    }
    detect_avx512_ifma()
}

// ---------------------------------------------------------------------------
// Baseline x86-64 kernels (`mul` + `add` + `adc`)
// ---------------------------------------------------------------------------

/// Out-of-place `out = x * y` in GF(2^521 - 1), writing directly into `out`.
#[inline(always)]
unsafe fn mul_asm_base_ptr(out: *mut u64, x: &[u64; 9], y: &[u64; 9]) {
    // SAFETY: Caller guarantees `out` points to 9 writable `u64`s not aliasing `x` or `y`.
    unsafe {
        asm!(
            // col 0
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 64]",
            "mov rcx, rax",
            "mov r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 56]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 48]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "add rcx, rcx",
            "adc r9, r9",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 1
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 24]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 16]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 8], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 2
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 24]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 16], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 3
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 24], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 4
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 32], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 5
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 40], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 6
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 48]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 48], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 7
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8 + 64]",
            "add rax, rax",
            "adc rdx, rdx",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 56]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 48]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi + 56], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 8
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [r8 + 64]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [r8 + 56]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [r8 + 48]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [r8 + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [r8 + 32]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [r8 + 24]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [r8 + 16]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [r8 + 8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul qword ptr [r8]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, {mask}",
            "shr rax, 1",
            "and rax, rcx",
            "mov qword ptr [rdi + 64], rax",
            "shrd rcx, r9, 57",
            "shr r9, 57",

            // fold top carry into t0 and t1
            "add rcx, qword ptr [rdi]",
            "adc r9, 0",
            "mov rax, rcx",
            "and rax, {mask}",
            "mov qword ptr [rdi], rax",
            "shrd rcx, r9, 58",
            "add qword ptr [rdi + 8], rcx",

            mask = in(reg) LIMB_MASK,
            in("rdi") out,
            in("rsi") x.as_ptr(),
            in("r8") y.as_ptr(),
            out("rax") _,
            out("rdx") _,
            out("rcx") _,
            out("r9") _,
            out("r10") _,
            out("r11") _,
            options(nostack),
        );
    }
}

/// Out-of-place 45-multiply `out = a^2` in GF(2^521 - 1), baseline x86-64.
#[inline(always)]
unsafe fn sqr_asm_base_ptr(out: *mut u64, a: &[u64; 9]) {
    // SAFETY: Caller guarantees `out` points to 9 writable `u64`s not aliasing `a`.
    unsafe {
        asm!(
            // col 0
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 64]",
            "mov rcx, rax",
            "mov r9, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 56]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [rsi + 48]",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [rsi + 40]",
            "add rcx, rax",
            "adc r9, rdx",
            "add rcx, rcx",
            "adc r9, r9",
            "add rcx, rcx",
            "adc r9, r9",
            "mov rax, qword ptr [rsi]",
            "mul rax",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 1
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [rsi + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [rsi + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 8]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul rax",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 8], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 2
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [rsi + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [rsi + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 16]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi + 8]",
            "mul rax",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 16], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 3
            "mov rax, qword ptr [rsi + 32]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [rsi + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 24]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 16]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul rax",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 24], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 4
            "mov rax, qword ptr [rsi + 40]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [rsi + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 24]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi + 16]",
            "mul rax",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 32], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 5
            "mov rax, qword ptr [rsi + 48]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 24]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 56]",
            "mul rax",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 40], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 6
            "mov rax, qword ptr [rsi + 56]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi + 24]",
            "mul rax",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 48], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 7
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 56]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [rsi + 32]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 64]",
            "mul rax",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi + 56], rax",
            "shrd rcx, r9, 58",
            "shr r9, 58",

            // col 8
            "mov rax, qword ptr [rsi]",
            "mul qword ptr [rsi + 64]",
            "mov r10, rax",
            "mov r11, rdx",
            "mov rax, qword ptr [rsi + 8]",
            "mul qword ptr [rsi + 56]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 16]",
            "mul qword ptr [rsi + 48]",
            "add r10, rax",
            "adc r11, rdx",
            "mov rax, qword ptr [rsi + 24]",
            "mul qword ptr [rsi + 40]",
            "add r10, rax",
            "adc r11, rdx",
            "add r10, r10",
            "adc r11, r11",
            "add rcx, r10",
            "adc r9, r11",
            "mov rax, qword ptr [rsi + 32]",
            "mul rax",
            "add rcx, rax",
            "adc r9, rdx",
            "mov rax, r8",
            "shr rax, 1",
            "and rax, rcx",
            "mov qword ptr [rdi + 64], rax",
            "shrd rcx, r9, 57",
            "shr r9, 57",

            // fold top carry into t0 and t1
            "add rcx, qword ptr [rdi]",
            "adc r9, 0",
            "mov rax, rcx",
            "and rax, r8",
            "mov qword ptr [rdi], rax",
            "shrd rcx, r9, 58",
            "add qword ptr [rdi + 8], rcx",

            in("rdi") out,
            in("rsi") a.as_ptr(),
            in("r8") LIMB_MASK,
            out("rax") _,
            out("rdx") _,
            out("rcx") _,
            out("r9") _,
            out("r10") _,
            out("r11") _,
            options(nostack),
        );
    }
}

// ---------------------------------------------------------------------------
// Public entry points (NRVO-friendly baseline x86-64)
// ---------------------------------------------------------------------------

#[inline(never)]
fn mul_uninit_base(out: &mut MaybeUninit<[u64; 9]>, x: &[u64; 9], y: &[u64; 9]) {
    unsafe {
        mul_asm_base_ptr(out.as_mut_ptr().cast::<u64>(), x, y);
    }
}

#[inline(always)]
pub(crate) fn mul_ref_x86(x: &[u64; 9], y: &[u64; 9]) -> [u64; 9] {
    let mut out = MaybeUninit::<[u64; 9]>::uninit();
    mul_uninit_base(&mut out, x, y);
    // SAFETY: `mul_uninit_base` writes all 9 limbs of `out`.
    unsafe { out.assume_init() }
}

#[inline(never)]
fn sqr_uninit_base(out: &mut MaybeUninit<[u64; 9]>, a: &[u64; 9]) {
    unsafe {
        sqr_asm_base_ptr(out.as_mut_ptr().cast::<u64>(), a);
    }
}

#[inline(always)]
pub(crate) fn sqr_ref_x86(a: &[u64; 9]) -> [u64; 9] {
    let mut out = MaybeUninit::<[u64; 9]>::uninit();
    sqr_uninit_base(&mut out, a);
    // SAFETY: `sqr_uninit_base` writes all 9 limbs of `out`.
    unsafe { out.assume_init() }
}

/// Repeated squaring `a <- a^(2^n)` using baseline x86-64 ping-pong buffers.
#[inline(never)]
pub(crate) fn sqr_n_asm(a: &mut [u64; 9], n: usize) {
    let mut tmp = MaybeUninit::<[u64; 9]>::uninit();
    let pairs = n >> 1;
    for _ in 0..pairs {
        unsafe {
            sqr_asm_base_ptr(tmp.as_mut_ptr().cast::<u64>(), a);
            sqr_asm_base_ptr(a.as_mut_ptr(), tmp.assume_init_ref());
        }
    }
    if (n & 1) != 0 {
        unsafe {
            sqr_asm_base_ptr(tmp.as_mut_ptr().cast::<u64>(), a);
            *a = tmp.assume_init();
        }
    }
}

#[cfg(test)]
pub(crate) fn mul_asm(out: &mut [u64; 9], x: &[u64; 9], y: &[u64; 9]) {
    *out = mul_ref_x86(x, y);
}

#[cfg(test)]
pub(crate) fn sqr_asm(out: &mut [u64; 9], a: &[u64; 9]) {
    *out = sqr_ref_x86(a);
}
