//! Dudect-style timing tests for secret-path APIs.
//!
//! Correctness tests always run. Timing tests are `#[ignore]` and need an
//! isolated CPU, matching `blvm-secp256k1`.
//!
//! ```text
//! cargo test --release --test ct_timing -- --test-threads=1 --nocapture
//! taskset -c 0 cargo test --release --test ct_timing -- \
//!     --test-threads=1 --include-ignored --nocapture
//! ```

use blvm_secp521r1::{ecdh, schnorr};
use sha2::{Digest, Sha512};

fn key_from_seed(seed: u64) -> Option<[u8; 66]> {
    let h = Sha512::digest(seed.to_le_bytes());
    let mut sk = [0u8; 66];
    sk[2..].copy_from_slice(&h);
    schnorr::pubkey_from_secret(&sk).map(|_| sk)
}

#[test]
fn secret_path_correctness_even_and_odd_keys() {
    let mut saw_even = false;
    let mut saw_odd = false;
    for i in 1u64..=64 {
        let Some(sk) = key_from_seed(i) else {
            continue;
        };
        let pk = schnorr::pubkey_from_secret(&sk).unwrap();
        if pk[0] & 0x80 == 0 {
            saw_even = true;
        } else {
            saw_odd = true;
        }
        let sig = schnorr::sign(b"ct-correctness", &sk, &[0u8; 32]).unwrap();
        assert!(schnorr::verify(b"ct-correctness", &sig, &pk));
    }
    assert!(saw_even && saw_odd, "need both Y parities");
}

#[cfg(target_arch = "x86_64")]
fn read_cycles_start() -> u64 {
    unsafe {
        core::arch::x86_64::__cpuid(0);
        core::arch::x86_64::_rdtsc()
    }
}

#[cfg(target_arch = "x86_64")]
fn read_cycles_end() -> u64 {
    let mut _aux = 0u32;
    unsafe { core::arch::x86_64::__rdtscp(&mut _aux) }
}

#[cfg(not(target_arch = "x86_64"))]
fn read_cycles_start() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .subsec_nanos() as u64
}

#[cfg(not(target_arch = "x86_64"))]
fn read_cycles_end() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .subsec_nanos() as u64
}

fn welch_t(a: &[i64], b: &[i64]) -> f64 {
    let n_a = a.len() as f64;
    let n_b = b.len() as f64;
    let mean_a = a.iter().map(|&x| x as f64).sum::<f64>() / n_a;
    let mean_b = b.iter().map(|&x| x as f64).sum::<f64>() / n_b;
    let var_a = a.iter().map(|&x| (x as f64 - mean_a).powi(2)).sum::<f64>() / (n_a - 1.0);
    let var_b = b.iter().map(|&x| (x as f64 - mean_b).powi(2)).sum::<f64>() / (n_b - 1.0);
    let se = (var_a / n_a + var_b / n_b).sqrt();
    if se < f64::EPSILON {
        return 0.0;
    }
    (mean_a - mean_b) / se
}

fn trim(samples: &mut Vec<i64>, pct: f64) {
    samples.sort_unstable();
    let cut = (samples.len() as f64 * pct) as usize;
    samples.drain(..cut);
    samples.truncate(samples.len().saturating_sub(cut));
}

const THRESHOLD: f64 = 4.5;

fn dudect<I, F: Fn(&I)>(inputs0: &[I], inputs1: &[I], n_each: usize, f: &F) -> (f64, f64, f64) {
    let mut times0: Vec<i64> = Vec::with_capacity(n_each);
    let mut times1: Vec<i64> = Vec::with_capacity(n_each);
    for i in 0..80 {
        f(std::hint::black_box(&inputs0[i % inputs0.len()]));
        f(std::hint::black_box(&inputs1[i % inputs1.len()]));
    }
    let mut rng: u64 = 0xdeadbeef_cafebabe;
    let lcg = |s: &mut u64| -> u64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *s
    };
    let mut i0 = 0usize;
    let mut i1 = 0usize;
    while times0.len() < n_each || times1.len() < n_each {
        let use_class0 =
            times0.len() < n_each && (times1.len() >= n_each || lcg(&mut rng) & 1 == 0);
        if use_class0 {
            let inp = &inputs0[i0 % inputs0.len()];
            let t0 = read_cycles_start();
            f(std::hint::black_box(inp));
            let t1 = read_cycles_end();
            let d = (t1 as i64).saturating_sub(t0 as i64);
            if d > 0 {
                times0.push(d);
            }
            i0 += 1;
        } else if times1.len() < n_each {
            let inp = &inputs1[i1 % inputs1.len()];
            let t0 = read_cycles_start();
            f(std::hint::black_box(inp));
            let t1 = read_cycles_end();
            let d = (t1 as i64).saturating_sub(t0 as i64);
            if d > 0 {
                times1.push(d);
            }
            i1 += 1;
        }
    }
    trim(&mut times0, 0.05);
    trim(&mut times1, 0.05);
    let m0 = times0.iter().map(|&x| x as f64).sum::<f64>() / times0.len() as f64;
    let m1 = times1.iter().map(|&x| x as f64).sum::<f64>() / times1.len() as f64;
    (welch_t(&times0, &times1), m0, m1)
}

fn assert_welch_timing_ok(name: &str, t: f64, m0: f64, m1: f64) {
    let mean = (m0 + m1) * 0.5;
    let adiff = (m0 - m1).abs();
    let floor = (mean * 0.002).max(25.0);
    let material = adiff >= floor;
    if t.abs() >= THRESHOLD && material {
        panic!(
            "{name}: timing skew |t|={t:.2} ≥ {THRESHOLD} with material Δ={adiff:.1} cycles (mean≈{mean:.1}, m0={m0:.1}, m1={m1:.1})"
        );
    }
}

fn collect_keys(start: u64, n: usize) -> Vec<[u8; 66]> {
    (start..).filter_map(key_from_seed).take(n).collect()
}

fn collect_small_keys(n: usize) -> Vec<[u8; 66]> {
    (1u16..)
        .map(|v| {
            let mut sk = [0u8; 66];
            sk[64] = (v >> 8) as u8;
            sk[65] = v as u8;
            sk
        })
        .filter(|sk| schnorr::pubkey_from_secret(sk).is_some())
        .take(n)
        .collect()
}

#[test]
#[ignore = "needs isolated CPU; run with --include-ignored --nocapture --test-threads=1"]
fn ct_timing_pubkey_from_secret_two_pools() {
    const N: usize = 600;
    let pool_a = collect_keys(1, N);
    let pool_b = collect_keys(1_000_000, N);
    let (t, m0, m1) = dudect(&pool_a, &pool_b, N, &|sk| {
        std::hint::black_box(schnorr::pubkey_from_secret(sk));
    });
    println!("ct_timing_pubkey_from_secret | t={t:.2} pool_a={m0:.1} pool_b={m1:.1} cycles");
    assert_welch_timing_ok("ct_timing_pubkey_from_secret pools", t, m0, m1);
}

#[test]
#[ignore = "needs isolated CPU; run with --include-ignored --nocapture --test-threads=1"]
fn ct_timing_pubkey_small_vs_full_width() {
    const N: usize = 600;
    let pool_small = collect_small_keys(N);
    let pool_full = collect_keys(1, N);
    let (t, m0, m1) = dudect(&pool_small, &pool_full, N, &|sk| {
        std::hint::black_box(schnorr::pubkey_from_secret(sk));
    });
    println!("ct_timing_pubkey_small_vs_full | t={t:.2} small={m0:.1} full={m1:.1} cycles");
    assert_welch_timing_ok("ct_timing_pubkey small vs full-width", t, m0, m1);
}

#[test]
#[ignore = "needs isolated CPU; run with --include-ignored --nocapture --test-threads=1"]
fn ct_timing_sign_two_pools() {
    const N: usize = 300;
    let pool_a = collect_keys(3, N);
    let pool_b = collect_keys(2_000_000, N);
    let aux = [0u8; 32];
    let (t, m0, m1) = dudect(&pool_a, &pool_b, N, &|sk| {
        std::hint::black_box(schnorr::sign(b"ct-timing", sk, &aux));
    });
    println!("ct_timing_sign | t={t:.2} pool_a={m0:.1} pool_b={m1:.1} cycles");
    assert_welch_timing_ok("ct_timing_sign pools", t, m0, m1);
}

#[test]
#[ignore = "needs isolated CPU; run with --include-ignored --nocapture --test-threads=1"]
fn ct_timing_sign_small_vs_full_width() {
    const N: usize = 300;
    let pool_small = collect_small_keys(N);
    let pool_full = collect_keys(7, N);
    let aux = [0u8; 32];
    let (t, m0, m1) = dudect(&pool_small, &pool_full, N, &|sk| {
        std::hint::black_box(schnorr::sign(b"ct-timing-small", sk, &aux));
    });
    println!("ct_timing_sign_small_vs_full | t={t:.2} small={m0:.1} full={m1:.1} cycles");
    assert_welch_timing_ok("ct_timing_sign small vs full-width", t, m0, m1);
}

#[test]
#[ignore = "needs isolated CPU; run with --include-ignored --nocapture --test-threads=1"]
fn ct_timing_ecdh_small_vs_full_width() {
    const N: usize = 300;
    let pool_small = collect_small_keys(N);
    let pool_full = collect_keys(11, N);
    let peer_pk = schnorr::pubkey_from_secret(&key_from_seed(999).unwrap()).unwrap();
    let (t, m0, m1) = dudect(&pool_small, &pool_full, N, &|sk| {
        std::hint::black_box(ecdh::shared_secret_x(sk, &peer_pk));
    });
    println!("ct_timing_ecdh_small_vs_full | t={t:.2} small={m0:.1} full={m1:.1} cycles");
    assert_welch_timing_ok("ct_timing_ecdh small vs full-width", t, m0, m1);
}
