//! Criterion baselines for Hashstone and Delving P-521 operations.
//!
//! Run: `cargo bench --profile release --bench crypto_ops`
//!
//! The Montgomery ladder currently returns much faster for scalars with many
//! leading zero bits, so the primary pubkey/sign benches use a full-width key.

use blvm_secp521r1::delving;
use blvm_secp521r1::schnorr;
use criterion::{Criterion, black_box, criterion_group, criterion_main};

fn key_from_sk(sk: [u8; 66]) -> ([u8; 66], [u8; 66], [u8; 132]) {
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let sig = schnorr::sign(b"bench", &sk, &[0u8; 32]).unwrap();
    (sk, pk, sig)
}

fn small_key() -> ([u8; 66], [u8; 66], [u8; 132]) {
    let mut sk = [0u8; 66];
    sk[65] = 3;
    key_from_sk(sk)
}

fn full_width_key() -> ([u8; 66], [u8; 66], [u8; 132]) {
    let mut sk = [0u8; 66];
    sk[1] = 0x42;
    sk[20] = 0xea;
    sk[40] = 0x11;
    sk[65] = 0xa4;
    key_from_sk(sk)
}

fn delving_vector() -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    let raw = include_str!("../tests/data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).unwrap();
    let v = &vectors[0];
    (
        hex::decode(v["msg"].as_str().unwrap()).unwrap(),
        hex::decode(v["sig"].as_str().unwrap()).unwrap(),
        hex::decode(v["pubkey"].as_str().unwrap()).unwrap(),
    )
}

fn bench_pubkey_from_secret(c: &mut Criterion) {
    let (sk, _, _) = full_width_key();
    c.bench_function("hashstone_pubkey_from_secret", |b| {
        b.iter(|| schnorr::pubkey_from_secret(black_box(&sk)))
    });
}

fn bench_pubkey_from_secret_small(c: &mut Criterion) {
    let (sk, _, _) = small_key();
    c.bench_function("hashstone_pubkey_from_secret_small_scalar", |b| {
        b.iter(|| schnorr::pubkey_from_secret(black_box(&sk)))
    });
}

fn bench_hashstone_sign(c: &mut Criterion) {
    let (sk, _, _) = full_width_key();
    let aux = [0u8; 32];
    c.bench_function("hashstone_sign", |b| {
        b.iter(|| schnorr::sign(black_box(b"bench"), black_box(&sk), black_box(&aux)))
    });
}

fn bench_hashstone_verify(c: &mut Criterion) {
    let (_, pk, sig) = full_width_key();
    c.bench_function("hashstone_verify", |b| {
        b.iter(|| schnorr::verify(black_box(b"bench"), black_box(&sig), black_box(&pk)))
    });
}

fn bench_delving_verify(c: &mut Criterion) {
    let (msg, sig, pk) = delving_vector();
    c.bench_function("delving_verify", |b| {
        b.iter(|| delving::verify(black_box(&msg), black_box(&sig), black_box(&pk)))
    });
}

criterion_group!(
    benches,
    bench_pubkey_from_secret,
    bench_pubkey_from_secret_small,
    bench_hashstone_sign,
    bench_hashstone_verify,
    bench_delving_verify
);
criterion_main!(benches);
