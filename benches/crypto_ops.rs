//! Criterion baselines for Hashstone, Delving, prepared verification,
//! batch verification, and ECDH on P-521.
//!
//! Run: `cargo bench --bench crypto_ops`

use blvm_secp521r1::delving;
use blvm_secp521r1::ecdh;
use blvm_secp521r1::schnorr;
use criterion::{BenchmarkId, Criterion, Throughput, black_box, criterion_group, criterion_main};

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

    let signing_key = schnorr::SigningKey::from_bytes(&sk).unwrap();
    c.bench_function("hashstone_signing_key_sign", |b| {
        b.iter(|| signing_key.sign(black_box(b"bench"), black_box(&aux)))
    });
}

fn bench_hashstone_verify(c: &mut Criterion) {
    let (_, pk, sig) = full_width_key();
    c.bench_function("hashstone_verify", |b| {
        b.iter(|| schnorr::verify(black_box(b"bench"), black_box(&sig), black_box(&pk)))
    });

    let verifier = schnorr::Verifier::from_pubkey(&pk).unwrap();
    c.bench_function("hashstone_verify_prepared", |b| {
        b.iter(|| verifier.verify(black_box(b"bench"), black_box(&sig)))
    });
}

fn bench_delving_verify(c: &mut Criterion) {
    let (msg, sig, pk) = delving_vector();
    c.bench_function("delving_verify", |b| {
        b.iter(|| delving::verify(black_box(&msg), black_box(&sig), black_box(&pk)))
    });

    let verifier = delving::Verifier::from_pubkey(&pk).unwrap();
    c.bench_function("delving_verify_prepared", |b| {
        b.iter(|| verifier.verify(black_box(&msg), black_box(&sig)))
    });
}

fn bench_ecdh(c: &mut Criterion) {
    let (sk, _, _) = full_width_key();
    let (_, pk, _) = small_key();
    c.bench_function("ecdh_shared_secret_x", |b| {
        b.iter(|| ecdh::shared_secret_x(black_box(&sk), black_box(&pk)))
    });
}

fn bench_hashstone_batch(c: &mut Criterion) {
    let mut group = c.benchmark_group("hashstone_verify_batch");
    for &n in &[8usize, 32, 64] {
        let mut pks = Vec::with_capacity(n);
        let mut sigs = Vec::with_capacity(n);
        let mut msgs = Vec::with_capacity(n);
        for i in 0..n {
            let mut sk = [0u8; 66];
            sk[1] = 0x10 + (i as u8);
            sk[32] = (i as u8).wrapping_mul(37);
            sk[65] = (i as u8).wrapping_add(1);
            let pk = schnorr::pubkey_from_secret(&sk).unwrap();
            let msg = format!("batch-msg-{i}").into_bytes();
            let sig = schnorr::sign(&msg, &sk, &[i as u8; 32]).unwrap();
            pks.push(pk);
            sigs.push(sig);
            msgs.push(msg);
        }
        let pk_refs: Vec<&[u8]> = pks.iter().map(|p| p.as_slice()).collect();
        let sig_refs: Vec<&[u8]> = sigs.iter().map(|s| s.as_slice()).collect();
        let msg_refs: Vec<&[u8]> = msgs.iter().map(|m| m.as_slice()).collect();

        group.throughput(Throughput::Elements(n as u64));
        group.bench_with_input(BenchmarkId::from_parameter(n), &n, |b, _| {
            b.iter(|| {
                assert!(schnorr::verify_batch(
                    black_box(&msg_refs),
                    black_box(&sig_refs),
                    black_box(&pk_refs)
                ));
            })
        });
    }
    group.finish();
}

criterion_group!(
    benches,
    bench_pubkey_from_secret,
    bench_pubkey_from_secret_small,
    bench_hashstone_sign,
    bench_hashstone_verify,
    bench_delving_verify,
    bench_ecdh,
    bench_hashstone_batch
);
criterion_main!(benches);
