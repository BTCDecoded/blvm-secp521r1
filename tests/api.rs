//! Public API rejects and scheme isolation beyond the official vector files.

use blvm_secp521r1::delving;
use blvm_secp521r1::encoding::decode_packed66;
use blvm_secp521r1::schnorr;
use blvm_secp521r1::{ELEMENT_SIZE, SIGNATURE_SIZE};

const N: [u8; 66] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09,
];

fn valid_hashstone() -> ([u8; 66], [u8; 132], Vec<u8>) {
    let mut sk = [0u8; 66];
    sk[65] = 3;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"api-boundary".to_vec();
    let sig = schnorr::sign(&msg, &sk, &[0u8; 32]).unwrap();
    (pk, sig, msg)
}

#[test]
fn secret_key_zero_and_n_are_rejected() {
    assert!(schnorr::pubkey_from_secret(&[0u8; 66]).is_none());
    assert!(schnorr::sign(b"m", &[0u8; 66], &[0u8; 32]).is_none());
    assert!(schnorr::pubkey_from_secret(&N).is_none());
    assert!(schnorr::sign(b"m", &N, &[0u8; 32]).is_none());
    let mut n1 = N;
    n1[65] -= 1;
    assert!(schnorr::pubkey_from_secret(&n1).is_some());
}

#[test]
fn verify_rejects_wrong_lengths_and_s_not_below_n() {
    let (pk, sig, msg) = valid_hashstone();
    assert!(schnorr::verify(&msg, &sig, &pk));
    assert!(!schnorr::verify(&msg, &sig[..131], &pk));
    assert!(!schnorr::verify(&msg, &sig, &pk[..65]));
    let mut long_sig = sig.to_vec();
    long_sig.push(0);
    assert!(!schnorr::verify(&msg, &long_sig, &pk));

    let mut s_eq_n = sig;
    s_eq_n[ELEMENT_SIZE..].copy_from_slice(&N);
    assert!(!schnorr::verify(&msg, &s_eq_n, &pk));

    let mut s_zero = sig;
    s_zero[ELEMENT_SIZE..].copy_from_slice(&[0u8; 66]);
    assert!(!schnorr::verify(&msg, &s_zero, &pk));
}

#[test]
fn packed66_reserved_bits_and_delving_odd_keys() {
    let (pk, sig, msg) = valid_hashstone();
    let mut reserved = pk;
    reserved[0] |= 0x04;
    assert!(!decode_packed66(&reserved));
    assert!(!schnorr::verify(&msg, &sig, &reserved));

    let mut xonly = pk;
    xonly[0] &= 0x01;
    assert!(delving::is_valid_pubkey(&xonly));
    assert!(!delving::verify(&msg, &sig, &xonly));
    assert!(!delving::is_valid_pubkey(&xonly[..65]));
}

#[test]
fn schemes_do_not_cross_verify() {
    let (pk, sig, msg) = valid_hashstone();
    assert!(schnorr::verify(&msg, &sig, &pk));
    let mut xonly = pk;
    xonly[0] &= 0x01;
    assert!(!delving::verify(&msg, &sig, &xonly));
}

#[test]
fn delving_rejects_bad_lengths_and_out_of_range_fields() {
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).unwrap();
    let v = vectors
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["valid"].as_bool() == Some(true))
        .expect("valid delving vector");
    let msg = hex::decode(v["msg"].as_str().unwrap()).unwrap();
    let sig = hex::decode(v["sig"].as_str().unwrap()).unwrap();
    let pk = hex::decode(v["pubkey"].as_str().unwrap()).unwrap();
    assert!(delving::verify(&msg, &sig, &pk));
    assert!(!delving::verify(&msg, &sig[..131], &pk));
    assert!(!delving::verify(&msg, &sig, &pk[..65]));
    assert!(!delving::is_valid_pubkey(&[0xff; 66]));

    let mut r_ge_p = sig.clone();
    r_ge_p[..66].fill(0xff);
    r_ge_p[0] = 0x01;
    assert!(!delving::verify(&msg, &r_ge_p, &pk));

    let mut s_eq_n = sig;
    s_eq_n[66..].copy_from_slice(&N);
    assert!(!delving::verify(&msg, &s_eq_n, &pk));
}

#[test]
fn empty_and_long_messages_roundtrip() {
    let mut sk = [0u8; 66];
    sk[65] = 7;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    for msg in [&b""[..], &[0x11; 1][..], &[0x22; 200][..]] {
        let sig = schnorr::sign(msg, &sk, &[0xa5; 32]).unwrap();
        assert_eq!(sig.len(), SIGNATURE_SIZE);
        assert!(schnorr::verify(msg, &sig, &pk));
        assert!(!schnorr::verify(b"nope", &sig, &pk));
    }
}
