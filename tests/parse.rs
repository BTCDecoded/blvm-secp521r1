//! Constructed parse and mutation rejects on live Hashstone and Delving signatures.

use blvm_secp521r1::delving;
use blvm_secp521r1::encoding::decode_packed66;
use blvm_secp521r1::schnorr;

const N: [u8; 66] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09,
];

fn hashstone_fixture() -> ([u8; 66], [u8; 132], Vec<u8>) {
    let mut sk = [0u8; 66];
    sk[65] = 3;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"parse-hashstone".to_vec();
    let sig = schnorr::sign(&msg, &sk, &[0u8; 32]).unwrap();
    (pk, sig, msg)
}

fn delving_fixture() -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).unwrap();
    let v = vectors
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["valid"].as_bool() == Some(true))
        .unwrap();
    (
        hex::decode(v["msg"].as_str().unwrap()).unwrap(),
        hex::decode(v["sig"].as_str().unwrap()).unwrap(),
        hex::decode(v["pubkey"].as_str().unwrap()).unwrap(),
    )
}

#[test]
fn hashstone_sign_is_deterministic_for_fixed_aux() {
    let mut sk = [0u8; 66];
    sk[65] = 5;
    let a = schnorr::sign(b"det", &sk, &[0x11; 32]).unwrap();
    let b = schnorr::sign(b"det", &sk, &[0x11; 32]).unwrap();
    assert_eq!(a, b);
}

#[test]
fn hashstone_rejects_wrong_key_and_mutated_signature_bytes() {
    let (pk, sig, msg) = hashstone_fixture();
    assert!(schnorr::verify(&msg, &sig, &pk));

    let mut other_sk = [0u8; 66];
    other_sk[65] = 4;
    let other_pk = schnorr::pubkey_from_secret(&other_sk).unwrap();
    assert!(!schnorr::verify(&msg, &sig, &other_pk));

    for i in [0usize, 1, 32, 65, 66, 67, 100, 131] {
        let mut bad = sig;
        bad[i] ^= 1;
        assert!(
            !schnorr::verify(&msg, &bad, &pk),
            "mutated signature byte {i} must fail"
        );
    }
}

#[test]
fn hashstone_rejects_r_and_pubkey_encoding_faults() {
    let (pk, sig, msg) = hashstone_fixture();

    let mut flipped_pk = pk;
    flipped_pk[0] ^= 0x80;
    assert!(decode_packed66(&flipped_pk));
    assert!(!schnorr::verify(&msg, &sig, &flipped_pk));

    let mut flipped_r = sig;
    flipped_r[0] ^= 0x80;
    assert!(!schnorr::verify(&msg, &flipped_r, &pk));

    let mut reserved_r = sig;
    reserved_r[0] |= 0x02;
    assert!(!schnorr::verify(&msg, &reserved_r, &pk));

    let mut r_eq_p = sig;
    r_eq_p[..66].fill(0xff);
    r_eq_p[0] = 0x01;
    assert!(!schnorr::verify(&msg, &r_eq_p, &pk));

    let mut pk_eq_p = pk;
    pk_eq_p.fill(0xff);
    pk_eq_p[0] = 0x01;
    assert!(!decode_packed66(&pk_eq_p));
    assert!(!schnorr::verify(&msg, &sig, &pk_eq_p));
}

#[test]
fn hashstone_rejects_s_plus_n_truncated() {
    let (pk, sig, msg) = hashstone_fixture();
    let mut s_plus_n = sig;
    let mut carry = 0u16;
    for i in (0..66).rev() {
        let sum = s_plus_n[66 + i] as u16 + N[i] as u16 + carry;
        s_plus_n[66 + i] = sum as u8;
        carry = sum >> 8;
    }
    assert!(!schnorr::verify(&msg, &s_plus_n, &pk));
}

#[test]
fn delving_rejects_odd_r_s_zero_and_mutated_bytes() {
    let (msg, sig, pk) = delving_fixture();
    assert!(delving::verify(&msg, &sig, &pk));
    assert!(delving::is_valid_pubkey(&pk));

    for i in [0usize, 1, 32, 65, 66, 67, 100, 131] {
        let mut bad = sig.clone();
        bad[i] ^= 1;
        assert!(
            !delving::verify(&msg, &bad, &pk),
            "delving mutated signature byte {i} must fail"
        );
    }

    let mut s_zero = sig.clone();
    s_zero[66..].fill(0);
    assert!(!delving::verify(&msg, &s_zero, &pk));

    let mut r_zero = sig.clone();
    r_zero[..66].fill(0);
    assert!(!delving::verify(&msg, &r_zero, &pk));

    let mut high_pk = pk.clone();
    high_pk[0] |= 0x80;
    assert!(!delving::is_valid_pubkey(&high_pk));
    assert!(!delving::verify(&msg, &sig, &high_pk));

    let mut other_pk = pk.clone();
    other_pk[65] ^= 1;
    assert!(!delving::verify(&msg, &sig, &other_pk));
}

#[test]
fn packed66_x_zero_is_accepted_as_a_curve_point() {
    let zero = [0u8; 66];
    assert!(decode_packed66(&zero));
    let mut odd = zero;
    odd[0] = 0x80;
    assert!(decode_packed66(&odd));
    assert!(delving::is_valid_pubkey(&zero));
}
