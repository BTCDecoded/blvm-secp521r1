//! Boundary keys, encodings, and crate constants that the official files do not
//! exhaust on their own.

use blvm_secp521r1::delving;
use blvm_secp521r1::encoding::decode_packed66;
use blvm_secp521r1::schnorr;
use blvm_secp521r1::{ELEMENT_SIZE, PUBKEY_SIZE, SIGNATURE_SIZE, TAPSCRIPT_KEY_VERSION};

const N_MINUS_1: [u8; 66] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x08,
];

#[test]
fn crate_constants_match_hashstone_sizes() {
    assert_eq!(ELEMENT_SIZE, 66);
    assert_eq!(PUBKEY_SIZE, 66);
    assert_eq!(SIGNATURE_SIZE, 132);
    assert_eq!(TAPSCRIPT_KEY_VERSION, 0x04);
}

#[test]
fn secret_key_one_signs_and_verifies() {
    let mut sk = [0u8; 66];
    sk[65] = 1;
    let pk = schnorr::pubkey_from_secret(&sk).expect("G");
    assert!(decode_packed66(&pk));
    let sig = schnorr::sign(b"one", &sk, &[0u8; 32]).expect("sign sk=1");
    assert!(schnorr::verify(b"one", &sig, &pk));
    assert!(!schnorr::verify(b"two", &sig, &pk));
}

#[test]
fn secret_key_n_minus_one_signs_and_verifies() {
    let pk = schnorr::pubkey_from_secret(&N_MINUS_1).expect("n-1");
    assert_eq!(pk[0] & 0x80, 0x80, "(n-1)G has odd Y");
    let sig = schnorr::sign(b"", &N_MINUS_1, &[0xff; 32]).expect("sign n-1");
    assert!(schnorr::verify(b"", &sig, &pk));
}

#[test]
fn empty_inputs_are_rejected() {
    assert!(!schnorr::verify(b"m", &[], &[]));
    assert!(!delving::verify(b"m", &[], &[]));
    assert!(!delving::is_valid_pubkey(&[]));
    assert!(!decode_packed66(&[]));
}

#[test]
fn hashstone_and_delving_reject_each_others_valid_signatures() {
    let raw_csv = include_str!("data/p521_schnorr_vectors.csv");
    let line = raw_csv.lines().nth(1).unwrap();
    let pk_hex = line.split(',').nth(2).unwrap();
    let msg_hex = line.split(',').nth(4).unwrap();
    let sig_hex = line.split(',').nth(5).unwrap();
    let pk = hex::decode(pk_hex).unwrap();
    let msg = hex::decode(msg_hex).unwrap();
    let sig = hex::decode(sig_hex).unwrap();
    assert!(schnorr::verify(&msg, &sig, &pk));
    assert!(!delving::verify(&msg, &sig, &pk));

    let raw_json = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw_json).unwrap();
    let v = vectors
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["valid"].as_bool() == Some(true))
        .unwrap();
    let pk = hex::decode(v["pubkey"].as_str().unwrap()).unwrap();
    let msg = hex::decode(v["msg"].as_str().unwrap()).unwrap();
    let sig = hex::decode(v["sig"].as_str().unwrap()).unwrap();
    assert!(delving::verify(&msg, &sig, &pk));
    assert!(!schnorr::verify(&msg, &sig, &pk));
}
