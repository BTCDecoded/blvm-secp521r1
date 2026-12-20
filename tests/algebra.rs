//! Property tests for Hashstone sign/verify and Delving rejection.

use blvm_secp521r1::delving;
use blvm_secp521r1::schnorr;
use proptest::prelude::*;

fn valid_seckey(mut bytes: [u8; 66]) -> [u8; 66] {
    // `n` starts with 0x01, so a clear high byte is always in `0..n`.
    bytes[0] = 0;
    if bytes.iter().all(|&b| b == 0) {
        bytes[65] = 1;
    }
    bytes
}

#[test]
fn delving_valid_vector_rejects_mutated_message() {
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).unwrap();
    let v = vectors
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["valid"].as_bool() == Some(true))
        .expect("valid delving vector");
    let mut msg = hex::decode(v["msg"].as_str().unwrap()).unwrap();
    let sig = hex::decode(v["sig"].as_str().unwrap()).unwrap();
    let pk = hex::decode(v["pubkey"].as_str().unwrap()).unwrap();
    assert!(delving::verify(&msg, &sig, &pk));
    if msg.is_empty() {
        msg.push(1);
    } else {
        msg[0] ^= 1;
    }
    assert!(!delving::verify(&msg, &sig, &pk));
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn hashstone_sign_verify_roundtrip(seed in any::<[u8; 66]>(), msg in prop::collection::vec(any::<u8>(), 0..80), aux in any::<[u8; 32]>()) {
        let sk = valid_seckey(seed);
        let pk = schnorr::pubkey_from_secret(&sk).expect("reduced seckey");
        let sig = schnorr::sign(&msg, &sk, &aux).expect("sign");
        prop_assert!(schnorr::verify(&msg, &sig, &pk));
        let mut xonly = pk;
        xonly[0] &= 0x01;
        prop_assert!(!delving::verify(&msg, &sig, &xonly));
        if !msg.is_empty() {
            let mut bad = msg.clone();
            bad[0] ^= 1;
            prop_assert!(!schnorr::verify(&bad, &sig, &pk));
        }
    }
}
