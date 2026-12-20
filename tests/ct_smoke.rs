//! Differential smoke checks for secret-path APIs. Not a dudect substitute.

use blvm_secp521r1::schnorr;
use sha2::{Digest, Sha512};

fn key_from_seed(seed: u64) -> Option<[u8; 66]> {
    let h = Sha512::digest(seed.to_le_bytes());
    let mut sk = [0u8; 66];
    sk[2..].copy_from_slice(&h);
    schnorr::pubkey_from_secret(&sk).map(|_| sk)
}

#[test]
fn secret_paths_fixed_vs_hashed_scalars() {
    let aux = [0u8; 32];
    for i in 0u64..32 {
        let sk = key_from_seed(i).expect("nonzero reduced key");
        let pk = schnorr::pubkey_from_secret(&sk).unwrap();
        let msg = Sha512::digest((i + 100).to_le_bytes());
        let sig = schnorr::sign(&msg, &sk, &aux).expect("sign");
        assert!(schnorr::verify(&msg, &sig, &pk));
        let mut other = msg;
        other[0] ^= 1;
        assert!(!schnorr::verify(&other, &sig, &pk));
    }
}

#[test]
fn aux_changes_signature_but_not_verification() {
    let mut sk = [0u8; 66];
    sk[65] = 9;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"aux-smoke";
    let sig0 = schnorr::sign(msg, &sk, &[0u8; 32]).unwrap();
    let sig1 = schnorr::sign(msg, &sk, &[1u8; 32]).unwrap();
    assert_ne!(sig0, sig1);
    assert!(schnorr::verify(msg, &sig0, &pk));
    assert!(schnorr::verify(msg, &sig1, &pk));
}
