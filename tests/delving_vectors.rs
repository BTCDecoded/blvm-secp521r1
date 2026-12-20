//! Official Delving / SHRINCSnet P-521 Schnorr vectors.

use blvm_secp521r1::delving;
use serde::Deserialize;

#[derive(Deserialize)]
struct Vector {
    pubkey: String,
    msg: String,
    sig: String,
    valid: bool,
    comment: String,
}

#[test]
fn official_delving_vectors() {
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: Vec<Vector> = serde_json::from_str(raw).expect("json");
    assert_eq!(vectors.len(), 64);
    for (i, v) in vectors.iter().enumerate() {
        let pk = hex::decode(&v.pubkey).expect("pk");
        let msg = hex::decode(&v.msg).expect("msg");
        let sig = hex::decode(&v.sig).expect("sig");
        let ok = delving::verify(&msg, &sig, &pk);
        assert_eq!(ok, v.valid, "delving vector {i} ({})", v.comment);
        if v.valid {
            assert!(
                !blvm_secp521r1::schnorr::verify(&msg, &sig, &pk),
                "Hashstone verifier accepted Delving vector {i}"
            );
        }
    }
}
