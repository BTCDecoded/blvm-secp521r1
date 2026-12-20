//! Pin the vendored official files so a silent vector swap fails the suite.

use sha2::{Digest, Sha256};

fn sha256_hex(bytes: &[u8]) -> String {
    hex::encode(Sha256::digest(bytes))
}

#[test]
fn official_hashstone_csv_is_the_pinned_file() {
    let raw = include_bytes!("data/p521_schnorr_vectors.csv");
    assert_eq!(
        sha256_hex(raw),
        "7a8be2e7eb2e11489282696bf7a7e332ca7c255bac942debf3c8cb4c6b1bef32"
    );
    let text = std::str::from_utf8(raw).unwrap();
    assert_eq!(text.lines().filter(|l| !l.trim().is_empty()).count(), 20);
}

#[test]
fn official_delving_json_is_the_pinned_file() {
    let raw = include_bytes!("data/p521_schnorr_vectors.json");
    assert_eq!(
        sha256_hex(raw),
        "c8ebfd879fe49fa59d124d576483df552bdea61f198f93dbb9960b4e4e69a440"
    );
    let vectors: serde_json::Value = serde_json::from_slice(raw).unwrap();
    assert_eq!(vectors.as_array().unwrap().len(), 64);
}

#[test]
fn vendored_hashstone_reference_is_the_pinned_file() {
    let raw = include_bytes!("data/hashstone_reference.py");
    assert_eq!(
        sha256_hex(raw),
        "1d6673efa7f49128c8c6e2bcd39f010b362c3a06c77b77bb55918d7fa6209f33"
    );
}
