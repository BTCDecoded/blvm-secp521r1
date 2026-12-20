//! Differential checks against the vendored bip-p521-schnorr reference.py.

use std::path::PathBuf;
use std::process::Command;

use blvm_secp521r1::schnorr;

fn oracle() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/hashstone_oracle.py")
}

fn hex_or_dash(bytes: &[u8]) -> String {
    if bytes.is_empty() {
        "-".to_string()
    } else {
        hex::encode(bytes)
    }
}

fn run_oracle(args: &[&str]) -> String {
    let out = Command::new("python3")
        .arg(oracle())
        .args(args)
        .output()
        .expect("python3 must be installed for the Hashstone differential suite");
    assert!(
        out.status.success(),
        "oracle failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap().trim().to_string()
}

fn parse_csv_line(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' => {
                if in_quotes && chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = !in_quotes;
                }
            }
            ',' if !in_quotes => fields.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    fields.push(cur);
    fields
}

#[test]
fn official_vectors_match_reference_verify_and_sign() {
    let raw = include_str!("data/p521_schnorr_vectors.csv");
    let mut rows = raw.lines();
    rows.next();
    let mut count = 0usize;
    for line in rows {
        if line.trim().is_empty() {
            continue;
        }
        let fields = parse_csv_line(line);
        let seckey = fields[1].clone();
        let pubkey = fields[2].clone();
        let aux = if fields[3].is_empty() {
            "00".repeat(32)
        } else {
            fields[3].clone()
        };
        let message = if fields[4].is_empty() {
            "-".to_string()
        } else {
            fields[4].clone()
        };
        let signature = fields[5].clone();
        let expect_valid = fields[6].eq_ignore_ascii_case("TRUE");

        let ref_ok = run_oracle(&["verify", &message, &pubkey, &signature]);
        assert_eq!(
            ref_ok,
            if expect_valid { "true" } else { "false" },
            "reference verify vector {count}"
        );

        let msg = if fields[4].is_empty() {
            Vec::new()
        } else {
            hex::decode(&fields[4]).unwrap()
        };
        let pk = hex::decode(&pubkey).unwrap();
        let sig = hex::decode(&signature).unwrap();
        assert_eq!(
            schnorr::verify(&msg, &sig, &pk),
            expect_valid,
            "crate verify vector {count}"
        );

        if expect_valid && seckey.len() == 132 {
            let ref_pk = run_oracle(&["pubkey", &seckey]);
            assert_eq!(
                ref_pk,
                pubkey.to_ascii_lowercase(),
                "reference pubkey vector {count}"
            );
            let ref_sig = run_oracle(&["sign", &message, &seckey, &aux]);
            assert_eq!(
                ref_sig,
                signature.to_ascii_lowercase(),
                "reference sign vector {count}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 19);
}

#[test]
fn crate_and_reference_agree_on_fresh_keys() {
    let aux = [0xa5u8; 32];
    for i in 1u8..=8 {
        let mut sk = [0u8; 66];
        sk[64] = i;
        sk[65] = 0x3c ^ i;
        let msg = vec![i; (i as usize) * 3];
        let pk = schnorr::pubkey_from_secret(&sk).unwrap();
        let sig = schnorr::sign(&msg, &sk, &aux).unwrap();

        let ref_pk = run_oracle(&["pubkey", &hex::encode(sk)]);
        assert_eq!(ref_pk, hex::encode(pk), "pubkey i={i}");

        let ref_sig = run_oracle(&[
            "sign",
            &hex_or_dash(&msg),
            &hex::encode(sk),
            &hex::encode(aux),
        ]);
        assert_eq!(ref_sig, hex::encode(sig), "sign i={i}");

        assert_eq!(
            run_oracle(&[
                "verify",
                &hex_or_dash(&msg),
                &hex::encode(pk),
                &hex::encode(sig)
            ]),
            "true"
        );

        let mut bad = sig;
        bad[80] ^= 1;
        assert!(!schnorr::verify(&msg, &bad, &pk));
        assert_eq!(
            run_oracle(&[
                "verify",
                &hex_or_dash(&msg),
                &hex::encode(pk),
                &hex::encode(bad)
            ]),
            "false"
        );
    }
}

#[test]
fn secret_key_one_matches_reference() {
    let mut sk = [0u8; 66];
    sk[65] = 1;
    let aux = [0u8; 32];
    let msg = b"sk-one";
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let sig = schnorr::sign(msg, &sk, &aux).unwrap();
    assert_eq!(run_oracle(&["pubkey", &hex::encode(sk)]), hex::encode(pk));
    assert_eq!(
        run_oracle(&[
            "sign",
            &hex::encode(msg),
            &hex::encode(sk),
            &hex::encode(aux)
        ]),
        hex::encode(sig)
    );
    assert!(schnorr::verify(msg, &sig, &pk));
}

#[test]
fn secret_key_n_minus_one_matches_reference() {
    let sk = [
        0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
        0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
        0xff, 0xff, 0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01,
        0x48, 0xf7, 0x09, 0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f,
        0xb7, 0x1e, 0x91, 0x38, 0x64, 0x08,
    ];
    let aux = [0xffu8; 32];
    let msg: &[u8] = b"";
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let sig = schnorr::sign(msg, &sk, &aux).unwrap();
    assert_eq!(run_oracle(&["pubkey", &hex::encode(sk)]), hex::encode(pk));
    assert_eq!(
        run_oracle(&["sign", "-", &hex::encode(sk), &hex::encode(aux)]),
        hex::encode(sig)
    );
    assert!(schnorr::verify(msg, &sig, &pk));
}

#[test]
fn vendored_reference_self_check_prints_ok() {
    let out = Command::new("python3")
        .arg(PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/hashstone_reference.py"))
        .output()
        .expect("python3");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(String::from_utf8(out.stdout).unwrap().trim(), "ok");
}
