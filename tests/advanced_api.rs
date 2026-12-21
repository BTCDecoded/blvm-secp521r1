//! Integration tests for SigningKey, prepared Verifier, Pippenger batch
//! verification & bisection, key tweaking, SEC1 conversions, Delving key
//! derivation/batching, and constant-time ECDH.

use blvm_secp521r1::delving;
use blvm_secp521r1::ecdh;
use blvm_secp521r1::encoding;
use blvm_secp521r1::schnorr;

fn make_sk(seed: u8) -> [u8; 66] {
    let mut sk = [0u8; 66];
    sk[1] = seed.wrapping_mul(37).wrapping_add(1);
    sk[20] = seed.wrapping_mul(91);
    sk[45] = seed.wrapping_mul(17);
    sk[65] = seed.wrapping_add(1);
    sk
}

#[test]
fn signing_key_matches_stateless_sign_and_tweak() {
    let sk = make_sk(7);
    let aux = [0x42u8; 32];
    let msg = b"signing-key-test";

    let key = schnorr::SigningKey::from_bytes(&sk).unwrap();
    assert_eq!(key.public_key(), &schnorr::pubkey_from_secret(&sk).unwrap());

    let sig_key = key.sign(msg, &aux).unwrap();
    let sig_raw = schnorr::sign(msg, &sk, &aux).unwrap();
    assert_eq!(sig_key, sig_raw);
    assert!(schnorr::verify(msg, &sig_key, key.public_key()));

    // Taproot / HD scalar tweaking: pubkey(d + t) == pubkey(d) + t*G.
    let tweak = make_sk(99);
    let tweaked_sk = schnorr::tweak_seckey(&sk, &tweak).unwrap();
    let tweaked_pk_from_sk = schnorr::pubkey_from_secret(&tweaked_sk).unwrap();
    let tweaked_pk_from_pk = schnorr::tweak_pubkey(key.public_key(), &tweak).unwrap();
    assert_eq!(tweaked_pk_from_sk, tweaked_pk_from_pk);

    let tweaked_key = key.tweak_add(&tweak).unwrap();
    assert_eq!(tweaked_key.public_key(), &tweaked_pk_from_pk);
    let sig_tw = tweaked_key.sign(msg, &aux).unwrap();
    assert!(schnorr::verify(msg, &sig_tw, &tweaked_pk_from_pk));
}

#[test]
fn hashstone_prepared_verifier_matches_stateless() {
    let sk = make_sk(11);
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let verifier = schnorr::Verifier::from_pubkey(&pk).unwrap();
    assert_eq!(verifier.pubkey(), &pk);

    for i in 0u8..16 {
        let msg = [i; 48];
        let sig = schnorr::sign(&msg, &sk, &[i; 32]).unwrap();
        assert!(verifier.verify(&msg, &sig));
        let mut bad_sig = sig;
        bad_sig[100] ^= 1;
        assert!(!verifier.verify(&msg, &bad_sig));
        let mut bad_msg = msg;
        bad_msg[0] ^= 1;
        assert!(!verifier.verify(&bad_msg, &sig));
    }

    let mut invalid_pk = pk;
    invalid_pk[0] |= 0x04;
    assert!(schnorr::Verifier::from_pubkey(&invalid_pk).is_none());
}

#[test]
fn hashstone_batch_verify_and_bisection() {
    // Empty and single batches.
    assert!(schnorr::verify_batch(&[], &[], &[]));
    assert!(!schnorr::verify_batch(&[b"a"], &[], &[]));

    // Build 20 signatures including repeated pubkeys (tests BTreeMap dedup).
    let n = 20usize;
    let mut pks = Vec::with_capacity(n);
    let mut sigs = Vec::with_capacity(n);
    let mut msgs = Vec::with_capacity(n);
    for i in 0..n {
        let sk = make_sk((i % 7) as u8);
        let pk = schnorr::pubkey_from_secret(&sk).unwrap();
        let msg = format!("hashstone-batch-{i}").into_bytes();
        let sig = schnorr::sign(&msg, &sk, &[i as u8; 32]).unwrap();
        pks.push(pk);
        sigs.push(sig);
        msgs.push(msg);
    }

    let pk_refs: Vec<&[u8]> = pks.iter().map(|p| p.as_slice()).collect();
    let sig_refs: Vec<&[u8]> = sigs.iter().map(|s| s.as_slice()).collect();
    let msg_refs: Vec<&[u8]> = msgs.iter().map(|m| m.as_slice()).collect();

    assert!(schnorr::verify_batch(&msg_refs, &sig_refs, &pk_refs));
    assert!(schnorr::verify_batch_with_seed(
        &msg_refs,
        &sig_refs,
        &pk_refs,
        &[0xab; 32]
    ));
    assert_eq!(
        schnorr::verify_batch_results(&msg_refs, &sig_refs, &pk_refs),
        vec![true; n]
    );

    // Corrupt two indices (index 3 and index 17) and verify batch rejects and bisection pinpoints.
    sigs[3][131] ^= 0x01;
    sigs[17][20] ^= 0x80;
    let sig_refs_bad: Vec<&[u8]> = sigs.iter().map(|s| s.as_slice()).collect();
    assert!(!schnorr::verify_batch(&msg_refs, &sig_refs_bad, &pk_refs));

    let res = schnorr::verify_batch_results(&msg_refs, &sig_refs_bad, &pk_refs);
    for (i, &ok) in res.iter().enumerate() {
        assert_eq!(ok, i != 3 && i != 17, "index {i}");
    }
}

#[test]
fn delving_pubkey_verifier_and_batch_on_official_vectors() {
    // Secret key 1 -> G.x.
    let mut sk1 = [0u8; 66];
    sk1[65] = 1;
    let pk1 = delving::pubkey_from_secret(&sk1).unwrap();
    assert!(delving::is_valid_pubkey(&pk1));
    assert!(delving::pubkey_from_secret(&[0u8; 66]).is_none());

    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).unwrap();
    let arr = vectors.as_array().unwrap();

    let mut msgs = Vec::new();
    let mut sigs = Vec::new();
    let mut pks = Vec::new();
    let mut expected = Vec::new();

    for v in arr {
        msgs.push(hex::decode(v["msg"].as_str().unwrap()).unwrap());
        sigs.push(hex::decode(v["sig"].as_str().unwrap()).unwrap());
        pks.push(hex::decode(v["pubkey"].as_str().unwrap()).unwrap());
        expected.push(v["valid"].as_bool().unwrap());
    }

    // Verify every valid vector with prepared Verifier and batch verify.
    let mut valid_msgs = Vec::new();
    let mut valid_sigs = Vec::new();
    let mut valid_pks = Vec::new();
    for i in 0..arr.len() {
        if expected[i] {
            let ver = delving::Verifier::from_pubkey(&pks[i]).unwrap();
            assert!(ver.verify(&msgs[i], &sigs[i]), "delving verifier #{i}");
            valid_msgs.push(msgs[i].as_slice());
            valid_sigs.push(sigs[i].as_slice());
            valid_pks.push(pks[i].as_slice());
        }
    }
    assert!(valid_msgs.len() >= 10);
    assert!(delving::verify_batch(&valid_msgs, &valid_sigs, &valid_pks));
    assert!(delving::verify_batch_with_seed(
        &valid_msgs,
        &valid_sigs,
        &valid_pks,
        &[0x77; 32]
    ));

    // Full mixed vector set (valid + invalid) must reject as a batch and pinpoint exact results.
    let all_msgs: Vec<&[u8]> = msgs.iter().map(|m| m.as_slice()).collect();
    let all_sigs: Vec<&[u8]> = sigs.iter().map(|s| s.as_slice()).collect();
    let all_pks: Vec<&[u8]> = pks.iter().map(|p| p.as_slice()).collect();
    assert!(!delving::verify_batch(&all_msgs, &all_sigs, &all_pks));
    assert_eq!(
        delving::verify_batch_results(&all_msgs, &all_sigs, &all_pks),
        expected
    );
}

#[test]
fn encoding_sec1_and_ecdh_integration() {
    let sk_a = make_sk(3);
    let sk_b = make_sk(19);
    assert!(encoding::is_valid_seckey(&sk_a));
    assert!(!encoding::is_valid_seckey(&[0u8; 66]));

    let pk_a = schnorr::pubkey_from_secret(&sk_a).unwrap();
    let pk_b = schnorr::pubkey_from_secret(&sk_b).unwrap();

    let sec1_c = encoding::packed66_to_sec1_compressed(&pk_a).unwrap();
    assert_eq!(
        encoding::sec1_compressed_to_packed66(&sec1_c).unwrap(),
        pk_a
    );
    let sec1_u = encoding::packed66_to_sec1_uncompressed(&pk_a).unwrap();
    assert_eq!(
        encoding::sec1_uncompressed_to_packed66(&sec1_u).unwrap(),
        pk_a
    );

    let s1 = ecdh::shared_secret_x(&sk_a, &pk_b).unwrap();
    let s2 = ecdh::shared_secret_x(&sk_b, &pk_a).unwrap();
    assert_eq!(s1, s2);
}
