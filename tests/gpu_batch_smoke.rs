//! GPU batch verify smoke tests. Skip cleanly when no NVIDIA device / driver
//! is available.

use blvm_secp521r1::gpu::{
    gpu_available, try_delving_verify_batch_ungated, try_hashstone_verify_batch_ungated,
};
use blvm_secp521r1::{delving, schnorr};

fn skip_without_gpu() -> bool {
    if gpu_available() {
        false
    } else {
        eprintln!("skip: P-521 CUDA context unavailable");
        true
    }
}

#[test]
fn hashstone_gpu_matches_cpu_and_rejects_mutation() {
    if skip_without_gpu() {
        return;
    }
    let n = 8usize;
    let mut msgs_owned = Vec::with_capacity(n);
    let mut sigs_owned = Vec::with_capacity(n);
    let mut pks_owned = Vec::with_capacity(n);
    let aux = [0u8; 32];
    for i in 0..n {
        let mut sk = [0u8; 66];
        sk[65] = (i as u8).saturating_add(1);
        let pk = schnorr::pubkey_from_secret(&sk).expect("pk");
        let msg = vec![i as u8; 16 + i];
        let sig = schnorr::sign(&msg, &sk, &aux).expect("sign");
        msgs_owned.push(msg);
        sigs_owned.push(sig);
        pks_owned.push(pk);
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();

    let gpu = try_hashstone_verify_batch_ungated(&msgs, &sigs, &pks).expect("gpu hashstone");
    let cpu: Vec<bool> = (0..n)
        .map(|i| schnorr::verify(msgs[i], sigs[i], pks[i]))
        .collect();
    assert_eq!(gpu, cpu);
    assert!(gpu.iter().all(|&ok| ok));

    sigs_owned[3][90] ^= 1;
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let gpu_mixed = try_hashstone_verify_batch_ungated(&msgs, &sigs, &pks).expect("gpu mixed");
    assert!(!gpu_mixed[3]);
    assert_eq!(gpu_mixed.iter().filter(|&&ok| ok).count(), n - 1);
}

#[test]
fn delving_gpu_matches_cpu_official_vectors() {
    if skip_without_gpu() {
        return;
    }
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).expect("json");
    let mut msgs_owned = Vec::new();
    let mut sigs_owned = Vec::new();
    let mut pks_owned = Vec::new();
    let mut expect = Vec::new();
    for v in vectors.as_array().unwrap() {
        msgs_owned.push(hex::decode(v["msg"].as_str().unwrap()).unwrap());
        sigs_owned.push(hex::decode(v["sig"].as_str().unwrap()).unwrap());
        pks_owned.push(hex::decode(v["pubkey"].as_str().unwrap()).unwrap());
        expect.push(v["valid"].as_bool().unwrap());
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();
    let gpu = try_delving_verify_batch_ungated(&msgs, &sigs, &pks).expect("gpu delving");
    let cpu: Vec<bool> = (0..msgs.len())
        .map(|i| delving::verify(msgs[i], sigs[i], pks[i]))
        .collect();
    assert_eq!(cpu, expect);
    assert_eq!(gpu, cpu);
}

#[test]
fn hashstone_and_delving_gpu_do_not_cross_verify() {
    if skip_without_gpu() {
        return;
    }
    let mut sk = [0u8; 66];
    sk[65] = 3;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"cross";
    let sig = schnorr::sign(msg, &sk, &[0u8; 32]).unwrap();
    let mut xonly = pk;
    xonly[0] &= 0x01;
    let msgs = [msg.as_slice()];
    let sigs = [sig.as_slice()];
    let hash_pks = [pk.as_slice()];
    let delv_pks = [xonly.as_slice()];
    let h = try_hashstone_verify_batch_ungated(&msgs, &sigs, &hash_pks).unwrap();
    let d = try_delving_verify_batch_ungated(&msgs, &sigs, &delv_pks).unwrap();
    assert_eq!(h, vec![true]);
    assert_eq!(d, vec![false]);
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
fn hashstone_gpu_matches_cpu_official_vectors() {
    if skip_without_gpu() {
        return;
    }
    let raw = include_str!("data/p521_schnorr_vectors.csv");
    let mut msgs_owned = Vec::new();
    let mut sigs_owned = Vec::new();
    let mut pks_owned = Vec::new();
    let mut expect = Vec::new();
    for line in raw.lines().skip(1) {
        if line.trim().is_empty() {
            continue;
        }
        let fields = parse_csv_line(line);
        let decode = |s: &str| {
            if s.is_empty() {
                Vec::new()
            } else {
                hex::decode(s).expect("hex")
            }
        };
        pks_owned.push(decode(&fields[2]));
        msgs_owned.push(decode(&fields[4]));
        sigs_owned.push(decode(&fields[5]));
        expect.push(fields[6].eq_ignore_ascii_case("TRUE"));
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();
    let gpu = try_hashstone_verify_batch_ungated(&msgs, &sigs, &pks).expect("gpu hashstone csv");
    let cpu: Vec<bool> = (0..msgs.len())
        .map(|i| schnorr::verify(msgs[i], sigs[i], pks[i]))
        .collect();
    assert_eq!(cpu, expect);
    assert_eq!(gpu, cpu);
}

#[test]
fn delving_verify_batch_matches_cpu_above_floor() {
    if skip_without_gpu() {
        return;
    }
    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: serde_json::Value = serde_json::from_str(raw).expect("json");
    let valid: Vec<&serde_json::Value> = vectors
        .as_array()
        .unwrap()
        .iter()
        .filter(|v| v["valid"].as_bool() == Some(true))
        .collect();
    assert!(!valid.is_empty());
    let n = blvm_secp521r1::gpu::GPU_BATCH_MIN;
    let mut msgs_owned = Vec::with_capacity(n);
    let mut sigs_owned = Vec::with_capacity(n);
    let mut pks_owned = Vec::with_capacity(n);
    for i in 0..n {
        let v = valid[i % valid.len()];
        msgs_owned.push(hex::decode(v["msg"].as_str().unwrap()).unwrap());
        sigs_owned.push(hex::decode(v["sig"].as_str().unwrap()).unwrap());
        pks_owned.push(hex::decode(v["pubkey"].as_str().unwrap()).unwrap());
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();
    assert!(delving::verify_batch(&msgs, &sigs, &pks));
    let gpu = try_delving_verify_batch_ungated(&msgs, &sigs, &pks).unwrap();
    assert!(gpu.iter().all(|&ok| ok));
}

#[test]
fn hashstone_verify_batch_uses_gpu_above_floor() {
    if skip_without_gpu() {
        return;
    }
    let n = blvm_secp521r1::gpu::GPU_BATCH_MIN;
    let mut msgs_owned = Vec::with_capacity(n);
    let mut sigs_owned = Vec::with_capacity(n);
    let mut pks_owned = Vec::with_capacity(n);
    let aux = [0u8; 32];
    for i in 0..n {
        let mut sk = [0u8; 66];
        sk[64] = (i / 256) as u8;
        sk[65] = (i % 256) as u8;
        if sk == [0u8; 66] {
            sk[65] = 1;
        }
        let pk = schnorr::pubkey_from_secret(&sk).expect("pk");
        let msg = vec![(i % 251) as u8; 32];
        let sig = schnorr::sign(&msg, &sk, &aux).expect("sign");
        msgs_owned.push(msg);
        sigs_owned.push(sig);
        pks_owned.push(pk);
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();
    assert!(schnorr::verify_batch(&msgs, &sigs, &pks));
    sigs_owned[11][90] ^= 1;
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    assert!(!schnorr::verify_batch(&msgs, &sigs, &pks));
    let results = schnorr::verify_batch_results(&msgs, &sigs, &pks);
    assert!(!results[11]);
    assert_eq!(results.iter().filter(|&&ok| ok).count(), n - 1);
}

#[test]
fn hashstone_gpu_matches_cpu_on_official_csv_shape() {
    if skip_without_gpu() {
        return;
    }
    // One generated valid signature plus a reserved-bit encoding fault.
    let mut sk = [0u8; 66];
    sk[65] = 7;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"";
    let sig = schnorr::sign(msg, &sk, &[1u8; 32]).unwrap();
    let mut bad = sig;
    bad[0] |= 0x02;
    let msgs = [msg.as_slice(), msg.as_slice()];
    let sigs = [sig.as_slice(), bad.as_slice()];
    let pks = [pk.as_slice(), pk.as_slice()];
    let gpu = try_hashstone_verify_batch_ungated(&msgs, &sigs, &pks).unwrap();
    assert_eq!(gpu, vec![true, false]);
    assert!(schnorr::verify(msg, &sig, &pk));
    assert!(!schnorr::verify(msg, &bad, &pk));
}
