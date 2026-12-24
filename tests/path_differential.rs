//! IFMA vs portable vs reference verifiers. Accept/reject must match.
//!
//! Default case count is 2_000 so CI stays short. Zeus hardening sets
//! `BLVM_P521_DIFF_CASES=10000000`.

use blvm_secp521r1::delving;
use blvm_secp521r1::schnorr;
use blvm_secp521r1::testing::{
    self, delving_sign, generator_packed, mul_generator_packed, negate_packed66, verify_equation,
};
use serde::Deserialize;

const N: [u8; 66] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b, 0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09,
    0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c, 0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38,
    0x64, 0x09,
];

const P_MINUS_1: [u8; 66] = [
    0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
    0xff, 0xfe,
];

#[cfg(p521_have_r7)]
unsafe extern "C" {
    fn blvm_r7_init();
    fn blvm_r7_hashstone_verify(
        pk: *const u8,
        msg: *const u8,
        msglen: usize,
        sig: *const u8,
    ) -> i32;
}

#[cfg(p521_have_r1)]
unsafe extern "C" {
    fn blvm_r1_delving_verify(pk: *const u8, msg: *const u8, msglen: usize, sig: *const u8) -> i32;
}

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed | 1)
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn fill(&mut self, out: &mut [u8]) {
        for chunk in out.chunks_mut(8) {
            let v = self.next().to_le_bytes();
            chunk.copy_from_slice(&v[..chunk.len()]);
        }
    }
    fn byte(&mut self) -> u8 {
        self.next() as u8
    }
}

fn env_cases() -> u64 {
    std::env::var("BLVM_P521_DIFF_CASES")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(2_000)
}

fn require_refs() {
    if std::env::var("BLVM_P521_REQUIRE_R7").ok().as_deref() == Some("1") {
        #[cfg(not(p521_have_r7))]
        panic!("BLVM_P521_REQUIRE_R7=1 but R7 libsecp521r1 was not linked");
    }
    if std::env::var("BLVM_P521_REQUIRE_R1").ok().as_deref() == Some("1") {
        #[cfg(not(p521_have_r1))]
        panic!("BLVM_P521_REQUIRE_R1=1 but R1 libbitcoin crypto was not linked");
    }
}

fn r7_verify(msg: &[u8], sig: &[u8], pk: &[u8]) -> Option<bool> {
    #[cfg(p521_have_r7)]
    {
        if pk.len() != 66 || sig.len() != 132 {
            return Some(false);
        }
        unsafe {
            blvm_r7_init();
            Some(blvm_r7_hashstone_verify(pk.as_ptr(), msg.as_ptr(), msg.len(), sig.as_ptr()) != 0)
        }
    }
    #[cfg(not(p521_have_r7))]
    {
        let _ = (msg, sig, pk);
        None
    }
}

fn r1_verify(msg: &[u8], sig: &[u8], pk: &[u8]) -> Option<bool> {
    #[cfg(p521_have_r1)]
    {
        if pk.len() != 66 || sig.len() != 132 {
            return Some(false);
        }
        unsafe {
            Some(blvm_r1_delving_verify(pk.as_ptr(), msg.as_ptr(), msg.len(), sig.as_ptr()) != 0)
        }
    }
    #[cfg(not(p521_have_r1))]
    {
        let _ = (msg, sig, pk);
        None
    }
}

fn hashstone_paths(msg: &[u8], sig: &[u8], pk: &[u8]) -> (bool, bool) {
    testing::set_force_portable(false);
    let ifma = schnorr::verify(msg, sig, pk);
    testing::set_force_portable(true);
    let portable = schnorr::verify(msg, sig, pk);
    testing::set_force_portable(false);
    (ifma, portable)
}

fn delving_paths(msg: &[u8], sig: &[u8], pk: &[u8]) -> (bool, bool) {
    testing::set_force_portable(false);
    let ifma = delving::verify(msg, sig, pk);
    testing::set_force_portable(true);
    let portable = delving::verify(msg, sig, pk);
    testing::set_force_portable(false);
    (ifma, portable)
}

fn check_hashstone(tag: &str, msg: &[u8], sig: &[u8], pk: &[u8]) {
    let (ifma, portable) = hashstone_paths(msg, sig, pk);
    assert_eq!(ifma, portable, "Hashstone IFMA vs portable {tag}");
    if let Some(r7) = r7_verify(msg, sig, pk) {
        assert_eq!(ifma, r7, "Hashstone blvm vs R7 {tag}");
    }
}

fn check_delving(tag: &str, msg: &[u8], sig: &[u8], pk: &[u8]) {
    let (ifma, portable) = delving_paths(msg, sig, pk);
    assert_eq!(ifma, portable, "Delving IFMA vs portable {tag}");
    if let Some(r1) = r1_verify(msg, sig, pk) {
        assert_eq!(ifma, r1, "Delving blvm vs R1 {tag}");
    }
}

fn check_hashstone_batch(tag: &str, msgs: &[&[u8]], sigs: &[&[u8]], pks: &[&[u8]]) {
    testing::set_force_portable(false);
    let ifma_batch = schnorr::verify_batch(msgs, sigs, pks);
    let ifma_all = msgs
        .iter()
        .zip(sigs)
        .zip(pks)
        .all(|((m, s), p)| schnorr::verify(m, s, p));
    testing::set_force_portable(true);
    let port_batch = schnorr::verify_batch(msgs, sigs, pks);
    let port_all = msgs
        .iter()
        .zip(sigs)
        .zip(pks)
        .all(|((m, s), p)| schnorr::verify(m, s, p));
    testing::set_force_portable(false);
    assert_eq!(ifma_batch, ifma_all, "Hashstone IFMA batch vs single {tag}");
    assert_eq!(
        port_batch, port_all,
        "Hashstone portable batch vs single {tag}"
    );
    assert_eq!(
        ifma_batch, port_batch,
        "Hashstone batch IFMA vs portable {tag}"
    );
}

fn check_delving_batch(tag: &str, msgs: &[&[u8]], sigs: &[&[u8]], pks: &[&[u8]]) {
    testing::set_force_portable(false);
    let ifma_batch = delving::verify_batch(msgs, sigs, pks);
    let ifma_all = msgs
        .iter()
        .zip(sigs)
        .zip(pks)
        .all(|((m, s), p)| delving::verify(m, s, p));
    testing::set_force_portable(true);
    let port_batch = delving::verify_batch(msgs, sigs, pks);
    let port_all = msgs
        .iter()
        .zip(sigs)
        .zip(pks)
        .all(|((m, s), p)| delving::verify(m, s, p));
    testing::set_force_portable(false);
    assert_eq!(ifma_batch, ifma_all, "Delving IFMA batch vs single {tag}");
    assert_eq!(
        port_batch, port_all,
        "Delving portable batch vs single {tag}"
    );
    assert_eq!(
        ifma_batch, port_batch,
        "Delving batch IFMA vs portable {tag}"
    );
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

fn decode_hex_or_empty(s: &str) -> Vec<u8> {
    if s.is_empty() {
        Vec::new()
    } else {
        hex::decode(s).expect("hex")
    }
}

#[derive(Deserialize)]
struct DelvingVector {
    pubkey: String,
    msg: String,
    sig: String,
}

fn valid_seckey(rng: &mut Rng) -> [u8; 66] {
    let mut sk = [0u8; 66];
    rng.fill(&mut sk);
    sk[0] = 0;
    if sk.iter().all(|&b| b == 0) {
        sk[65] = 1;
    }
    sk
}

fn mutate_byte(buf: &mut [u8], rng: &mut Rng) {
    let i = (rng.next() as usize) % buf.len();
    buf[i] ^= 1 + (rng.byte() % 255);
}

fn mutate_bit(buf: &mut [u8], rng: &mut Rng) {
    let bit = (rng.next() as usize) % (buf.len() * 8);
    buf[bit / 8] ^= 1 << (bit % 8);
}

fn flip_parity(enc: &mut [u8; 66]) {
    enc[0] ^= 0x80;
}

#[test]
fn path_switch_is_visible() {
    require_refs();
    testing::set_force_portable(true);
    assert!(!testing::ifma_path_active());
    testing::set_force_portable(false);
    if std::env::var("BLVM_P521_REQUIRE_IFMA").ok().as_deref() == Some("1") {
        assert!(
            testing::cpu_has_avx512_ifma(),
            "REQUIRE_IFMA but CPU lacks avx512ifma"
        );
        testing::set_force_portable(false);
        assert!(
            testing::ifma_path_active(),
            "REQUIRE_IFMA but IFMA path is inactive (need rustc >= 1.89)"
        );
    }
}

#[test]
fn official_vectors_match_across_paths() {
    require_refs();
    let raw = include_str!("data/p521_schnorr_vectors.csv");
    let mut rows = raw.lines();
    let _ = rows.next();
    let mut n = 0usize;
    for line in rows {
        if line.trim().is_empty() {
            continue;
        }
        let fields = parse_csv_line(line);
        let pk = hex::decode(&fields[2]).unwrap();
        let msg = decode_hex_or_empty(&fields[4]);
        let sig = decode_hex_or_empty(&fields[5]);
        check_hashstone(&format!("csv {n}"), &msg, &sig, &pk);
        n += 1;
    }
    assert_eq!(n, 19);

    let raw = include_str!("data/p521_schnorr_vectors.json");
    let vectors: Vec<DelvingVector> = serde_json::from_str(raw).unwrap();
    assert_eq!(vectors.len(), 64);
    for (i, v) in vectors.iter().enumerate() {
        let pk = hex::decode(&v.pubkey).unwrap();
        let msg = hex::decode(&v.msg).unwrap();
        let sig = hex::decode(&v.sig).unwrap();
        check_delving(&format!("json {i}"), &msg, &sig, &pk);
    }
}

#[test]
fn edge_cases_match_across_paths() {
    require_refs();
    let mut sk = [0u8; 66];
    sk[65] = 3;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let msg = b"edge";
    let sig = schnorr::sign(msg, &sk, &[0u8; 32]).unwrap();
    check_hashstone("valid", msg, &sig, &pk);

    let mut s0 = sig;
    s0[66..].fill(0);
    check_hashstone("s=0", msg, &s0, &pk);

    let mut s_n = sig;
    s_n[66..].copy_from_slice(&N);
    check_hashstone("s=n", msg, &s_n, &pk);

    let mut s_n1 = sig;
    let mut n1 = N;
    n1[65] -= 1;
    s_n1[66..].copy_from_slice(&n1);
    check_hashstone("s=n-1", msg, &s_n1, &pk);

    let mut r_neg = sig;
    let r: [u8; 66] = sig[..66].try_into().unwrap();
    let neg_r = negate_packed66(&r).unwrap();
    r_neg[..66].copy_from_slice(&neg_r);
    check_hashstone("R=-R", msg, &r_neg, &pk);

    let mut r_neg_p = sig;
    let neg_p = negate_packed66(&pk).unwrap();
    r_neg_p[..66].copy_from_slice(&neg_p);
    check_hashstone("R=-P", msg, &r_neg_p, &pk);

    let mut r_p = sig;
    r_p[..66].copy_from_slice(&pk);
    check_hashstone("R=P", msg, &r_p, &pk);

    let mut off = sig;
    off[0] |= 0x02;
    check_hashstone("R reserved bits", msg, &off, &pk);

    let mut noncan = sig;
    noncan[..66].copy_from_slice(&P_MINUS_1);
    check_hashstone("R x=p-1", msg, &noncan, &pk);

    let mut pk_off = pk;
    pk_off[0] |= 0x02;
    check_hashstone("P reserved bits", msg, &sig, &pk_off);

    let mut pk_noncan = P_MINUS_1;
    check_hashstone("P x=p-1", msg, &sig, &pk_noncan);
    pk_noncan[0] |= 0x80;
    check_hashstone("P odd x=p-1", msg, &sig, &pk_noncan);

    let mut inf_r = [0u8; 132];
    inf_r[66..].copy_from_slice(&sig[66..]);
    check_hashstone("R=0", msg, &inf_r, &pk);

    let zero_pk = [0u8; 66];
    check_hashstone("P=0", msg, &sig, &zero_pk);

    // Carry-boundary field encodings: high limb all ones, then one below p.
    let mut carry = [0xffu8; 66];
    carry[0] = 0x01;
    check_hashstone(
        "R carry limb",
        msg,
        &{
            let mut s = sig;
            s[..66].copy_from_slice(&carry);
            s
        },
        &pk,
    );

    // e = 0: s·G == R with P = G.
    let g = generator_packed();
    let mut one = [0u8; 66];
    one[65] = 1;
    let mut two = [0u8; 66];
    two[65] = 2;
    let r_2g = mul_generator_packed(&two).unwrap();
    testing::set_force_portable(false);
    let ifma_e0 = verify_equation(&two, &[0u8; 66], &g, &r_2g);
    testing::set_force_portable(true);
    let port_e0 = verify_equation(&two, &[0u8; 66], &g, &r_2g);
    testing::set_force_portable(false);
    assert!(ifma_e0 && port_e0, "e=0 2G == 2G");
    testing::set_force_portable(false);
    let ifma_e0_bad = verify_equation(&one, &[0u8; 66], &g, &r_2g);
    testing::set_force_portable(true);
    let port_e0_bad = verify_equation(&one, &[0u8; 66], &g, &r_2g);
    testing::set_force_portable(false);
    assert!(!ifma_e0_bad && !port_e0_bad, "e=0 1G != 2G");

    let (dpk, dsig) = delving_sign(msg, &sk, &[1u8; 32]).unwrap();
    check_delving("valid", msg, &dsig, &dpk);
    let mut ds0 = dsig;
    ds0[66..].fill(0);
    check_delving("s=0", msg, &ds0, &dpk);
    let mut ds_n = dsig;
    ds_n[66..].copy_from_slice(&N);
    check_delving("s=n", msg, &ds_n, &dpk);
    let mut dr = dsig;
    dr[..66].copy_from_slice(&dpk);
    check_delving("R.x = P.x", msg, &dr, &dpk);
    let mut d_noncan = dsig;
    d_noncan[..66].copy_from_slice(&P_MINUS_1);
    check_delving("R x=p-1", msg, &d_noncan, &dpk);
    check_delving("P x=p-1", msg, &dsig, &P_MINUS_1);

    check_hashstone_batch("valid2", &[msg, msg], &[&sig, &sig], &[&pk, &pk]);
    check_hashstone_batch("one bad", &[msg, msg], &[&sig, &s0], &[&pk, &pk]);
    check_delving_batch("valid2", &[msg, msg], &[&dsig, &dsig], &[&dpk, &dpk]);
    check_delving_batch("one bad", &[msg, msg], &[&dsig, &ds0], &[&dpk, &dpk]);
}

#[test]
fn random_cases_match_across_paths() {
    require_refs();
    let cases = env_cases();
    let mut rng = Rng::new(0xC0FFEE_u64 ^ cases);
    let pool = 64usize;
    let mut h_sk = Vec::with_capacity(pool);
    let mut h_pk = Vec::with_capacity(pool);
    let mut h_msg = Vec::with_capacity(pool);
    let mut h_sig = Vec::with_capacity(pool);
    let mut d_pk = Vec::with_capacity(pool);
    let mut d_msg = Vec::with_capacity(pool);
    let mut d_sig = Vec::with_capacity(pool);
    for i in 0..pool {
        let sk = valid_seckey(&mut rng);
        let mut msg = [0u8; 32];
        rng.fill(&mut msg);
        let pk = schnorr::pubkey_from_secret(&sk).unwrap();
        let mut aux = [0u8; 32];
        rng.fill(&mut aux);
        let sig = schnorr::sign(&msg, &sk, &aux).unwrap();
        let (dpk, dsig) = delving_sign(&msg, &sk, &aux).unwrap();
        h_sk.push(sk);
        h_pk.push(pk);
        h_msg.push(msg);
        h_sig.push(sig);
        d_pk.push(dpk);
        d_msg.push(msg);
        d_sig.push(dsig);
        let _ = i;
    }

    for i in 0..cases {
        let idx = (rng.next() as usize) % pool;
        let kind = rng.next() % 10;
        let mut msg = h_msg[idx].to_vec();
        let mut sig = h_sig[idx];
        let mut pk = h_pk[idx];
        match kind {
            0 => {}
            1 => mutate_byte(&mut sig[66..], &mut rng),
            2 => mutate_bit(&mut sig[66..], &mut rng),
            3 => mutate_byte(&mut sig[..66], &mut rng),
            4 => mutate_bit(&mut sig[..66], &mut rng),
            5 => mutate_byte(&mut pk, &mut rng),
            6 => mutate_bit(&mut pk, &mut rng),
            7 => {
                if !msg.is_empty() {
                    mutate_bit(&mut msg, &mut rng);
                }
            }
            8 => {
                let mut r: [u8; 66] = sig[..66].try_into().unwrap();
                flip_parity(&mut r);
                sig[..66].copy_from_slice(&r);
            }
            _ => rng.fill(&mut sig),
        }
        check_hashstone(&format!("rand {i} kind {kind}"), &msg, &sig, &pk);

        let mut dsig = d_sig[idx];
        let mut dpk = d_pk[idx];
        let mut dmsg = d_msg[idx].to_vec();
        match kind {
            0 => {}
            1 => mutate_byte(&mut dsig[66..], &mut rng),
            2 => mutate_bit(&mut dsig[66..], &mut rng),
            3 => mutate_byte(&mut dsig[..66], &mut rng),
            4 => mutate_bit(&mut dsig[..66], &mut rng),
            5 => mutate_byte(&mut dpk, &mut rng),
            6 => mutate_bit(&mut dpk, &mut rng),
            7 => mutate_bit(&mut dmsg, &mut rng),
            8 => dsig[0] ^= 1,
            _ => rng.fill(&mut dsig),
        }
        check_delving(&format!("rand {i} kind {kind}"), &dmsg, &dsig, &dpk);

        if i % 17 == 0 {
            let n = 2 + (rng.next() as usize % 7);
            let mut msgs: Vec<&[u8]> = Vec::new();
            let mut sigs: Vec<&[u8]> = Vec::new();
            let mut pks: Vec<&[u8]> = Vec::new();
            let mut owned_sig = Vec::new();
            let mut owned_pk = Vec::new();
            let mut owned_msg = Vec::new();
            for j in 0..n {
                let k = (idx + j) % pool;
                owned_msg.push(h_msg[k].to_vec());
                owned_sig.push(h_sig[k]);
                owned_pk.push(h_pk[k]);
            }
            if kind != 0 {
                mutate_bit(&mut owned_sig[0], &mut rng);
            }
            for j in 0..n {
                msgs.push(&owned_msg[j]);
                sigs.push(&owned_sig[j]);
                pks.push(&owned_pk[j]);
            }
            check_hashstone_batch(&format!("rand batch {i}"), &msgs, &sigs, &pks);

            let mut dmsgs: Vec<&[u8]> = Vec::new();
            let mut dsigs: Vec<&[u8]> = Vec::new();
            let mut dpks: Vec<&[u8]> = Vec::new();
            let mut od_sig = Vec::new();
            let mut od_pk = Vec::new();
            let mut od_msg = Vec::new();
            for j in 0..n {
                let k = (idx + j) % pool;
                od_msg.push(d_msg[k].to_vec());
                od_sig.push(d_sig[k]);
                od_pk.push(d_pk[k]);
            }
            if kind != 0 {
                mutate_bit(&mut od_sig[0], &mut rng);
            }
            for j in 0..n {
                dmsgs.push(&od_msg[j]);
                dsigs.push(&od_sig[j]);
                dpks.push(&od_pk[j]);
            }
            check_delving_batch(&format!("rand batch {i}"), &dmsgs, &dsigs, &dpks);
        }
        let _ = h_sk[idx];
    }
}

#[test]
fn force_portable_does_not_change_accept_reject() {
    let mut sk = [0u8; 66];
    sk[65] = 7;
    let pk = schnorr::pubkey_from_secret(&sk).unwrap();
    let sig = schnorr::sign(b"switch", &sk, &[0u8; 32]).unwrap();
    check_hashstone("switch valid", b"switch", &sig, &pk);
    let mut bad = sig;
    bad[100] ^= 1;
    check_hashstone("switch bad", b"switch", &bad, &pk);
}
