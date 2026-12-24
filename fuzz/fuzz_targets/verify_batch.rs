#![no_main]

use blvm_secp521r1::delving;
use blvm_secp521r1::schnorr;
use blvm_secp521r1::testing;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if data.len() < 1 + 2 * (132 + 66) {
        return;
    }
    let scheme = data[0] & 1;
    let rest = &data[1..];
    let n = 2 + (rest[0] as usize % 7);
    let need = n * (32 + 132 + 66);
    if rest.len() < 1 + need {
        return;
    }
    let mut off = 1;
    let mut msgs_owned = Vec::with_capacity(n);
    let mut sigs_owned = Vec::with_capacity(n);
    let mut pks_owned = Vec::with_capacity(n);
    for _ in 0..n {
        msgs_owned.push(rest[off..off + 32].to_vec());
        off += 32;
        sigs_owned.push(rest[off..off + 132].to_vec());
        off += 132;
        pks_owned.push(rest[off..off + 66].to_vec());
        off += 66;
    }
    let msgs: Vec<&[u8]> = msgs_owned.iter().map(|m| m.as_slice()).collect();
    let sigs: Vec<&[u8]> = sigs_owned.iter().map(|s| s.as_slice()).collect();
    let pks: Vec<&[u8]> = pks_owned.iter().map(|p| p.as_slice()).collect();

    let check = |force_portable: bool| {
        testing::with_path(force_portable, || {
            if scheme == 0 {
                let batch = schnorr::verify_batch(&msgs, &sigs, &pks);
                let all = (0..n).all(|i| schnorr::verify(msgs[i], sigs[i], pks[i]));
                (batch, all)
            } else {
                let batch = delving::verify_batch(&msgs, &sigs, &pks);
                let all = (0..n).all(|i| delving::verify(msgs[i], sigs[i], pks[i]));
                (batch, all)
            }
        })
    };

    let (ifma_batch, ifma_all) = check(false);
    let (port_batch, port_all) = check(true);
    assert_eq!(ifma_batch, ifma_all, "batch vs single IFMA");
    assert_eq!(port_batch, port_all, "batch vs single portable");
    assert_eq!(ifma_batch, port_batch, "batch IFMA vs portable");
});
