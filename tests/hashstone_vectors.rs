//! Official `bip-p521-schnorr` packed66 vectors.

use blvm_secp521r1::schnorr;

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
            ',' if !in_quotes => {
                fields.push(std::mem::take(&mut cur));
            }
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

#[test]
fn official_hashstone_vectors() {
    let raw = include_str!("data/p521_schnorr_vectors.csv");
    let mut rows = raw.lines();
    let header = rows.next().expect("csv header");
    assert!(header.starts_with("index,secret key,public key"));

    let mut count = 0usize;
    for line in rows {
        if line.trim().is_empty() {
            continue;
        }
        let fields = parse_csv_line(line);
        assert!(fields.len() >= 8, "csv row {count}");
        let seckey = decode_hex_or_empty(&fields[1]);
        let pubkey = hex::decode(&fields[2]).expect("pubkey");
        let aux = decode_hex_or_empty(&fields[3]);
        let message = decode_hex_or_empty(&fields[4]);
        let signature = decode_hex_or_empty(&fields[5]);
        let expect_valid = fields[6].eq_ignore_ascii_case("TRUE");

        let actual = schnorr::verify(&message, &signature, &pubkey);
        assert_eq!(
            actual, expect_valid,
            "vector #{count} ({}) expected {expect_valid}, got {actual}",
            fields[7]
        );

        if expect_valid {
            assert!(
                !blvm_secp521r1::delving::verify(&message, &signature, &pubkey),
                "Delving verifier accepted Hashstone vector #{count}"
            );
            if seckey.len() == 66 {
                let sk: [u8; 66] = seckey.try_into().unwrap();
                let pk = schnorr::pubkey_from_secret(&sk).expect("pubkey");
                assert_eq!(pk.as_slice(), pubkey.as_slice(), "pubkey vector #{count}");
                let aux32: [u8; 32] = if aux.is_empty() {
                    [0u8; 32]
                } else {
                    aux.try_into().expect("32-byte aux")
                };
                let signed = schnorr::sign(&message, &sk, &aux32).expect("sign");
                assert_eq!(
                    signed.as_slice(),
                    signature.as_slice(),
                    "sign vector #{count}"
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 19);
}
