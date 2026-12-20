//! Hashstone `libp521/v4` SHAKE256 transcripts and Delving SHA-512 tagged hashes.

use sha2::{Digest, Sha512};
use sha3::digest::{ExtendableOutput, XofReader};

use crate::ELEMENT_SIZE;
use crate::scalar::Scalar;

fn frame(out: &mut Vec<u8>, data: &[u8]) {
    out.extend_from_slice(&(data.len() as u64).to_be_bytes());
    out.extend_from_slice(data);
}

/// First 66 bytes of SHAKE256 over the `libp521/v4` framed transcript.
pub fn shake256_expand(tag: &[u8], parts: &[&[u8]]) -> [u8; ELEMENT_SIZE] {
    let mut transcript = Vec::with_capacity(128 + parts.iter().map(|p| p.len() + 8).sum::<usize>());
    frame(&mut transcript, b"libp521/v4");
    frame(&mut transcript, b"SHAKE256");
    frame(&mut transcript, tag);
    transcript.extend_from_slice(&(ELEMENT_SIZE as u64).to_be_bytes());
    for part in parts {
        frame(&mut transcript, part);
    }
    let mut hasher = sha3::Shake256::default();
    sha3::digest::Update::update(&mut hasher, &transcript);
    let mut reader = hasher.finalize_xof();
    let mut out = [0u8; ELEMENT_SIZE];
    reader.read(&mut out);
    out
}

/// `int(expand(tag, parts…)) mod n`.
pub fn hash_to_scalar(tag: &[u8], parts: &[&[u8]]) -> Scalar {
    Scalar::reduce_bytes(&shake256_expand(tag, parts))
}

/// Delving challenge: `int(SHA512(SHA512(tag) || SHA512(tag) || r || P || m))`.
/// `n > 2^512`, so the 512-bit digest is already `< n`.
pub fn delving_challenge(r: &[u8], pubkey: &[u8], message: &[u8]) -> [u8; ELEMENT_SIZE] {
    let tag_hash = Sha512::digest(b"P521Schnorr/challenge");
    let mut hasher = Sha512::new();
    hasher.update(tag_hash);
    hasher.update(tag_hash);
    hasher.update(r);
    hasher.update(pubkey);
    hasher.update(message);
    let hash = hasher.finalize();
    let mut e = [0u8; ELEMENT_SIZE];
    e[ELEMENT_SIZE - 64..].copy_from_slice(&hash);
    e
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shake_tags_are_domain_separated() {
        let a = shake256_expand(b"schnorr/aux", &[b"x"]);
        let b = shake256_expand(b"schnorr/nonce", &[b"x"]);
        let c = shake256_expand(b"schnorr/aux", &[b"y"]);
        assert_ne!(a, b);
        assert_ne!(a, c);
        assert_eq!(a, shake256_expand(b"schnorr/aux", &[b"x"]));
    }

    #[test]
    fn hash_to_scalar_is_below_n() {
        let s = hash_to_scalar(b"schnorr/challenge", &[b"r", b"p", b"m"]);
        assert!(crate::scalar::bytes_lt_n(&s.to_bytes()));
    }

    #[test]
    fn delving_challenge_is_512_bit_and_changes_with_message() {
        let r = [0x11u8; 66];
        let pk = [0x22u8; 66];
        let e0 = delving_challenge(&r, &pk, b"a");
        let e1 = delving_challenge(&r, &pk, b"b");
        assert_eq!(&e0[..2], &[0, 0]);
        assert_ne!(e0, e1);
        assert!(crate::scalar::bytes_lt_n(&e0));
    }

    fn hex66(s: &str) -> [u8; 66] {
        let v = hex_decode(s);
        v.try_into().unwrap()
    }

    fn hex_decode(s: &str) -> Vec<u8> {
        (0..s.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
            .collect()
    }

    #[test]
    fn shake_expand_matches_libp521_v4_known_answers() {
        assert_eq!(
            shake256_expand(b"schnorr/aux", &[&[0u8; 32]]),
            hex66(
                "2f4e9822374e0e4a892e039ec8d262673e75ad3823a1d166a3921cbe2487a3db5d4f284f1863a1d9b3089f9d57835cff7568c826f9f0d53c07c549f1d2fd44ccbf1b"
            )
        );
        assert_eq!(
            shake256_expand(b"schnorr/aux", &[b""]),
            hex66(
                "ac310480d6d47e365a7016febc87df4d6bc74ce163caebdd8cc38f973611d1244a4bbd3d0811215679967dc7b2e7482475c9ca1b84c6c4ea58cdf914e5b6fb19bd98"
            )
        );
        assert_eq!(
            shake256_expand(b"schnorr/nonce", &[&[0x11u8; 66], &[0x22u8; 66], b"msg"]),
            hex66(
                "40ba8d767ef70410c3677193e3a3a89b7baff0580938e49313b206e856d595d0df99a6cc9e6515604b9489f7aafc2d28f68e32fa01e7481c25ca7195567170d66e20"
            )
        );
        assert_eq!(
            shake256_expand(b"schnorr/challenge", &[&[0x33u8; 66], &[0x44u8; 66], b""]),
            hex66(
                "02794f415eb6248228977ae99091e1b0ecbbd43b459a9a3b1654bc1bcae81c6f9a6f827aaea484d9f273fc045daac8dc593c76d0d82019777647916160f7af075b11"
            )
        );
    }

    #[test]
    fn delving_challenge_matches_known_answer() {
        let r = [0x11u8; 66];
        let pk = [0x22u8; 66];
        let e = delving_challenge(&r, &pk, b"a");
        let mut expect = [0u8; 66];
        expect[2..].copy_from_slice(&hex_decode(
            "199cb069458f9bb5a4eef782fbd64216d541d20ac11d024ae187681f6276a411c35da001914e2690de8489030a7eb46a463e2fb5855ce23bc56d1e01700f450a",
        ));
        assert_eq!(e, expect);
    }
}
