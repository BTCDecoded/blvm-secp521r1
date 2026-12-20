//! Pure Rust NIST P-521 (`secp521r1`).
//!
//! Two Schnorr schemes share this curve. They do not verify each other's signatures.
//!
//! - [`schnorr`]: Hashstone / `bip-p521-schnorr` packed66, SHAKE256 `libp521/v4`.
//! - [`delving`]: SHRINCSnet x-only keys, SHA-512 `"P521Schnorr/challenge"`.
//!
//! Context-free API, matching [`blvm-secp256k1`](https://docs.rs/blvm-secp256k1).
//! Verification is variable-time on public data. Signing and secret-key
//! multiplication use a Montgomery ladder with complete Jacobian operations.
//!
//! ```
//! use blvm_secp521r1::schnorr;
//! let mut sk = [0u8; 66];
//! sk[65] = 3;
//! let pk = schnorr::pubkey_from_secret(&sk).unwrap();
//! let sig = schnorr::sign(b"msg", &sk, &[0u8; 32]).unwrap();
//! assert!(schnorr::verify(b"msg", &sig, &pk));
//! assert!(!blvm_secp521r1::delving::verify(b"msg", &sig, &pk));
//! ```

#![deny(unsafe_code)]
#![allow(clippy::needless_range_loop)]

pub mod delving;
pub mod encoding;
pub mod schnorr;

mod ecmult;
mod field;
mod group;
mod hash;
mod scalar;

/// Size of a P-521 field element, coordinate, scalar, packed66 point, or x-only key.
pub const ELEMENT_SIZE: usize = 66;
/// Size of a packed66 or x-only public key.
pub const PUBKEY_SIZE: usize = ELEMENT_SIZE;
/// Size of a Schnorr signature (`R || s`).
pub const SIGNATURE_SIZE: usize = 2 * ELEMENT_SIZE;
/// BIP 342 `key_version` for Hashstone packed66 Schnorr.
pub const TAPSCRIPT_KEY_VERSION: u8 = 0x04;

#[cfg(test)]
mod ecmult_tests {
    use super::ecmult::{mul_generator, mul_generator_const};
    use super::encoding::encode_packed66;
    use super::scalar::Scalar;

    #[test]
    fn ladder_matches_vartime_generator_mul() {
        let mut one = [0u8; 66];
        one[65] = 1;
        let k1 = Scalar::from_bytes(&one).unwrap();
        assert_eq!(
            encode_packed66(mul_generator_const(&k1).unwrap()),
            encode_packed66(mul_generator(&k1).unwrap())
        );

        let n1 = [
            0x01, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
            0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff, 0xff,
            0xff, 0xff, 0xff, 0xff, 0xff, 0xfa, 0x51, 0x86, 0x87, 0x83, 0xbf, 0x2f, 0x96, 0x6b,
            0x7f, 0xcc, 0x01, 0x48, 0xf7, 0x09, 0xa5, 0xd0, 0x3b, 0xb5, 0xc9, 0xb8, 0x89, 0x9c,
            0x47, 0xae, 0xbb, 0x6f, 0xb7, 0x1e, 0x91, 0x38, 0x64, 0x08,
        ];
        let k = Scalar::from_bytes(&n1).unwrap();
        assert_eq!(
            encode_packed66(mul_generator_const(&k).unwrap()),
            encode_packed66(mul_generator(&k).unwrap())
        );

        let mut rnd = [0u8; 66];
        rnd[1] = 0x42;
        rnd[20] = 0xea;
        rnd[65] = 0xa4;
        let k = Scalar::from_bytes(&rnd).unwrap();
        assert_eq!(
            encode_packed66(mul_generator_const(&k).unwrap()),
            encode_packed66(mul_generator(&k).unwrap())
        );
    }
}
