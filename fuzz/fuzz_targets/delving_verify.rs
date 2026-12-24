#![no_main]

use blvm_secp521r1::delving;
use blvm_secp521r1::testing;
use libfuzzer_sys::fuzz_target;

#[cfg(p521_have_r1)]
unsafe extern "C" {
    fn blvm_r1_delving_verify(
        pk: *const u8,
        msg: *const u8,
        msglen: usize,
        sig: *const u8,
    ) -> i32;
}

fn split(data: &[u8]) -> Option<(&[u8], &[u8], &[u8])> {
    if data.len() < 132 + 66 {
        return None;
    }
    let sig = &data[..132];
    let pk = &data[132..198];
    let msg = &data[198..];
    Some((msg, sig, pk))
}

fuzz_target!(|data: &[u8]| {
    let Some((msg, sig, pk)) = split(data) else {
        return;
    };
    testing::set_force_portable(false);
    let ifma = delving::verify(msg, sig, pk);
    testing::set_force_portable(true);
    let portable = delving::verify(msg, sig, pk);
    testing::set_force_portable(false);
    assert_eq!(ifma, portable, "Delving IFMA vs portable");
    #[cfg(p521_have_r1)]
    {
        let r1 = unsafe {
            blvm_r1_delving_verify(pk.as_ptr(), msg.as_ptr(), msg.len(), sig.as_ptr()) != 0
        };
        assert_eq!(ifma, r1, "Delving blvm vs R1");
    }
});
