/* Thin C ABI over R1/libbitcoin Delving P-521 verify. */
#include <crypto/p521.h>
#include <span>

extern "C" int blvm_r1_delving_verify(const unsigned char *pk, const unsigned char *msg,
                                      size_t msglen, const unsigned char *sig) {
    std::span<const unsigned char> m(msg, msglen);
    std::span<const unsigned char> s(sig, 132);
    std::span<const unsigned char> p(pk, 66);
    return p521::VerifySchnorr(m, s, p) ? 1 : 0;
}
