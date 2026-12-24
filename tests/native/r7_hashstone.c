/* Thin C ABI over R7 libsecp521r1 Hashstone packed66 verify. */
#include <secp521r1.h>
#include <secp521r1_schnorrsig.h>
#include <stddef.h>

static secp521r1_context *CTX;

void blvm_r7_init(void) {
    if (CTX == NULL) {
        CTX = secp521r1_context_create(SECP521R1_CONTEXT_VERIFY);
    }
}

int blvm_r7_hashstone_verify(const unsigned char *pk, const unsigned char *msg,
                             size_t msglen, const unsigned char *sig) {
    secp521r1_pubkey pubkey;
    if (CTX == NULL) {
        blvm_r7_init();
    }
    if (!secp521r1_ec_pubkey_parse(CTX, &pubkey, pk, 66)) {
        return 0;
    }
    return secp521r1_schnorrsig_verify(CTX, sig, msg, msglen, &pubkey);
}
