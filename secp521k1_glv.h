#ifndef SECP521K1_GLV_H
#define SECP521K1_GLV_H

#include <stdint.h>

/* beta^2 + beta + 1 = 0 (mod p), beta != 1.
 * lambda^2 + lambda + 1 = 0 (mod n), and phi(G) = lambda*G
 * for phi(x, y) = (beta*x, y).
 * Basis of the GLV lattice, det = n:
 *   (a1, b1) = ( a1,  b1)
 *   (a2, b2) = (-b1,  b2)
 * a2 is stored as its absolute value. Signs are applied in the split.
 */
static const uint64_t glv_beta[9] = {
    0x5874a0d111379689ULL,
    0x697877148a50c768ULL,
    0x149ffd8562bf79d2ULL,
    0x7abe91149c058a4aULL,
    0x9b80560c4b6c5b0dULL,
    0xb1c26d91bd030133ULL,
    0xb6182d4475cbe5a4ULL,
    0x949f0eb9484fe4b6ULL,
    0x000000000000018fULL
};

static const uint64_t glv_a1[9] = {
    0x24b4fe60b9fa1dcbULL,
    0x97a2ff8a10580747ULL,
    0xdc97ee0440a6cb0aULL,
    0xe4a55dacb62655b2ULL,
    0x0000000000000018ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL
};

static const uint64_t glv_b1[9] = {
    0x822fbbee32d75a5aULL,
    0xd8e1874f664431adULL,
    0xe056d796946d995eULL,
    0x92a4e6d575bc6c30ULL,
    0x0000000000000005ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL
};

static const uint64_t glv_b2[9] = {
    0xa28542728722c371ULL,
    0xbec1783aaa13d599ULL,
    0xfc41166dac3931abULL,
    0x520076d74069e981ULL,
    0x0000000000000013ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL,
    0x0000000000000000ULL
};

#endif
