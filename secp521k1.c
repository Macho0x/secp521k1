/* secp521k1
 * y^2 = x^3 + b over F_p, p = 2^521 - c, c ≡ 1 (mod 12).
 * b, c, n, and G are the smallest result of gen_secp521k1.py:
 *   p = 2^521 - 43411369, b = 10,
 *   G from SHA-512("secp521k1 generator:1"), even y.
 *
 * Field elements are nine little-endian uint64 limbs, canonical in [0, p).
 * c < 2^32, so 2^521 ≡ c folds in a fixed number of passes.
 * Group law is Jacobian with a = 0.
 *
 * Educational. Not constant-time. n and the twist prime are Miller-Rabin
 * probable primes (64 prime bases), not ECPP certificates. No ECDSA, no GLV.
 */

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "secp521k1_params.h"

#define LIMBS 9

typedef uint64_t fe[LIMBS];

typedef struct {
    fe x, y, z;
    int infinity;
} point;

_Static_assert(FIELD_C > 0 && FIELD_C < (1ULL << 32), "Crandall fold assumes c < 2^32");

static void fe_clear(fe r) { memset(r, 0, sizeof(fe)); }

static void fe_copy(fe r, const fe a) { memcpy(r, a, sizeof(fe)); }

static void fe_set_u64(fe r, uint64_t v) {
    fe_clear(r);
    r[0] = v;
}

static int fe_is_zero(const fe a) {
    uint64_t acc = 0;
    for (int i = 0; i < LIMBS; i++) acc |= a[i];
    return acc == 0;
}

static int fe_eq(const fe a, const fe b) {
    uint64_t d = 0;
    for (int i = 0; i < LIMBS; i++) d |= a[i] ^ b[i];
    return d == 0;
}

static void fe_set_p(fe r) {
    r[0] = (uint64_t)(0 - FIELD_C);
    for (int i = 1; i < 8; i++) r[i] = ~(uint64_t)0;
    r[8] = 0x1ff;
}

static void print_fe(const char *name, const fe a) {
    printf("%s ", name);
    for (int i = LIMBS - 1; i >= 0; i--)
        printf("%016llx", (unsigned long long)a[i]);
    printf("\n");
}

/* 2^521 ≡ c. `wide` is 18 limbs. Repeat until only bits [0, 521) remain. */
static void fold_once(uint64_t wide[18]) {
    uint64_t low[LIMBS], high[LIMBS];
    for (int i = 0; i < 8; i++) low[i] = wide[i];
    low[8] = wide[8] & 0x1ff;
    for (int i = 0; i < LIMBS; i++) {
        uint64_t src = wide[8 + i];
        uint64_t next = (8 + i + 1 < 18) ? wide[8 + i + 1] : 0;
        high[i] = (src >> 9) | (next << 55);
    }
    unsigned __int128 carry = 0;
    uint64_t out[10];
    for (int i = 0; i < LIMBS; i++) {
        carry += (unsigned __int128)low[i] + (unsigned __int128)high[i] * FIELD_C;
        out[i] = (uint64_t)carry;
        carry >>= 64;
    }
    out[9] = (uint64_t)carry;
    memset(wide, 0, 18 * sizeof(uint64_t));
    for (int i = 0; i < 10; i++) wide[i] = out[i];
}

static int bits_below_521(const uint64_t wide[18]) {
    for (int i = 9; i < 18; i++) {
        if (wide[i]) return 0;
    }
    return (wide[8] >> 9) == 0;
}

/* a >= p, for a value whose limbs may still hold bit 521. */
static int fe_ge_p(const fe a) {
    if (a[8] >> 9) return 1;
    unsigned __int128 carry = (unsigned __int128)a[0] + FIELD_C;
    for (int i = 1; i < 8; i++)
        carry = (unsigned __int128)a[i] + (carry >> 64);
    carry = (unsigned __int128)a[8] + (carry >> 64);
    return (carry >> 9) != 0;
}

static void fe_sub_p(fe r) {
    fe p;
    fe_set_p(p);
    uint64_t borrow = 0;
    for (int i = 0; i < LIMBS; i++) {
        unsigned __int128 diff = (unsigned __int128)r[i] - p[i] - borrow;
        r[i] = (uint64_t)diff;
        borrow = (diff >> 64) ? 1 : 0;
    }
    if (borrow) abort();
}

static void fe_normalize(fe r, uint64_t wide[18]) {
    for (int i = 0; i < 6; i++) {
        if (bits_below_521(wide)) break;
        fold_once(wide);
    }
    if (!bits_below_521(wide)) abort();
    memcpy(r, wide, sizeof(fe));
    for (int i = 0; i < 4; i++) {
        if (!fe_ge_p(r)) return;
        fe_sub_p(r);
    }
    if (fe_ge_p(r)) abort();
}

static void fe_add(fe r, const fe a, const fe b) {
    uint64_t wide[18] = {0};
    unsigned __int128 carry = 0;
    for (int i = 0; i < LIMBS; i++) {
        carry += (unsigned __int128)a[i] + b[i];
        wide[i] = (uint64_t)carry;
        carry >>= 64;
    }
    wide[9] = (uint64_t)carry;
    fe_normalize(r, wide);
}

static void fe_sub(fe r, const fe a, const fe b) {
    uint64_t tmp[LIMBS];
    uint64_t borrow = 0;
    for (int i = 0; i < LIMBS; i++) {
        unsigned __int128 diff = (unsigned __int128)a[i] - b[i] - borrow;
        tmp[i] = (uint64_t)diff;
        borrow = (diff >> 64) ? 1 : 0;
    }
    if (borrow) {
        fe p;
        fe_set_p(p);
        unsigned __int128 carry = 0;
        for (int i = 0; i < LIMBS; i++) {
            carry += (unsigned __int128)tmp[i] + p[i];
            tmp[i] = (uint64_t)carry;
            carry >>= 64;
        }
    }
    memcpy(r, tmp, sizeof(fe));
}

static void fe_mul(fe r, const fe a, const fe b) {
    uint64_t wide[18];
    unsigned __int128 carry = 0;
    for (int k = 0; k < 18; k++) {
        unsigned __int128 sum = carry;
        unsigned spill = 0;
        int i_lo = k > 8 ? k - 8 : 0;
        int i_hi = k < LIMBS ? k : 8;
        for (int i = i_lo; i <= i_hi; i++) {
            unsigned __int128 prod = (unsigned __int128)a[i] * b[k - i];
            unsigned __int128 next = sum + prod;
            if (next < sum) spill++;
            sum = next;
        }
        wide[k] = (uint64_t)sum;
        carry = (sum >> 64) + ((unsigned __int128)spill << 64);
    }
    if (carry) abort();
    fe_normalize(r, wide);
}

static void fe_sqr(fe r, const fe a) { fe_mul(r, a, a); }

static int fe_bit(const fe a, int i) {
    return (int)((a[i >> 6] >> (i & 63)) & 1);
}

static void fe_set_p_minus(fe r, uint64_t sub) {
    fe_set_p(r);
    uint64_t borrow = sub;
    for (int i = 0; i < LIMBS && borrow; i++) {
        uint64_t limb = r[i];
        r[i] = limb - borrow;
        borrow = limb < borrow;
    }
    if (borrow) abort();
}

/* a^(p-2) mod p. */
static void fe_inv(fe r, const fe a) {
    fe exp, base, res;
    fe_set_p_minus(exp, 2);
    fe_copy(base, a);
    fe_set_u64(res, 1);
    for (int i = 520; i >= 0; i--) {
        fe_sqr(res, res);
        if (fe_bit(exp, i)) fe_mul(res, res, base);
    }
    fe_copy(r, res);
}

static void point_set_infinity(point *p) {
    fe_clear(p->x);
    fe_clear(p->y);
    fe_clear(p->z);
    p->infinity = 1;
}

static void point_set_affine(point *p, const fe x, const fe y) {
    fe_copy(p->x, x);
    fe_copy(p->y, y);
    fe_set_u64(p->z, 1);
    p->infinity = 0;
}

static void point_double(point *r, const point *p) {
    if (p->infinity || fe_is_zero(p->y)) {
        point_set_infinity(r);
        return;
    }
    fe A, B, C, D, X3, Y3, Z3, t;
    fe_sqr(A, p->y);
    fe_mul(B, p->x, A);
    fe_add(B, B, B);
    fe_add(B, B, B);
    fe_sqr(C, A);
    fe_add(C, C, C);
    fe_add(C, C, C);
    fe_add(C, C, C);
    fe_sqr(D, p->x);
    fe_add(t, D, D);
    fe_add(D, t, D);
    fe_sqr(X3, D);
    fe_sub(X3, X3, B);
    fe_sub(X3, X3, B);
    fe_sub(t, B, X3);
    fe_mul(Y3, D, t);
    fe_sub(Y3, Y3, C);
    fe_add(Z3, p->y, p->y);
    fe_mul(Z3, Z3, p->z);
    fe_copy(r->x, X3);
    fe_copy(r->y, Y3);
    fe_copy(r->z, Z3);
    r->infinity = 0;
}

static void point_add(point *r, const point *a, const point *b) {
    if (a->infinity) {
        *r = *b;
        return;
    }
    if (b->infinity) {
        *r = *a;
        return;
    }
    fe Z1Z1, Z2Z2, U1, U2, S1, S2, H, R, HH, HHH, V, twoV, X3, Y3, Z3, t, s;
    fe_sqr(Z1Z1, a->z);
    fe_sqr(Z2Z2, b->z);
    fe_mul(U1, a->x, Z2Z2);
    fe_mul(U2, b->x, Z1Z1);
    fe_mul(S1, a->y, b->z);
    fe_mul(S1, S1, Z2Z2);
    fe_mul(S2, b->y, a->z);
    fe_mul(S2, S2, Z1Z1);
    fe_sub(H, U2, U1);
    if (fe_is_zero(H)) {
        fe diff;
        fe_sub(diff, S2, S1);
        if (fe_is_zero(diff)) point_double(r, a);
        else point_set_infinity(r);
        return;
    }
    fe_sub(R, S2, S1);
    fe_sqr(HH, H);
    fe_mul(HHH, H, HH);
    fe_mul(V, U1, HH);
    fe_add(twoV, V, V);
    fe_sqr(X3, R);
    fe_sub(X3, X3, HHH);
    fe_sub(X3, X3, twoV);
    fe_sub(t, V, X3);
    fe_mul(t, R, t);
    fe_mul(s, S1, HHH);
    fe_sub(Y3, t, s);
    fe_mul(Z3, a->z, b->z);
    fe_mul(Z3, Z3, H);
    fe_copy(r->x, X3);
    fe_copy(r->y, Y3);
    fe_copy(r->z, Z3);
    r->infinity = 0;
}

static int scalar_bit(const uint64_t k[9], int i) {
    return (int)((k[i >> 6] >> (i & 63)) & 1);
}

static void scalar_mult(point *r, const uint64_t k[9], const point *base) {
    point g = *base;
    point_set_infinity(r);
    for (int i = 520; i >= 0; i--) {
        point_double(r, r);
        if (scalar_bit(k, i)) point_add(r, r, &g);
    }
}

static void point_to_affine(fe x, fe y, const point *p) {
    fe zinv, z2, z3;
    if (p->infinity) abort();
    fe_inv(zinv, p->z);
    fe_sqr(z2, zinv);
    fe_mul(z3, z2, zinv);
    fe_mul(x, p->x, z2);
    fe_mul(y, p->y, z3);
}

static int expect_fe(const char *name, const fe got, const uint64_t exp[9]) {
    if (fe_eq(got, exp)) return 1;
    printf("FAIL %s\n", name);
    print_fe("got", got);
    print_fe("exp", exp);
    return 0;
}

static int expect_point(const char *name, const point *p, const uint64_t ex[9], const uint64_t ey[9]) {
    fe x, y;
    if (p->infinity) {
        printf("FAIL %s is infinity\n", name);
        return 0;
    }
    point_to_affine(x, y, p);
    int ok = 1;
    if (!fe_eq(x, ex)) {
        printf("FAIL %s x\n", name);
        print_fe("got", x);
        print_fe("exp", ex);
        ok = 0;
    }
    if (!fe_eq(y, ey)) {
        printf("FAIL %s y\n", name);
        print_fe("got", y);
        print_fe("exp", ey);
        ok = 0;
    }
    return ok;
}

static int on_curve(const fe x, const fe y) {
    fe y2, x2, x3, rhs;
    fe_sqr(y2, y);
    fe_sqr(x2, x);
    fe_mul(x3, x2, x);
    fe_set_u64(rhs, CURVE_B);
    fe_add(rhs, x3, rhs);
    return fe_eq(y2, rhs);
}

static int run_field(void) {
    int ok = 1;
    fe r;
    for (size_t i = 0; i < sizeof secp521k1_add_vecs / sizeof secp521k1_add_vecs[0]; i++) {
        fe_add(r, secp521k1_add_vecs[i].a, secp521k1_add_vecs[i].b);
        if (!expect_fe("add", r, secp521k1_add_vecs[i].r)) ok = 0;
    }
    for (size_t i = 0; i < sizeof secp521k1_sub_vecs / sizeof secp521k1_sub_vecs[0]; i++) {
        fe_sub(r, secp521k1_sub_vecs[i].a, secp521k1_sub_vecs[i].b);
        if (!expect_fe("sub", r, secp521k1_sub_vecs[i].r)) ok = 0;
    }
    for (size_t i = 0; i < sizeof secp521k1_mul_vecs / sizeof secp521k1_mul_vecs[0]; i++) {
        fe_mul(r, secp521k1_mul_vecs[i].a, secp521k1_mul_vecs[i].b);
        if (!expect_fe("mul", r, secp521k1_mul_vecs[i].r)) ok = 0;
    }
    if (SECP521K1_CHECK_GROUP) {
        fe two, inv, prod, one;
        fe_set_u64(two, 2);
        fe_inv(inv, two);
        fe_mul(prod, inv, two);
        fe_set_u64(one, 1);
        if (!fe_eq(prod, one)) {
            printf("FAIL inv(2)*2\n");
            ok = 0;
        }
    }
    return ok;
}

static int run_group(void) {
    int ok = 1;
    point G, D, S, A, N, T;
    point_set_affine(&G, secp521k1_Gx, secp521k1_Gy);
    if (!on_curve(secp521k1_Gx, secp521k1_Gy)) {
        printf("FAIL G not on curve\n");
        ok = 0;
    }
    point_double(&D, &G);
    if (!expect_point("2G double", &D, secp521k1_2Gx, secp521k1_2Gy)) ok = 0;
    point_add(&S, &G, &G);
    if (!expect_point("2G add", &S, secp521k1_2Gx, secp521k1_2Gy)) ok = 0;
    point_add(&A, &D, &G);
    if (!expect_point("3G add 2G+G", &A, secp521k1_3Gx, secp521k1_3Gy)) ok = 0;
    point_add(&A, &G, &D);
    if (!expect_point("3G add G+2G", &A, secp521k1_3Gx, secp521k1_3Gy)) ok = 0;

    fe negy;
    fe_set_u64(negy, 0);
    fe_sub(negy, negy, secp521k1_Gy);
    point_set_affine(&N, secp521k1_Gx, negy);
    point_add(&T, &G, &N);
    if (!T.infinity) {
        printf("FAIL G+(-G)\n");
        ok = 0;
    }

    uint64_t two[9] = {2};
    uint64_t three[9] = {3};
    scalar_mult(&S, two, &G);
    if (!expect_point("scalar 2", &S, secp521k1_2Gx, secp521k1_2Gy)) ok = 0;
    scalar_mult(&S, three, &G);
    if (!expect_point("scalar 3", &S, secp521k1_3Gx, secp521k1_3Gy)) ok = 0;
    return ok;
}

static int run_order(void) {
    point G, R;
    point_set_affine(&G, secp521k1_Gx, secp521k1_Gy);
    printf("computing n*G\n");
    fflush(stdout);
    scalar_mult(&R, secp521k1_n, &G);
    if (!R.infinity) {
        printf("FAIL n*G is not infinity\n");
        return 0;
    }
    uint64_t one[9] = {1};
    scalar_mult(&R, one, &G);
    if (!expect_point("scalar 1", &R, secp521k1_Gx, secp521k1_Gy)) return 0;
    return 1;
}

int main(void) {
    int ok = 1;
    printf("field c = %llu  b = %llu\n", (unsigned long long)FIELD_C, (unsigned long long)CURVE_B);
    if (!run_field()) ok = 0;
    else printf("field ok\n");
    if (SECP521K1_CHECK_GROUP) {
        if (!run_group()) ok = 0;
        else printf("group ok\n");
    }
    if (SECP521K1_CHECK_ORDER) {
        if (!run_order()) ok = 0;
        else printf("order ok\n");
    }
    if (!ok) {
        printf("FAILED\n");
        return 1;
    }
    printf("all checks passed\n");
    return 0;
}
