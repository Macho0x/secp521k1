/* secp521k1
 * y^2 = x^3 + b over F_p, p = 2^521 - c, c ≡ 1 (mod 12).
 * b, c, n, and G are the smallest result of gen_secp521k1.py:
 *   p = 2^521 - 43411369, b = 10,
 *   G from SHA-512("secp521k1 generator:1"), even y.
 *
 * Field elements are nine little-endian uint64 limbs, canonical in [0, p).
 * c < 2^32, so 2^521 ≡ c folds in a fixed number of passes.
 * Secret scalar multiplication is a constant-time GLV window.
 * Public verification uses a variable-time GLV wNAF.
 * n and the twist prime are Miller-Rabin probable primes (64 prime bases),
 * not ECPP certificates.
 */

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "secp521k1_params.h"
#include "secp521k1_glv.h"

#define SECP521K1_VERSION "0.1.0"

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

/* ~0 if a >= p, else 0. A product of two reduced elements needs two folds
 * and then at most one subtraction: the folded value is < 2^521 < 2p. */
static uint64_t fe_ge_p_mask(const fe a) {
    unsigned __int128 carry = (unsigned __int128)a[0] + FIELD_C;
    for (int i = 1; i < 8; i++)
        carry = (unsigned __int128)a[i] + (carry >> 64);
    carry = (unsigned __int128)a[8] + (carry >> 64);
    uint64_t ge = (a[8] >> 9) | (uint64_t)(carry >> 9);
    uint64_t nz = (ge | (0 - ge)) >> 63;
    return 0 - nz;
}

static int fe_ge_p(const fe a) { return (int)(fe_ge_p_mask(a) & 1); }

static void fe_sub_p_masked(fe r, uint64_t mask) {
    fe p;
    fe_set_p(p);
    uint64_t borrow = 0;
    for (int i = 0; i < LIMBS; i++) {
        unsigned __int128 sub = (unsigned __int128)(p[i] & mask) + borrow;
        unsigned __int128 cur = r[i];
        borrow = cur < sub;
        r[i] = (uint64_t)(cur - sub);
    }
}

static void fe_normalize(fe r, uint64_t wide[18]) {
    fold_once(wide);
    fold_once(wide);
    memcpy(r, wide, sizeof(fe));
    fe_sub_p_masked(r, fe_ge_p_mask(r));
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
        unsigned __int128 sub = (unsigned __int128)b[i] + borrow;
        unsigned __int128 cur = a[i];
        borrow = cur < sub;
        tmp[i] = (uint64_t)(cur - sub);
    }
    fe p;
    fe_set_p(p);
    uint64_t mask = 0 - borrow;
    unsigned __int128 carry = 0;
    for (int i = 0; i < LIMBS; i++) {
        carry += (unsigned __int128)tmp[i] + (p[i] & mask);
        tmp[i] = (uint64_t)carry;
        carry >>= 64;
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
            spill += (unsigned)(next < sum);
            sum = next;
        }
        wide[k] = (uint64_t)sum;
        carry = (sum >> 64) + ((unsigned __int128)spill << 64);
    }
    if (carry) abort();
    fe_normalize(r, wide);
}

static void fe_sqr(fe r, const fe a) {
    uint64_t wide[18];
    unsigned __int128 carry = 0;
    for (int k = 0; k < 18; k++) {
        unsigned __int128 sum = carry;
        unsigned spill = 0;
        int i_lo = k > 8 ? k - 8 : 0;
        int i_hi = k < LIMBS ? k : 8;
        for (int i = i_lo; i <= i_hi; i++) {
            int j = k - i;
            if (i > j) break;
            unsigned __int128 prod = (unsigned __int128)a[i] * a[j];
            if (i != j) {
                spill += (unsigned)(prod >> 127);
                prod <<= 1;
            }
            unsigned __int128 next = sum + prod;
            spill += (unsigned)(next < sum);
            sum = next;
        }
        wide[k] = (uint64_t)sum;
        carry = (sum >> 64) + ((unsigned __int128)spill << 64);
    }
    if (carry) abort();
    fe_normalize(r, wide);
}

/* Signed 576-bit integer, two's complement, little-endian. Field and scalar
 * values used here stay inside about 523 bits, so the top bits are sign. */
typedef struct {
    uint64_t l[9];
} bi;

#define INV_STEPS 1536

static uint64_t ct_eq_mask(uint64_t a, uint64_t b) {
    uint64_t x = a ^ b;
    uint64_t nz = (x | (0 - x)) >> 63;
    return 0 - (nz ^ 1);
}

static uint64_t ct_nz_mask(uint64_t x) {
    return 0 - ((x | (0 - x)) >> 63);
}

static uint64_t ct_gt_mask(uint64_t a, uint64_t b) {
    unsigned __int128 diff = (unsigned __int128)b - (unsigned __int128)a;
    return (uint64_t)(diff >> 64);
}

static uint64_t limbs_ge_mask(const uint64_t a[9], const uint64_t b[9]) {
    uint64_t gt = 0;
    uint64_t lt = 0;
    for (int i = 8; i >= 0; i--) {
        uint64_t ag = ct_gt_mask(a[i], b[i]);
        uint64_t bg = ct_gt_mask(b[i], a[i]);
        uint64_t open = ~(gt | lt);
        gt |= open & ag;
        lt |= open & bg;
    }
    return gt | ~(gt | lt);
}

static void limbs_sub_masked(uint64_t r[9], const uint64_t mod[9], uint64_t mask) {
    uint64_t borrow = 0;
    for (int i = 0; i < 9; i++) {
        unsigned __int128 sub = (unsigned __int128)(mod[i] & mask) + borrow;
        unsigned __int128 cur = r[i];
        borrow = cur < sub;
        r[i] = (uint64_t)(cur - sub);
    }
}

static void bi_clear(bi *r) { memset(r, 0, sizeof *r); }

static void bi_set_u64(bi *r, uint64_t v) {
    bi_clear(r);
    r->l[0] = v;
}

static void bi_set_limbs(bi *r, const uint64_t a[9]) { memcpy(r->l, a, sizeof r->l); }

static uint64_t bi_sign_mask(const bi *a) { return 0 - (a->l[8] >> 63); }

static uint64_t bi_is_zero(const bi *a) {
    uint64_t x = 0;
    for (int i = 0; i < 9; i++) x |= a->l[i];
    return x == 0;
}

static void bi_cmov(bi *r, const bi *a, uint64_t mask) {
    uint64_t inv = ~mask;
    for (int i = 0; i < 9; i++) r->l[i] = (r->l[i] & inv) | (a->l[i] & mask);
}

static void bi_cond_swap(bi *a, bi *b, uint64_t mask) {
    for (int i = 0; i < 9; i++) {
        uint64_t d = (a->l[i] ^ b->l[i]) & mask;
        a->l[i] ^= d;
        b->l[i] ^= d;
    }
}

static void bi_add(bi *r, const bi *a, const bi *b) {
    bi t;
    unsigned __int128 c = 0;
    for (int i = 0; i < 9; i++) {
        c += a->l[i];
        c += b->l[i];
        t.l[i] = (uint64_t)c;
        c >>= 64;
    }
    *r = t;
}

static void bi_sub(bi *r, const bi *a, const bi *b) {
    bi nb;
    uint64_t carry = 1;
    for (int i = 0; i < 9; i++) {
        unsigned __int128 v = (unsigned __int128)~b->l[i] + carry;
        nb.l[i] = (uint64_t)v;
        carry = (uint64_t)(v >> 64);
    }
    bi_add(r, a, &nb);
}

static void bi_cond_neg(bi *r, uint64_t mask) {
    bi n;
    bi_clear(&n);
    bi_sub(&n, &n, r);
    bi_cmov(r, &n, mask);
}

static void bi_cond_add(bi *r, const bi *a, uint64_t mask) {
    bi t;
    unsigned __int128 c = 0;
    for (int i = 0; i < 9; i++) {
        c += r->l[i];
        c += a->l[i] & mask;
        t.l[i] = (uint64_t)c;
        c >>= 64;
    }
    *r = t;
}

static void bi_sar1(bi *r) {
    uint64_t prev = r->l[8] >> 63;
    for (int i = 8; i >= 0; i--) {
        uint64_t cur = r->l[i];
        r->l[i] = (cur >> 1) | (prev << 63);
        prev = cur & 1;
    }
}

static uint64_t bi_is_m1_mask(const bi *a) {
    uint64_t x = 0;
    for (int i = 0; i < 9; i++) x |= a->l[i] ^ ~(uint64_t)0;
    uint64_t nz = (x | (0 - x)) >> 63;
    return 0 - (nz ^ 1);
}

static int bi_is_pm1(const bi *a) {
    uint64_t one = a->l[0] ^ 1;
    uint64_t mon = 0;
    for (int i = 1; i < 9; i++) one |= a->l[i];
    for (int i = 0; i < 9; i++) mon |= a->l[i] ^ ~(uint64_t)0;
    return one == 0 || mon == 0;
}

/* One plus-minus step. f stays odd. g and the cofactor vg are updated so
 * vg * a ≡ g (mod m) when the inputs had that shape. Branches follow the
 * limb bits only through masks. */
static void inv_step(bi *f, bi *g, bi *vf, bi *vg, const bi *mod, int64_t *delta) {
    uint64_t du = (uint64_t)*delta;
    uint64_t nz = (du | (0 - du)) >> 63;
    uint64_t pos = nz & (1u - (uint64_t)(du >> 63));
    uint64_t swap = 0 - (pos & (g->l[0] & 1));
    bi_cond_swap(f, g, swap);
    bi_cond_neg(g, swap);
    bi_cond_swap(vf, vg, swap);
    bi_cond_neg(vg, swap);
    int64_t flipped = -*delta;
    uint64_t dm = ((uint64_t)*delta ^ (uint64_t)flipped) & swap;
    *delta = (int64_t)((uint64_t)*delta ^ dm);

    uint64_t godd = 0 - (g->l[0] & 1);
    bi_cond_add(g, f, godd);
    bi_cond_add(vg, vf, godd);
    bi_sar1(g);
    uint64_t vodd = 0 - (vg->l[0] & 1);
    bi_cond_add(vg, mod, vodd);
    bi_sar1(vg);
    *delta += 1;
}

static void bi_to_mod(uint64_t r[9], const bi *a, const bi *mod) {
    bi t = *a;
    for (int i = 0; i < 4; i++) bi_cond_add(&t, mod, bi_sign_mask(&t));
    for (int i = 0; i < 4; i++) limbs_sub_masked(t.l, mod->l, limbs_ge_mask(t.l, mod->l));
    memcpy(r, t.l, sizeof t.l);
}

static void inv_finish(uint64_t r[9], bi *vf, const bi *f, const bi *mod) {
    bi_cond_neg(vf, bi_is_m1_mask(f));
    bi_to_mod(r, vf, mod);
}

static void inv_ct(uint64_t r[9], const uint64_t a[9], const uint64_t mod[9]) {
    bi f, g, vf, vg, m;
    bi_set_limbs(&f, mod);
    bi_set_limbs(&g, a);
    bi_clear(&vf);
    bi_set_u64(&vg, 1);
    bi_set_limbs(&m, mod);
    int64_t delta = 1;
    for (int i = 0; i < INV_STEPS; i++) inv_step(&f, &g, &vf, &vg, &m, &delta);
    inv_finish(r, &vf, &f, &m);
}

static void inv_var(uint64_t r[9], const uint64_t a[9], const uint64_t mod[9]) {
    bi f, g, vf, vg, m;
    bi_set_limbs(&f, mod);
    bi_set_limbs(&g, a);
    bi_clear(&vf);
    bi_set_u64(&vg, 1);
    bi_set_limbs(&m, mod);
    int64_t delta = 1;
    for (int i = 0; i < INV_STEPS; i++) {
        if (bi_is_zero(&g) && bi_is_pm1(&f)) break;
        inv_step(&f, &g, &vf, &vg, &m, &delta);
    }
    inv_finish(r, &vf, &f, &m);
}

static void fe_inv(fe r, const fe a) {
    fe prime;
    fe_set_p(prime);
    inv_ct(r, a, prime);
}

static void fe_inv_var(fe r, const fe a) {
    fe prime;
    fe_set_p(prime);
    inv_var(r, a, prime);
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

static uint64_t fe_zero_mask(const fe a) {
    uint64_t x = 0;
    for (int i = 0; i < LIMBS; i++) x |= a[i];
    uint64_t nz = (x | (0 - x)) >> 63;
    return 0 - (nz ^ 1);
}

static void fe_cmov(fe r, const fe a, uint64_t mask) {
    uint64_t inv = ~mask;
    for (int i = 0; i < LIMBS; i++) r[i] = (r[i] & inv) | (a[i] & mask);
}

static void fe_cond_neg(fe r, uint64_t mask) {
    fe z, n;
    fe_set_u64(z, 0);
    fe_sub(n, z, r);
    fe_cmov(r, n, mask);
}

static void point_cmov(point *r, const point *a, uint64_t mask) {
    fe_cmov(r->x, a->x, mask);
    fe_cmov(r->y, a->y, mask);
    fe_cmov(r->z, a->z, mask);
    uint64_t ri = (uint64_t)r->infinity;
    uint64_t ai = (uint64_t)a->infinity & 1u;
    r->infinity = (int)((ri & ~mask) | (ai & mask));
}

/* Jacobian double. Infinity and y = 0 become infinity. No branch on the point. */
static void point_double_ct(point *r, const point *p) {
    point src = *p;
    fe A, B, C, D, X3, Y3, Z3, t;
    fe_sqr(A, src.y);
    fe_mul(B, src.x, A);
    fe_add(B, B, B);
    fe_add(B, B, B);
    fe_sqr(C, A);
    fe_add(C, C, C);
    fe_add(C, C, C);
    fe_add(C, C, C);
    fe_sqr(D, src.x);
    fe_add(t, D, D);
    fe_add(D, t, D);
    fe_sqr(X3, D);
    fe_sub(X3, X3, B);
    fe_sub(X3, X3, B);
    fe_sub(t, B, X3);
    fe_mul(Y3, D, t);
    fe_sub(Y3, Y3, C);
    fe_add(Z3, src.y, src.y);
    fe_mul(Z3, Z3, src.z);
    fe_copy(r->x, X3);
    fe_copy(r->y, Y3);
    fe_copy(r->z, Z3);
    r->infinity = 0;
    point inf;
    point_set_infinity(&inf);
    uint64_t make_inf = (0 - (uint64_t)(src.infinity & 1)) | fe_zero_mask(src.y);
    point_cmov(r, &inf, make_inf);
}

/* Jacobian add. Equal points double, negatives and infinities are selected
 * with masks, so the scalar can be the thing that makes two points equal. */
static void point_add_ct(point *r, const point *a_in, const point *b_in) {
    point a = *a_in;
    point b = *b_in;
    fe Z1Z1, Z2Z2, U1, U2, S1, S2, H, Rv, HH, HHH, V, twoV, X3, Y3, Z3, t, s;
    fe_sqr(Z1Z1, a.z);
    fe_sqr(Z2Z2, b.z);
    fe_mul(U1, a.x, Z2Z2);
    fe_mul(U2, b.x, Z1Z1);
    fe_mul(S1, a.y, b.z);
    fe_mul(S1, S1, Z2Z2);
    fe_mul(S2, b.y, a.z);
    fe_mul(S2, S2, Z1Z1);
    fe_sub(H, U2, U1);
    fe_sub(Rv, S2, S1);
    fe_sqr(HH, H);
    fe_mul(HHH, H, HH);
    fe_mul(V, U1, HH);
    fe_add(twoV, V, V);
    fe_sqr(X3, Rv);
    fe_sub(X3, X3, HHH);
    fe_sub(X3, X3, twoV);
    fe_sub(t, V, X3);
    fe_mul(t, Rv, t);
    fe_mul(s, S1, HHH);
    fe_sub(Y3, t, s);
    fe_mul(Z3, a.z, b.z);
    fe_mul(Z3, Z3, H);
    fe_copy(r->x, X3);
    fe_copy(r->y, Y3);
    fe_copy(r->z, Z3);
    r->infinity = 0;

    point dbl, inf;
    point_double_ct(&dbl, &a);
    point_set_infinity(&inf);
    uint64_t ainf = 0 - (uint64_t)(a.infinity & 1);
    uint64_t binf = 0 - (uint64_t)(b.infinity & 1);
    uint64_t hz = fe_zero_mask(H);
    uint64_t rz = fe_zero_mask(Rv);
    uint64_t alive = ~ainf & ~binf;
    point_cmov(r, &dbl, hz & rz & alive);
    point_cmov(r, &inf, hz & ~rz & alive);
    point_cmov(r, &b, ainf);
    point_cmov(r, &a, binf);
}

static void point_lookup(point *r, const point tab[16], uint64_t digit) {
    point_set_infinity(r);
    for (uint64_t i = 0; i < 16; i++) point_cmov(r, &tab[i], ct_eq_mask(digit, i));
}

static void jac_table(point tab[16], const point *base) {
    tab[0] = *base;
    tab[1] = *base;
    point_double(&tab[2], base);
    for (int i = 3; i < 16; i++) point_add(&tab[i], &tab[i - 1], base);
}

static void mul_wide(uint64_t wide[18], const uint64_t a[9], const uint64_t b[9]) {
    unsigned __int128 carry = 0;
    for (int k = 0; k < 18; k++) {
        unsigned __int128 sum = carry;
        unsigned spill = 0;
        int i_lo = k > 8 ? k - 8 : 0;
        int i_hi = k < 9 ? k : 8;
        for (int i = i_lo; i <= i_hi; i++) {
            unsigned __int128 prod = (unsigned __int128)a[i] * b[k - i];
            unsigned __int128 next = sum + prod;
            spill += (unsigned)(next < sum);
            sum = next;
        }
        wide[k] = (uint64_t)sum;
        carry = (sum >> 64) + ((unsigned __int128)spill << 64);
    }
    if (carry) abort();
}

static void add_limbs_wide(uint64_t wide[18], const uint64_t a[9]) {
    unsigned __int128 c = 0;
    for (int i = 0; i < 9; i++) {
        c += wide[i];
        c += a[i];
        wide[i] = (uint64_t)c;
        c >>= 64;
    }
    for (int i = 9; i < 18; i++) {
        c += wide[i];
        wide[i] = (uint64_t)c;
        c >>= 64;
    }
}

static void n_half(uint64_t h[9]) {
    uint64_t carry = 0;
    for (int i = 8; i >= 0; i--) {
        uint64_t limb = secp521k1_n[i];
        h[i] = (limb >> 1) | (carry << 63);
        carry = limb & 1;
    }
}

/* q = floor(num / n). num is 18 limbs. The quotient we use fits in 9 limbs. */
static void div_n_ct(uint64_t q[9], const uint64_t num[18]) {
    uint64_t rem[9] = {0};
    memset(q, 0, 9 * sizeof(uint64_t));
    for (int i = 18 * 64 - 1; i >= 0; i--) {
        uint64_t bit = (num[i >> 6] >> (i & 63)) & 1;
        uint64_t carry = bit;
        for (int j = 0; j < 9; j++) {
            uint64_t next = rem[j] >> 63;
            rem[j] = (rem[j] << 1) | carry;
            carry = next;
        }
        uint64_t ge = limbs_ge_mask(rem, secp521k1_n);
        limbs_sub_masked(rem, secp521k1_n, ge);
        if (i < 576) q[i >> 6] |= (ge & 1ULL) << (i & 63);
    }
}

static void round_div_n(uint64_t q[9], const uint64_t k[9], const uint64_t coeff[9]) {
    uint64_t prod[18], half[9];
    mul_wide(prod, k, coeff);
    n_half(half);
    add_limbs_wide(prod, half);
    div_n_ct(q, prod);
}

static void bi_mul_pos(bi *r, const uint64_t a[9], const uint64_t b[9]) {
    uint64_t prod[18];
    mul_wide(prod, a, b);
    bi_clear(r);
    memcpy(r->l, prod, sizeof r->l);
}

/* k = k1 + k2*lambda (mod n), with |k1| and |k2| below 2^260.
 * k is already in [0, n). */
static void glv_split(bi *k1, bi *k2, const uint64_t k[9]) {
    uint64_t c1[9], c2[9];
    bi t, acc;
    round_div_n(c1, k, glv_b2);
    round_div_n(c2, k, glv_b1);
    bi_set_limbs(&acc, k);
    bi_mul_pos(&t, c1, glv_a1);
    bi_sub(k1, &acc, &t);
    bi_mul_pos(&t, c2, glv_b1);
    bi_sub(k1, k1, &t);
    bi_mul_pos(&t, c1, glv_b1);
    bi_clear(&acc);
    bi_sub(&acc, &acc, &t);
    bi_mul_pos(&t, c2, glv_b2);
    bi_add(k2, &acc, &t);
}

static void bi_abs(bi *r, uint64_t *sign, const bi *a) {
    *sign = bi_sign_mask(a);
    *r = *a;
    bi_cond_neg(r, *sign);
}

static uint64_t nibble4(const bi *a, int index) {
    int limb = index >> 4;
    int sh = (index & 15) * 4;
    return (a->l[limb] >> sh) & 15;
}

static void mod_n_small(uint64_t r[9], const uint64_t k[9]) {
    memcpy(r, k, 9 * sizeof(uint64_t));
    limbs_sub_masked(r, secp521k1_n, limbs_ge_mask(r, secp521k1_n));
    limbs_sub_masked(r, secp521k1_n, limbs_ge_mask(r, secp521k1_n));
}

static int fe_is_one(const fe a) {
    uint64_t d = a[0] ^ 1;
    for (int i = 1; i < LIMBS; i++) d |= a[i];
    return d == 0;
}

/* |ki| < 2^260, so bits [0, 260) are 65 nibbles. */
#define GLV_NIBBLES 65

static void scalar_mult(point *r, const uint64_t k_in[9], const point *base) {
    if (base->infinity) {
        point_set_infinity(r);
        return;
    }
    if (!fe_is_one(base->z)) abort();

    uint64_t k[9];
    mod_n_small(k, k_in);
    bi s1, s2, a1, a2;
    uint64_t n1, n2;
    glv_split(&s1, &s2, k);
    bi_abs(&a1, &n1, &s1);
    bi_abs(&a2, &n2, &s2);

    point b1, b2;
    b1 = *base;
    fe_cond_neg(b1.y, n1);
    b2 = *base;
    fe_mul(b2.x, base->x, glv_beta);
    fe_cond_neg(b2.y, n2);

    point t1[16], t2[16];
    jac_table(t1, &b1);
    jac_table(t2, &b2);

    point R;
    point_set_infinity(&R);
    for (int nib = GLV_NIBBLES - 1; nib >= 0; nib--) {
        for (int d = 0; d < 4; d++) point_double_ct(&R, &R);
        point T, sum;
        uint64_t d1 = nibble4(&a1, nib);
        point_lookup(&T, t1, d1);
        point_add_ct(&sum, &R, &T);
        point_cmov(&R, &sum, ct_nz_mask(d1));
        uint64_t d2 = nibble4(&a2, nib);
        point_lookup(&T, t2, d2);
        point_add_ct(&sum, &R, &T);
        point_cmov(&R, &sum, ct_nz_mask(d2));
    }
    *r = R;
}

static int scalar_bit(const uint64_t k[9], int i) {
    return (int)((k[i >> 6] >> (i & 63)) & 1);
}

/* Variable-time binary ladder. Tests compare it with scalar_mult. */
static void scalar_mult_ref(point *r, const uint64_t k[9], const point *base) {
    point g = *base;
    point_set_infinity(r);
    for (int i = 520; i >= 0; i--) {
        point_double(r, r);
        if (scalar_bit(k, i)) point_add(r, r, &g);
    }
}

static void shr1_9(uint64_t a[9]) {
    uint64_t prev = 0;
    for (int i = 8; i >= 0; i--) {
        uint64_t cur = a[i];
        a[i] = (cur >> 1) | (prev << 63);
        prev = cur & 1;
    }
}

static void add_u64_9(uint64_t a[9], uint64_t v) {
    unsigned __int128 c = v;
    for (int i = 0; i < 9; i++) {
        c += a[i];
        a[i] = (uint64_t)c;
        c >>= 64;
    }
}

static void sub_u64_9(uint64_t a[9], uint64_t v) {
    uint64_t borrow = 0;
    unsigned __int128 sub = v;
    for (int i = 0; i < 9; i++) {
        unsigned __int128 cur = a[i];
        unsigned __int128 s = sub + borrow;
        borrow = cur < s;
        a[i] = (uint64_t)(cur - s);
        sub = 0;
    }
}

static void wnaf5(int8_t d[264], const uint64_t in[9]) {
    uint64_t k[9];
    memcpy(k, in, sizeof k);
    for (int i = 0; i < 264; i++) {
        if ((k[0] & 1) == 0) {
            d[i] = 0;
            shr1_9(k);
            continue;
        }
        int m = (int)(k[0] & 31);
        if (m >= 16) m -= 32;
        d[i] = (int8_t)m;
        if (m >= 0) sub_u64_9(k, (uint64_t)m);
        else add_u64_9(k, (uint64_t)(-m));
        shr1_9(k);
    }
}

static void point_phi(point *r, const point *p) {
    *r = *p;
    if (!p->infinity) fe_mul(r->x, p->x, glv_beta);
}

static void point_neg(point *r, const point *p) {
    *r = *p;
    if (p->infinity) return;
    fe z;
    fe_set_u64(z, 0);
    fe_sub(r->y, z, p->y);
}

static void odd_multiples(point tab[8], const point *p) {
    point dbl;
    point_double(&dbl, p);
    tab[0] = *p;
    for (int i = 1; i < 8; i++) point_add(&tab[i], &tab[i - 1], &dbl);
}

/* Variable-time u1*G + u2*Q. Scalars are public. GLV plus width-5 wNAF. */
static void scalar_mult_public(point *r, const uint64_t u1_in[9], const point *g,
                               const uint64_t u2_in[9], const point *q) {
    uint64_t u1[9], u2[9];
    mod_n_small(u1, u1_in);
    mod_n_small(u2, u2_in);
    bi s[4];
    glv_split(&s[0], &s[1], u1);
    glv_split(&s[2], &s[3], u2);

    const point *src[4] = {g, g, q, q};
    point base[4];
    uint64_t mag[4][9];
    int8_t naf[4][264];
    for (int i = 0; i < 4; i++) {
        uint64_t sign;
        bi abs;
        bi_abs(&abs, &sign, &s[i]);
        memcpy(mag[i], abs.l, sizeof mag[i]);
        if (i & 1) point_phi(&base[i], src[i]);
        else base[i] = *src[i];
        if (sign & 1) point_neg(&base[i], &base[i]);
        wnaf5(naf[i], mag[i]);
    }

    point odd[4][8];
    for (int i = 0; i < 4; i++) odd_multiples(odd[i], &base[i]);

    point_set_infinity(r);
    for (int bit = 263; bit >= 0; bit--) {
        point_double(r, r);
        for (int i = 0; i < 4; i++) {
            int dig = naf[i][bit];
            if (dig == 0) continue;
            int idx = (dig < 0 ? -dig : dig) - 1;
            idx /= 2;
            if (dig > 0) {
                point_add(r, r, &odd[i][idx]);
            } else {
                point neg;
                point_neg(&neg, &odd[i][idx]);
                point_add(r, r, &neg);
            }
        }
    }
}

static void point_to_affine_with(fe x, fe y, const point *p, int variable_time) {
    fe zinv, z2, z3;
    if (p->infinity) abort();
    if (variable_time) fe_inv_var(zinv, p->z);
    else fe_inv(zinv, p->z);
    fe_sqr(z2, zinv);
    fe_mul(z3, z2, zinv);
    fe_mul(x, p->x, z2);
    fe_mul(y, p->y, z3);
}

static void point_to_affine(fe x, fe y, const point *p) {
    point_to_affine_with(x, y, p, 0);
}

static void point_to_affine_var(fe x, fe y, const point *p) {
    point_to_affine_with(x, y, p, 1);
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
    {
        fe zero, prime;
        fe_set_u64(zero, 0);
        fe_set_p(prime);
        if (fe_ge_p(zero) || !fe_ge_p(prime)) {
            printf("FAIL ge_p\n");
            ok = 0;
        }
        fe sq, prod;
        fe_sqr(sq, secp521k1_Gx);
        fe_mul(prod, secp521k1_Gx, secp521k1_Gx);
        if (!fe_eq(sq, prod)) {
            printf("FAIL sqr\n");
            ok = 0;
        }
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
        fe_inv_var(inv, two);
        fe_mul(prod, inv, two);
        if (!fe_eq(prod, one)) {
            printf("FAIL inv_var(2)*2\n");
            ok = 0;
        }
        uint64_t rng = 0x123456789abcdefULL;
        for (int ntry = 0; ntry < 64; ntry++) {
            fe a, ict, ivar, back;
            for (int i = 0; i < LIMBS; i++) {
                rng ^= rng << 7;
                rng ^= rng >> 9;
                rng ^= rng << 8;
                a[i] = rng;
            }
            a[8] &= 0x1ff;
            fe_sub_p_masked(a, fe_ge_p_mask(a));
            if (fe_is_zero(a)) a[0] = 1;
            fe_inv(ict, a);
            fe_inv_var(ivar, a);
            fe_mul(back, ict, a);
            if (!fe_eq(back, one) || !fe_eq(ict, ivar)) {
                printf("FAIL inv random %d\n", ntry);
                ok = 0;
                break;
            }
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

    uint64_t zero[9] = {0};
    scalar_mult(&S, zero, &G);
    if (!S.infinity) {
        printf("FAIL scalar 0\n");
        ok = 0;
    }

    uint64_t nm1[9];
    memcpy(nm1, secp521k1_n, sizeof nm1);
    nm1[0] -= 1;
    scalar_mult(&S, nm1, &G);
    if (!expect_point("scalar n-1", &S, secp521k1_Gx, negy)) ok = 0;

    uint64_t kref[9] = {
        0x0123456789abcdefULL, 0xfedcba9876543210ULL, 0x1111222233334444ULL,
        0x5555666677778888ULL, 0x9999aaaabbbbccccULL, 0, 0, 0, 0
    };
    point fast, slow, pub;
    fe ax, ay, bx, by;
    scalar_mult(&fast, kref, &G);
    scalar_mult_ref(&slow, kref, &G);
    point_to_affine(ax, ay, &fast);
    point_to_affine_var(bx, by, &slow);
    if (!fe_eq(ax, bx) || !fe_eq(ay, by)) {
        printf("FAIL glv vs binary\n");
        ok = 0;
    }
    scalar_mult_public(&pub, kref, &G, zero, &G);
    point_to_affine_var(bx, by, &pub);
    if (!fe_eq(ax, bx) || !fe_eq(ay, by)) {
        printf("FAIL public lincomb\n");
        ok = 0;
    }

    /* This scalar's halves meet in the middle of the window. */
    uint64_t kinf[9] = {
        0xaea148d2ff05be30ULL, 0x6108a1689ef30e0fULL, 0x302df80f599bc1a3ULL,
        0xcacb10ddd0aea9f6ULL, 0x2b5e0b7c3481b63cULL, 0x9f768808b17a92cbULL,
        0x8d3647888634e40bULL, 0x08769e9a4ceaf968ULL, 0
    };
    scalar_mult(&fast, kinf, &G);
    scalar_mult_ref(&slow, kinf, &G);
    point_to_affine(ax, ay, &fast);
    point_to_affine(bx, by, &slow);
    if (fast.infinity || !fe_eq(ax, bx) || !fe_eq(ay, by)) {
        printf("FAIL window through infinity\n");
        ok = 0;
    }

    uint64_t five[9] = {5};
    scalar_mult_public(&pub, two, &G, three, &G);
    scalar_mult_ref(&slow, five, &G);
    point_to_affine(ax, ay, &pub);
    point_to_affine(bx, by, &slow);
    if (!fe_eq(ax, bx) || !fe_eq(ay, by)) {
        printf("FAIL 2G+3G\n");
        ok = 0;
    }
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
    printf("secp521k1 %s\n", SECP521K1_VERSION);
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
