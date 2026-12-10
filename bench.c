/* Same benchmark rows as callebtc/secp384k1's ./bench and ./bench_internal.
 * Timed like their harness: 10 samples, report min / avg / max microseconds.
 * SECP521K1_BENCH_ITERS sets iterations per sample (their default is 20000).
 * field_mul and scalar_mul run iters*10, matching bench_internal.
 *
 * Nonce is one SHA-512(key || msg), not RFC6979. Field inverse is Fermat,
 * not SafeGCD. Scalar multiplication is binary double-and-add.
 * No Schnorr, recovery, or ElligatorSwift in this file.
 */

#define main secp521k1_selftest_main
#include "secp521k1.c"
#undef main

#include <openssl/sha.h>
#include <sys/time.h>

static volatile uint64_t bench_sink;

static int64_t gettime_i64(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return (int64_t)tv.tv_usec + (int64_t)tv.tv_sec * 1000000LL;
}

static int get_iters(int fallback) {
    const char *env = getenv("SECP521K1_BENCH_ITERS");
    if (!env) return fallback;
    char *end = NULL;
    long v = strtol(env, &end, 0);
    if (!end || *end || v <= 0) {
        fprintf(stderr, "SECP521K1_BENCH_ITERS is not a positive integer\n");
        exit(1);
    }
    return (int)v;
}

static int have_flag(int argc, char **argv, const char *flag) {
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], flag) == 0) return 1;
    }
    return 0;
}

static void print_number(double us) {
    printf("%14.6f", us);
}

static void run_benchmark(const char *name, void (*fn)(void *, int), void (*setup)(void *), void *data, int count, int iter) {
    double min = 1e300, max = 0, sum = 0;
    for (int i = 0; i < count; i++) {
        if (setup) setup(data);
        int64_t begin = gettime_i64();
        fn(data, iter);
        double us = (double)(gettime_i64() - begin) / (double)iter;
        if (us < min) min = us;
        if (us > max) max = us;
        sum += us;
    }
    printf("%-40s, ", name);
    print_number(min);
    printf(", ");
    print_number(sum / count);
    printf(", ");
    print_number(max);
    printf("\n");
    fflush(stdout);
}

typedef uint64_t sc[9];

static const uint64_t SC_DELTA[5] = {
    0x2055868456e1d0c1ULL,
    0xe5dff0eb43cfa3ecULL,
    0x1bea3ed717cb984cULL,
    0xbf5b9001caad7d51ULL,
    0x000000000000000dULL
};

static void sc_clear(sc r) { memset(r, 0, sizeof(sc)); }

static void sc_copy(sc r, const sc a) { memcpy(r, a, sizeof(sc)); }

static int sc_is_zero(const sc a) {
    uint64_t v = 0;
    for (int i = 0; i < 9; i++) v |= a[i];
    return v == 0;
}

static int sc_eq(const sc a, const sc b) {
    uint64_t v = 0;
    for (int i = 0; i < 9; i++) v |= a[i] ^ b[i];
    return v == 0;
}

static int sc_bit(const sc a, int i) {
    return (int)((a[i >> 6] >> (i & 63)) & 1);
}

static int sc_cmp(const sc a, const sc b) {
    for (int i = 8; i >= 0; i--) {
        if (a[i] > b[i]) return 1;
        if (a[i] < b[i]) return -1;
    }
    return 0;
}

static int sc_ge_n(const sc a) { return sc_cmp(a, secp521k1_n) >= 0; }

static void sc_sub_n(sc r) {
    uint64_t borrow = 0;
    for (int i = 0; i < 9; i++) {
        unsigned __int128 diff = (unsigned __int128)r[i] - secp521k1_n[i] - borrow;
        r[i] = (uint64_t)diff;
        borrow = (diff >> 64) ? 1 : 0;
    }
    if (borrow) abort();
}

static void sc_add(sc r, const sc a, const sc b) {
    sc t;
    unsigned __int128 carry = 0;
    for (int i = 0; i < 9; i++) {
        carry += (unsigned __int128)a[i] + b[i];
        t[i] = (uint64_t)carry;
        carry >>= 64;
    }
    if (carry) abort();
    if (sc_ge_n(t)) sc_sub_n(t);
    sc_copy(r, t);
}

static void sc_sub(sc r, const sc a, const sc b) {
    sc t;
    uint64_t borrow = 0;
    for (int i = 0; i < 9; i++) {
        unsigned __int128 diff = (unsigned __int128)a[i] - b[i] - borrow;
        t[i] = (uint64_t)diff;
        borrow = (diff >> 64) ? 1 : 0;
    }
    if (borrow) {
        unsigned __int128 carry = 0;
        for (int i = 0; i < 9; i++) {
            carry += (unsigned __int128)t[i] + secp521k1_n[i];
            t[i] = (uint64_t)carry;
            carry >>= 64;
        }
    }
    sc_copy(r, t);
}

static int below_521(const uint64_t wide[18]) {
    for (int i = 9; i < 18; i++) {
        if (wide[i]) return 0;
    }
    return (wide[8] >> 9) == 0;
}

static void split_521(const uint64_t wide[18], uint64_t low[9], uint64_t high[9]) {
    for (int i = 0; i < 8; i++) low[i] = wide[i];
    low[8] = wide[8] & 0x1ff;
    for (int i = 0; i < 9; i++) {
        uint64_t src = wide[8 + i];
        uint64_t next = (9 + i < 18) ? wide[9 + i] : 0;
        high[i] = (src >> 9) | (next << 55);
    }
}

static void mul_delta(uint64_t out[16], const uint64_t high[9]) {
    memset(out, 0, 16 * sizeof(uint64_t));
    for (int i = 0; i < 9; i++) {
        unsigned __int128 carry = 0;
        for (int j = 0; j < 5; j++) {
            carry += (unsigned __int128)out[i + j] + (unsigned __int128)high[i] * SC_DELTA[j];
            out[i + j] = (uint64_t)carry;
            carry >>= 64;
        }
        int k = i + 5;
        while (carry && k < 16) {
            carry += out[k];
            out[k] = (uint64_t)carry;
            carry >>= 64;
            k++;
        }
        if (carry) abort();
    }
}

static void sc_reduce(sc r, uint64_t wide[18]) {
    for (int round = 0; round < 6; round++) {
        if (below_521(wide)) break;
        uint64_t low[9], high[9], prod[16];
        split_521(wide, low, high);
        mul_delta(prod, high);
        memset(wide, 0, 18 * sizeof(uint64_t));
        unsigned __int128 carry = 0;
        for (int i = 0; i < 16; i++) {
            carry += prod[i];
            if (i < 9) carry += low[i];
            wide[i] = (uint64_t)carry;
            carry >>= 64;
        }
        if (carry) abort();
    }
    if (!below_521(wide)) abort();
    memcpy(r, wide, sizeof(sc));
    for (int i = 0; i < 4; i++) {
        if (!sc_ge_n(r)) return;
        sc_sub_n(r);
    }
    if (sc_ge_n(r)) abort();
}

static void sc_mul(sc r, const sc a, const sc b) {
    sc aa, bb;
    sc_copy(aa, a);
    sc_copy(bb, b);
    uint64_t wide[18];
    unsigned __int128 carry = 0;
    for (int k = 0; k < 18; k++) {
        unsigned __int128 sum = carry;
        unsigned spill = 0;
        int i_lo = k > 8 ? k - 8 : 0;
        int i_hi = k < 9 ? k : 8;
        for (int i = i_lo; i <= i_hi; i++) {
            unsigned __int128 prod = (unsigned __int128)aa[i] * bb[k - i];
            unsigned __int128 next = sum + prod;
            if (next < sum) spill++;
            sum = next;
        }
        wide[k] = (uint64_t)sum;
        carry = (sum >> 64) + ((unsigned __int128)spill << 64);
    }
    if (carry) abort();
    sc_reduce(r, wide);
}

static void sc_inv(sc r, const sc a) {
    sc exp, base, res;
    sc_copy(exp, secp521k1_n);
    exp[0] -= 2;
    sc_copy(base, a);
    sc_clear(res);
    res[0] = 1;
    for (int i = 520; i >= 0; i--) {
        sc_mul(res, res, res);
        if (sc_bit(exp, i)) sc_mul(res, res, base);
    }
    sc_copy(r, res);
}

static int sc_load_be(sc r, const uint8_t *be, size_t len) {
    uint64_t w[9] = {0};
    if (len > 72) return 0;
    for (size_t i = 0; i < len; i++) {
        unsigned carry = be[i];
        for (int j = 0; j < 9; j++) {
            unsigned __int128 v = (unsigned __int128)w[j] * 256u + carry;
            w[j] = (uint64_t)v;
            carry = (uint64_t)(v >> 64);
        }
        if (carry) return 0;
    }
    memcpy(r, w, sizeof(sc));
    return 1;
}

static void sc_load_be_mod(sc r, const uint8_t *be, size_t len) {
    if (!sc_load_be(r, be, len)) abort();
    for (int i = 0; i < 400; i++) {
        if (!sc_ge_n(r)) return;
        sc_sub_n(r);
    }
    abort();
}

static void sc_to_be(uint8_t be[66], const sc a) {
    sc t;
    sc_copy(t, a);
    for (int i = 65; i >= 0; i--) {
        be[i] = (uint8_t)t[0];
        uint64_t next = 0;
        for (int j = 8; j >= 0; j--) {
            uint64_t limb = t[j];
            t[j] = (limb >> 8) | (next << 56);
            next = limb & 0xff;
        }
    }
}

static int hex_val(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    abort();
}

static void sc_from_hex(sc r, const char *hex) {
    uint8_t be[66];
    memset(be, 0, sizeof be);
    size_t len = strlen(hex);
    for (size_t i = 0; i < len; i++) {
        size_t bit = (len - 1 - i) * 4;
        size_t byte = 65 - bit / 8;
        be[byte] |= (uint8_t)(hex_val(hex[i]) << (bit % 8));
    }
    sc_load_be_mod(r, be, 66);
}

static void fe_to_be(uint8_t be[66], const fe a) {
    fe t;
    fe_copy(t, a);
    for (int i = 65; i >= 0; i--) {
        be[i] = (uint8_t)t[0];
        uint64_t next = 0;
        for (int j = 8; j >= 0; j--) {
            uint64_t limb = t[j];
            t[j] = (limb >> 8) | (next << 56);
            next = limb & 0xff;
        }
    }
}

static void fe_from_be(fe r, const uint8_t be[66]) {
    fe_clear(r);
    for (int i = 0; i < 66; i++) {
        unsigned carry = be[i];
        for (int j = 0; j < 9; j++) {
            unsigned __int128 v = (unsigned __int128)r[j] * 256u + carry;
            r[j] = (uint64_t)v;
            carry = (uint64_t)(v >> 64);
        }
    }
}

static void fe_neg(fe r, const fe a) {
    fe z;
    fe_set_u64(z, 0);
    fe_sub(r, z, a);
}

static const uint64_t SQRT_EXP[9] = {
    0xffffffffff5a6616ULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0xffffffffffffffffULL,
    0x000000000000007fULL
};

static void fe_sqrt(fe r, const fe a) {
    fe base, res;
    fe_copy(base, a);
    fe_set_u64(res, 1);
    for (int i = 518; i >= 0; i--) {
        fe_sqr(res, res);
        if ((SQRT_EXP[i >> 6] >> (i & 63)) & 1) fe_mul(res, res, base);
    }
    fe_copy(r, res);
}

static void sc_from_fe(sc r, const fe a) {
    memcpy(r, a, sizeof(sc));
    if (sc_ge_n(r)) sc_sub_n(r);
    if (sc_ge_n(r)) abort();
}

static void load_generator(point *G) {
    point_set_affine(G, secp521k1_Gx, secp521k1_Gy);
}

static void scalar_mult_joint(point *r, const sc u1, const point *g, const sc u2, const point *q) {
    point gg = *g;
    point qq = *q;
    point_set_infinity(r);
    for (int i = 520; i >= 0; i--) {
        point_double(r, r);
        if (sc_bit(u1, i)) point_add(r, r, &gg);
        if (sc_bit(u2, i)) point_add(r, r, &qq);
    }
}

static void compress_point(uint8_t out[67], const point *P) {
    fe x, y;
    point_to_affine(x, y, P);
    out[0] = (uint8_t)(0x02 | (y[0] & 1));
    fe_to_be(out + 1, x);
}

static int decompress(point *p, const uint8_t pub[67]) {
    if (pub[0] != 0x02 && pub[0] != 0x03) return 0;
    fe x, rhs, y, check, xb;
    fe_from_be(x, pub + 1);
    if (fe_ge_p(x)) return 0;
    fe_sqr(rhs, x);
    fe_mul(rhs, rhs, x);
    fe_set_u64(xb, CURVE_B);
    fe_add(rhs, rhs, xb);
    fe_sqrt(y, rhs);
    fe_sqr(check, y);
    if (!fe_eq(check, rhs)) return 0;
    if ((y[0] & 1) != (pub[0] & 1)) fe_neg(y, y);
    point_set_affine(p, x, y);
    return 1;
}

static size_t der_put_int(uint8_t *out, const sc v) {
    uint8_t be[66];
    sc_to_be(be, v);
    int i = 0;
    while (i < 65 && be[i] == 0) i++;
    int pad = (be[i] & 0x80) ? 1 : 0;
    size_t n = (size_t)(66 - i);
    out[0] = 0x02;
    out[1] = (uint8_t)(n + (size_t)pad);
    if (pad) out[2] = 0;
    memcpy(out + 2 + pad, be + i, n);
    return 2 + n + (size_t)pad;
}

static int der_take_int(const uint8_t **p, const uint8_t *end, sc r) {
    const uint8_t *s = *p;
    if (s + 2 > end || s[0] != 0x02) return 0;
    size_t n = s[1];
    s += 2;
    if (n == 0 || s + n > end || n > 67) return 0;
    if (!sc_load_be(r, s, n)) return 0;
    *p = s + n;
    return 1;
}

static int der_parse(const uint8_t *sig, size_t len, sc r, sc s) {
    if (len < 8 || sig[0] != 0x30) return 0;
    size_t hdr, seqlen;
    if (sig[1] < 0x80) {
        hdr = 2;
        seqlen = sig[1];
    } else if (sig[1] == 0x81 && len >= 3) {
        hdr = 3;
        seqlen = sig[2];
    } else {
        return 0;
    }
    if (hdr + seqlen != len) return 0;
    const uint8_t *p = sig + hdr;
    const uint8_t *end = sig + len;
    if (!der_take_int(&p, end, r)) return 0;
    if (!der_take_int(&p, end, s)) return 0;
    return p == end;
}

static int ecdsa_sign(uint8_t *der, size_t *derlen, const uint8_t key[66], const uint8_t msg[66]) {
    sc d, z, k, r, s, t, kinv;
    if (!sc_load_be(d, key, 66) || sc_ge_n(d) || sc_is_zero(d)) return 0;
    sc_load_be_mod(z, msg, 66);
    uint8_t block[132], hash[64];
    memcpy(block, key, 66);
    memcpy(block + 66, msg, 66);
    SHA512(block, sizeof block, hash);
    sc_load_be_mod(k, hash, 64);
    if (sc_is_zero(k)) return 0;
    point G, Rpt;
    load_generator(&G);
    scalar_mult(&Rpt, k, &G);
    fe x, y;
    point_to_affine(x, y, &Rpt);
    sc_from_fe(r, x);
    if (sc_is_zero(r)) return 0;
    sc_mul(t, r, d);
    sc_add(t, t, z);
    sc_inv(kinv, k);
    sc_mul(s, t, kinv);
    if (sc_is_zero(s)) return 0;
    sc half;
    uint64_t carry_bit = 0;
    for (int i = 8; i >= 0; i--) {
        uint64_t limb = secp521k1_n[i];
        half[i] = (limb >> 1) | (carry_bit << 63);
        carry_bit = limb & 1;
    }
    if (sc_cmp(s, half) > 0) {
        sc n;
        sc_copy(n, secp521k1_n);
        sc_sub(s, n, s);
    }
    uint8_t body[150];
    size_t n1 = der_put_int(body, r);
    size_t n2 = der_put_int(body + n1, s);
    size_t nb = n1 + n2;
    if (nb < 128) {
        der[0] = 0x30;
        der[1] = (uint8_t)nb;
        memcpy(der + 2, body, nb);
        *derlen = nb + 2;
    } else {
        der[0] = 0x30;
        der[1] = 0x81;
        der[2] = (uint8_t)nb;
        memcpy(der + 3, body, nb);
        *derlen = nb + 3;
    }
    return 1;
}

static int ecdsa_verify(const uint8_t *der, size_t derlen, const uint8_t msg[66], const uint8_t pub[67]) {
    sc r, s, z, w, u1, u2;
    if (!der_parse(der, derlen, r, s)) return -1;
    if (sc_is_zero(r) || sc_is_zero(s) || sc_ge_n(r) || sc_ge_n(s)) return 0;
    point Q, G, Rpt;
    if (!decompress(&Q, pub)) return -1;
    sc_load_be_mod(z, msg, 66);
    sc_inv(w, s);
    sc_mul(u1, z, w);
    sc_mul(u2, r, w);
    load_generator(&G);
    scalar_mult_joint(&Rpt, u1, &G, u2, &Q);
    if (Rpt.infinity) return 0;
    fe x, y;
    point_to_affine(x, y, &Rpt);
    sc rx;
    sc_from_fe(rx, x);
    return sc_eq(rx, r);
}

static int ec_keygen(uint8_t key[66]) {
    sc d;
    if (!sc_load_be(d, key, 66) || sc_ge_n(d) || sc_is_zero(d)) return 0;
    point G, P;
    load_generator(&G);
    scalar_mult(&P, d, &G);
    uint8_t pub[67];
    compress_point(pub, &P);
    memcpy(key, pub + 1, 66);
    return 1;
}

static void ecdh(uint8_t out[64], const point *P, const sc scalar) {
    point Rpt;
    scalar_mult(&Rpt, scalar, P);
    fe x, y;
    point_to_affine(x, y, &Rpt);
    uint8_t buf[67];
    buf[0] = (uint8_t)(0x02 | (y[0] & 1));
    fe_to_be(buf + 1, x);
    SHA512(buf, sizeof buf, out);
}

static void require(int cond, const char *what) {
    if (!cond) {
        fprintf(stderr, "self-check failed: %s\n", what);
        exit(1);
    }
}

static void self_check(void) {
    require(run_field(), "field vectors");

    sc nm1, one, prod, expect;
    sc_copy(nm1, secp521k1_n);
    nm1[0] -= 1;
    sc_mul(prod, nm1, nm1);
    sc_clear(one);
    one[0] = 1;
    require(sc_eq(prod, one), "(n-1)^2 mod n");

    sc a, b;
    sc_clear(a);
    a[0] = 0xfffffffffffffffdULL;
    for (int i = 1; i < 8; i++) a[i] = ~(uint64_t)0;
    a[8] = 0xff;
    sc_clear(b);
    b[0] = 9;
    b[7] = 1ULL << 52;
    sc_mul(prod, a, b);
    sc_from_hex(expect, "e85daf3f9598743d156da655fa0f619a29973f5a11121196100a3ae575df67ec3271f4056c2a071189fe3aa1df9b55f4412716c53ec73cffe4dbfcbb69d251945");
    require(sc_eq(prod, expect), "scalar mul");

    sc six;
    sc_from_hex(six, "6");
    require(six[0] == 6 && six[1] == 0, "hex");

    point G, Rpt;
    load_generator(&G);
    sc two;
    sc_clear(two);
    two[0] = 2;
    scalar_mult(&Rpt, two, &G);
    require(expect_point("bench 2G", &Rpt, secp521k1_2Gx, secp521k1_2Gy), "scalar 2G");

    uint8_t key[66], msg[66], der[160], pub[67];
    for (int i = 0; i < 66; i++) {
        key[i] = (uint8_t)(i == 0 ? 0 : i + 65);
        msg[i] = (uint8_t)(i + 1);
    }
    size_t derlen = 0;
    require(ecdsa_sign(der, &derlen, key, msg), "sign");
    sc r, s, er, es;
    require(der_parse(der, derlen, r, s), "der parse");
    sc_from_hex(er, "1b634ca25fb8dabc2c6cbc6bfd83cbbf02152026255ad59c688bcb28cd3259917ad1a15f40d282824d475a4951ddb2fc501dc30628b6e41c0966f7c9e51aa34a6f5");
    sc_from_hex(es, "56aff5114c2f6323f3806ef36cdc7a4fd03c0a1eaf55e9c5a33f5130b716d70fad2931aac25283a3c71c2218b00bd2661d70697292ac915ca60de9eec39dde3b4d");
    require(sc_eq(r, er) && sc_eq(s, es), "ecdsa r,s");

    sc d;
    require(sc_load_be(d, key, 66), "key load");
    load_generator(&G);
    scalar_mult(&Rpt, d, &G);
    compress_point(pub, &Rpt);
    require(ecdsa_verify(der, derlen, msg, pub) == 1, "verify");
    der[derlen - 1] ^= 1;
    require(ecdsa_verify(der, derlen, msg, pub) == 0, "verify rejects");
    der[derlen - 1] ^= 1;

    uint8_t out[64];
    sc scalar;
    sc_clear(scalar);
    scalar[0] = 1;
    ecdh(out, &G, scalar);
    static const uint8_t ecdh_g[64] = {
        0x63, 0x65, 0xee, 0xc3, 0x56, 0x61, 0x0f, 0x62, 0x48, 0x86, 0x23, 0x86, 0xbe, 0x2f, 0x06, 0x5b,
        0xa1, 0x20, 0x98, 0x1b, 0x00, 0x7b, 0x39, 0x6c, 0x98, 0x4a, 0xcd, 0xa7, 0xd9, 0x29, 0xb9, 0xde,
        0x60, 0x1a, 0x0a, 0x80, 0xb1, 0x32, 0x9e, 0x47, 0x6b, 0x81, 0x4b, 0x10, 0xe7, 0x0c, 0x34, 0x88,
        0x6a, 0xd6, 0xbe, 0x05, 0xe2, 0x83, 0xd4, 0xe9, 0x96, 0x4c, 0x64, 0x04, 0xe6, 0x6a, 0xfc, 0x30
    };
    require(memcmp(out, ecdh_g, 64) == 0, "ecdh(1,G)");
    fprintf(stderr, "self-check ok\n");
}

typedef struct {
    uint8_t msg[66];
    uint8_t key[66];
    uint8_t sig[160];
    size_t siglen;
    uint8_t pub[67];
    point peer;
    sc ecdh_scalar;
    fe f0, f1;
    sc s0, s1;
} bench_data;

static void fill_key_msg(bench_data *d) {
    for (int i = 0; i < 66; i++) {
        /* Top byte stays 0 so the integer is below n. 256-bit and 384-bit
         * benches can fill every byte and still land under their order. */
        d->key[i] = (uint8_t)(i == 0 ? 0 : i + 65);
        d->msg[i] = (uint8_t)(i + 1);
    }
}

static void setup_verify(void *arg) {
    bench_data *d = arg;
    point G, P;
    sc sec;
    fill_key_msg(d);
    require(sc_load_be(sec, d->key, 66), "verify setup key");
    load_generator(&G);
    scalar_mult(&P, sec, &G);
    compress_point(d->pub, &P);
    require(ecdsa_sign(d->sig, &d->siglen, d->key, d->msg), "verify setup sign");
}

static void bench_verify(void *arg, int iters) {
    bench_data *d = arg;
    int ok_fail = 0;
    for (int i = 0; i < iters; i++) {
        d->sig[d->siglen - 1] ^= (uint8_t)(i & 0xff);
        d->sig[d->siglen - 2] ^= (uint8_t)((i >> 8) & 0xff);
        d->sig[d->siglen - 3] ^= (uint8_t)((i >> 16) & 0xff);
        int v = ecdsa_verify(d->sig, d->siglen, d->msg, d->pub);
        if (v < 0) {
            fprintf(stderr, "verify parse failed at i=%d\n", i);
            exit(1);
        }
        if (v != (i == 0)) {
            fprintf(stderr, "verify result %d at i=%d\n", v, i);
            exit(1);
        }
        if (i != 0) ok_fail++;
        d->sig[d->siglen - 1] ^= (uint8_t)(i & 0xff);
        d->sig[d->siglen - 2] ^= (uint8_t)((i >> 8) & 0xff);
        d->sig[d->siglen - 3] ^= (uint8_t)((i >> 16) & 0xff);
    }
    if (iters > 1 && ok_fail != iters - 1) exit(1);
    bench_sink ^= d->sig[0];
}

static void setup_sign(void *arg) {
    fill_key_msg(arg);
}

static void bench_sign(void *arg, int iters) {
    bench_data *d = arg;
    for (int i = 0; i < iters; i++) {
        uint8_t der[160];
        size_t derlen = 0;
        if (!ecdsa_sign(der, &derlen, d->key, d->msg)) {
            fprintf(stderr, "sign failed\n");
            exit(1);
        }
        memset(d->msg, 0, 66);
        memset(d->key, 0, 66);
        size_t ncopy = derlen < 66 ? derlen : 66;
        memcpy(d->msg, der, ncopy);
        if (derlen > 66) {
            size_t nkey = derlen - 66;
            if (nkey > 66) nkey = 66;
            memcpy(d->key, der + 66, nkey);
        }
        /* DER bytes are wider than n. Reduce so the next sign is a real key. */
        sc next;
        sc_load_be_mod(next, d->key, 66);
        if (sc_is_zero(next)) next[0] = 1;
        sc_to_be(d->key, next);
        bench_sink ^= der[0];
    }
}

static void setup_keygen(void *arg) {
    bench_data *d = arg;
    for (int i = 0; i < 66; i++) d->key[i] = (uint8_t)(i == 0 ? 0 : i + 65);
}

static void bench_keygen(void *arg, int iters) {
    bench_data *d = arg;
    for (int i = 0; i < iters; i++) {
        if (!ec_keygen(d->key)) {
            fprintf(stderr, "keygen failed\n");
            exit(1);
        }
        bench_sink ^= d->key[0];
    }
}

static void setup_ecdh(void *arg) {
    bench_data *d = arg;
    load_generator(&d->peer);
    uint8_t raw[66];
    for (int i = 0; i < 66; i++) raw[i] = (uint8_t)(i + 1);
    sc_load_be_mod(d->ecdh_scalar, raw, 66);
}

static void bench_ecdh(void *arg, int iters) {
    bench_data *d = arg;
    uint8_t out[64];
    for (int i = 0; i < iters; i++) {
        __asm__ volatile("" ::: "memory");
        ecdh(out, &d->peer, d->ecdh_scalar);
        __asm__ volatile("" : : "r"(out[0]), "r"(out[63]) : "memory");
        bench_sink ^= out[0];
    }
}

static void setup_field(void *arg) {
    bench_data *d = arg;
    fe_copy(d->f0, secp521k1_Gx);
    fe_copy(d->f1, secp521k1_Gy);
}

static void bench_field_mul(void *arg, int iters) {
    bench_data *d = arg;
    for (int i = 0; i < iters; i++) fe_mul(d->f0, d->f0, d->f1);
    bench_sink ^= d->f0[0];
}

static void bench_field_inverse(void *arg, int iters) {
    bench_data *d = arg;
    for (int i = 0; i < iters; i++) {
        fe_inv(d->f0, d->f0);
        fe_add(d->f0, d->f0, d->f1);
    }
    bench_sink ^= d->f0[0];
}

static void setup_scalar(void *arg) {
    bench_data *d = arg;
    sc_clear(d->s0);
    sc_clear(d->s1);
    memcpy(d->s0, secp521k1_Gx, sizeof(sc));
    if (sc_ge_n(d->s0)) sc_sub_n(d->s0);
    d->s1[0] = 0x0102030405060708ULL;
    d->s1[1] = 0x1112131415161718ULL;
}

static void bench_scalar_mul(void *arg, int iters) {
    bench_data *d = arg;
    for (int i = 0; i < iters; i++) sc_mul(d->s0, d->s0, d->s1);
    bench_sink ^= d->s0[0];
}

int main(int argc, char **argv) {
    int iters = get_iters(20000);
    int all = argc == 1;
    const char *ok_args[] = {
        "ecdsa", "ecdsa_sign", "ecdsa_verify", "sign", "verify",
        "ec", "ec_keygen", "keygen", "ecdh",
        "field_mul", "field_inverse", "scalar_mul", "mul", "inverse"
    };
    for (int i = 1; i < argc; i++) {
        int found = 0;
        for (size_t k = 0; k < sizeof ok_args / sizeof ok_args[0]; k++) {
            if (strcmp(argv[i], ok_args[k]) == 0) found = 1;
        }
        if (!found) {
            fprintf(stderr, "unknown argument %s\n", argv[i]);
            return 1;
        }
    }

    self_check();
    bench_data data;
    memset(&data, 0, sizeof data);

    printf("%-40s, %14s, %14s, %14s\n", "Benchmark", "Min(us)", "Avg(us)", "Max(us)");
    printf("\n");

    int want_verify = all || have_flag(argc, argv, "ecdsa") || have_flag(argc, argv, "ecdsa_verify") || have_flag(argc, argv, "verify");
    int want_sign = all || have_flag(argc, argv, "ecdsa") || have_flag(argc, argv, "ecdsa_sign") || have_flag(argc, argv, "sign");
    int want_key = all || have_flag(argc, argv, "ec") || have_flag(argc, argv, "ec_keygen") || have_flag(argc, argv, "keygen");
    int want_ecdh = all || have_flag(argc, argv, "ecdh");
    int want_fmul = all || have_flag(argc, argv, "field_mul") || have_flag(argc, argv, "mul");
    int want_smul = all || have_flag(argc, argv, "scalar_mul") || have_flag(argc, argv, "mul");
    int want_finv = all || have_flag(argc, argv, "field_inverse") || have_flag(argc, argv, "inverse");

    if (want_verify) run_benchmark("ecdsa_verify", bench_verify, setup_verify, &data, 10, iters);
    if (want_sign) run_benchmark("ecdsa_sign", bench_sign, setup_sign, &data, 10, iters);
    if (want_key) run_benchmark("ec_keygen", bench_keygen, setup_keygen, &data, 10, iters);
    if (want_ecdh) run_benchmark("ecdh", bench_ecdh, setup_ecdh, &data, 10, iters);
    if (want_fmul) run_benchmark("field_mul", bench_field_mul, setup_field, &data, 10, iters * 10);
    if (want_smul) run_benchmark("scalar_mul", bench_scalar_mul, setup_scalar, &data, 10, iters * 10);
    if (want_finv) run_benchmark("field_inverse", bench_field_inverse, setup_field, &data, 10, iters);

    fprintf(stderr, "iters %d sink %llu\n", iters, (unsigned long long)bench_sink);
    return 0;
}
