#!/usr/bin/env python3
"""Search secp521k1 the way secp384k1 does, and emit C constants.

p = 2^521 - c, c ≡ 1 (mod 12), so p ≡ 7 (mod 12).
Smallest such prime c whose curve y^2 = x^3 + b, for the smallest b >= 1,
has prime order n < 2^521 and quadratic twist order 3*q with q prime.

Primality is Miller-Rabin (first 64 primes as bases), not an ECPP proof.
The order is accepted only when n*G is the identity in integer arithmetic.
"""

import hashlib
import json
import math
import multiprocessing as mp
import os
import sys
import time

BITS = 521
P2 = 1 << BITS
HEADER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "secp521k1_params.h")
FOUND = os.path.join(os.path.dirname(os.path.abspath(__file__)), "secp521k1_found.json")
SCREEN_ROUNDS = 16
PROOF_ROUNDS = 64
PRIME_SIEVE = 100_000
CHUNK = 250_000

_PRIMES = []
_RESIDUES = []


def small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    root = int(limit**0.5)
    for i in range(2, root + 1):
        if sieve[i]:
            start = i * i
            sieve[start : limit + 1 : i] = b"\x00" * (((limit - start) // i) + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


def first_n_primes(n):
    primes = []
    x = 2
    while len(primes) < n:
        if all(x % p for p in primes):
            primes.append(x)
        x += 1 if x == 2 else 2
    return primes


BASES = first_n_primes(PROOF_ROUNDS)


def is_probable_prime(n, rounds):
    if n < 2:
        return False
    for s in BASES[:12]:
        if n % s == 0:
            return n == s
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES[:rounds]:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        witness = False
        for _ in range(s - 1):
            x = pow(x, 2, n)
            if x == n - 1:
                witness = True
                break
        if not witness:
            return False
    return True


def cornacchia(p):
    """p = a^2 + 3 v^2 with v > 0 and a ≡ 2 (mod 3). p ≡ 3 (mod 4)."""
    neg3 = (-3) % p
    root = pow(neg3, (p + 1) // 4, p)
    if (root * root - neg3) % p != 0:
        return None
    for r0 in (root, (-root) % p):
        a0, a1 = p, r0
        while a1 * a1 > p:
            a0, a1 = a1, a0 % a1
        x = a1
        if (p - x * x) % 3:
            continue
        y2 = (p - x * x) // 3
        y = math.isqrt(y2)
        if y and y * y == y2:
            if x % 3 != 2:
                x = -x
            if x % 3 != 2 or x * x + 3 * y * y != p:
                return None
            return x, y
    return None


def curve_order(p, curve_b, a, v):
    """Order of y^2 = x^3 + curve_b. sqrt(-3) is fixed as a * v^{-1}."""
    sqrtm3 = a * pow(v, -1, p) % p
    cval = pow(curve_b, (p - 1) // 3, p)
    quad = pow(curve_b, (p - 1) // 2, p) == 1
    inv2 = pow(2, -1, p)
    w1 = (-1 + sqrtm3) * inv2 % p
    if cval == 1 and quad:
        return p + 1 + 2 * a
    if cval == 1 and not quad:
        return p + 1 - 2 * a
    eps = 1 if cval == w1 else -1
    if quad:
        return p + 1 - a + eps * 3 * v
    return p + 1 + a - eps * 3 * v


def six_orders(p, a, v):
    return [
        p + 1 + 2 * a,
        p + 1 - 2 * a,
        p + 1 - a + 3 * v,
        p + 1 - a - 3 * v,
        p + 1 + a + 3 * v,
        p + 1 + a - 3 * v,
    ]


def check_formula():
    """Point counts on every residue for every prime p ≡ 7 (mod 12) below 200."""
    primes = []
    for n in range(7, 200):
        if n % 12 != 7:
            continue
        if all(n % d for d in range(2, int(n**0.5) + 1)):
            primes.append(n)
    checked = 0
    for p in primes:
        got = cornacchia(p)
        if got is None:
            raise SystemExit(f"no representation for {p}")
        a, v = got
        for curve_b in range(1, p):
            predicted = curve_order(p, curve_b, a, v)
            order = 1
            half = (p - 1) // 2
            for x in range(p):
                rhs = (pow(x, 3, p) + curve_b) % p
                if rhs == 0:
                    order += 1
                elif pow(rhs, half, p) == 1:
                    order += 2
            if predicted != order:
                raise SystemExit(f"formula failed p={p} b={curve_b}")
            checked += 1
    return checked


def factor_blocks(primes, chunk=200):
    blocks = []
    acc = 1
    k = 0
    for q in primes:
        acc *= q
        k += 1
        if k == chunk:
            blocks.append(acc)
            acc = 1
            k = 0
    if k:
        blocks.append(acc)
    return blocks


def has_small_factor(n, blocks):
    if n <= 1:
        return True
    for block in blocks:
        if math.gcd(n, block) > 1:
            return True
    return False


def mov_above(p, n, bound=10000):
    x = p % n
    if x == 0:
        return False
    acc = 1
    for _ in range(bound):
        acc = acc * x % n
        if acc == 1:
            return False
    return True


def jdouble(P, pt):
    if pt is None:
        return None
    X, Y, Z = pt
    if Y % P == 0:
        return None
    A = Y * Y % P
    B4 = 4 * X * A % P
    C = 8 * A * A % P
    D = 3 * X * X % P
    X3 = (D * D - 2 * B4) % P
    Y3 = (D * (B4 - X3) - C) % P
    Z3 = 2 * Y * Z % P
    return X3, Y3, Z3


def jadd(P, p1, p2):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    X1, Y1, Z1 = p1
    X2, Y2, Z2 = p2
    Z1Z1 = Z1 * Z1 % P
    Z2Z2 = Z2 * Z2 % P
    U1 = X1 * Z2Z2 % P
    U2 = X2 * Z1Z1 % P
    S1 = Y1 * Z2 % P * Z2Z2 % P
    S2 = Y2 * Z1 % P * Z1Z1 % P
    if U1 == U2:
        if (S1 - S2) % P == 0:
            return jdouble(P, p1)
        return None
    H = (U2 - U1) % P
    R = (S2 - S1) % P
    HH = H * H % P
    HHH = H * HH % P
    V = U1 * HH % P
    X3 = (R * R - HHH - 2 * V) % P
    Y3 = (R * (V - X3) - S1 * HHH) % P
    Z3 = Z1 * Z2 % P * H % P
    return X3, Y3, Z3


def jmul(P, k, pt):
    acc = None
    base = pt
    while k:
        if k & 1:
            acc = jadd(P, acc, base)
        base = jdouble(P, base)
        k >>= 1
    return acc


def to_affine(P, pt):
    if pt is None:
        return None
    X, Y, Z = pt
    inv = pow(Z, -1, P)
    inv2 = inv * inv % P
    return X * inv2 % P, Y * inv2 * inv % P


def affine_mul(P, k, pt):
    acc = None
    base = pt
    while k:
        if k & 1:
            acc = affine_add(P, acc, base)
        base = affine_add(P, base, base)
        k >>= 1
    return acc


def affine_add(P, p1, p2):
    if p1 is None:
        return p2
    if p2 is None:
        return p1
    x1, y1 = p1
    x2, y2 = p2
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if x1 == x2:
        lam = (3 * x1 * x1) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow((x2 - x1) % P, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    y3 = (lam * (x1 - x3) - y1) % P
    return x3, y3


def on_curve(P, b, pt):
    if pt is None:
        return False
    x, y = pt
    return (y * y - (x * x * x + b)) % P == 0


def lift_even(P, b, x):
    rhs = (pow(x, 3, P) + b) % P
    if pow(rhs, (P - 1) // 2, P) != 1:
        return None
    y = pow(rhs, (P + 1) // 4, P)
    if (y * y - rhs) % P != 0:
        return None
    if y & 1:
        y = (-y) % P
    if y == 0:
        return None
    return y


def nums_generator(P, b):
    for ctr in range(0, 10000):
        digest = hashlib.sha512(f"secp521k1 generator:{ctr}".encode()).digest()
        x = int.from_bytes(digest, "big")
        if x == 0 or x >= P:
            continue
        y = lift_even(P, b, x)
        if y is None:
            continue
        return ctr, x, y
    return None


def consider(c, blocks):
    """Return a result dict, or None. c = 1 is the known negative control."""
    p = P2 - c
    if p % 12 != 7:
        return None
    rep = cornacchia(p)
    if rep is None:
        return None
    a, v = rep
    bound = 4 * p
    candidates = []
    for n in six_orders(p, a, v):
        if n <= 1 or n >= P2 or n >= p * 2:
            continue
        t = p + 1 - n
        if t * t > bound:
            continue
        nt = 2 * (p + 1) - n
        if nt % 3 != 0:
            continue
        q = nt // 3
        if has_small_factor(n, blocks) or has_small_factor(q, blocks):
            continue
        candidates.append((n, q, t))
    if not candidates:
        return None
    best = None
    for n, q, t in candidates:
        if not is_probable_prime(n, SCREEN_ROUNDS):
            continue
        if not is_probable_prime(q, SCREEN_ROUNDS):
            continue
        curve_b = None
        for b in range(1, 1000):
            if curve_order(p, b, a, v) == n:
                curve_b = b
                break
        if curve_b is None:
            continue
        if best is not None and curve_b >= best["b"]:
            continue
        generated = nums_generator(p, curve_b)
        if generated is None:
            continue
        ctr, gx, gy = generated
        if jmul(p, n, (gx, gy, 1)) is not None:
            print(f"reject c={c} b={curve_b}: formula order does not kill G", flush=True)
            continue
        if not is_probable_prime(p, PROOF_ROUNDS):
            continue
        if not is_probable_prime(n, PROOF_ROUNDS):
            continue
        if not is_probable_prime(q, PROOF_ROUNDS):
            continue
        if not mov_above(p, n) or not mov_above(p, q):
            print(f"reject c={c}: embedding degree <= 10000", flush=True)
            continue
        if n == p or t == 1:
            continue
        best = {
            "c": c,
            "p": p,
            "b": curve_b,
            "n": n,
            "q": q,
            "t": t,
            "ctr": ctr,
            "gx": gx,
            "gy": gy,
        }
    return best


def init_sieve():
    global _PRIMES, _RESIDUES
    raw = small_primes(PRIME_SIEVE)
    _PRIMES = [q for q in raw if q > 3]
    _RESIDUES = []
    for q in _PRIMES:
        inv12 = pow(12, -1, q)
        _RESIDUES.append(((pow(2, BITS, q) - 1) % q) * inv12 % q)


def primes_in_chunk(bounds):
    lo, hi = bounds
    size = hi - lo
    live = bytearray(b"\x01") * size
    for q, res in zip(_PRIMES, _RESIDUES):
        start = lo + (res - lo) % q
        if start < lo:
            start += q
        step = q
        # Mark in the local buffer.
        idx = start - lo
        if idx < 0:
            idx += step
        while idx < size:
            live[idx] = 0
            idx += step
    found = []
    for offset, flag in enumerate(live):
        if not flag:
            continue
        c = 12 * (lo + offset) + 1
        p = P2 - c
        if is_probable_prime(p, SCREEN_ROUNDS):
            found.append(c)
    return found


def limbs(x, n=9):
    return [(x >> (64 * i)) & ((1 << 64) - 1) for i in range(n)]


def c_array(name, x):
    body = ",\n    ".join(f"0x{limb:016x}ULL" for limb in limbs(x))
    return f"static const uint64_t {name}[9] = {{\n    {body}\n}};"


def c_vec(a, b, r):
    def one(x):
        return "{" + ", ".join(f"0x{limb:016x}ULL" for limb in limbs(x)) + "}"
    return "    { " + ", ".join((one(a), one(b), one(r))) + " },"


def write_header(path, spec, vectors, check_order, check_group):
    b = spec["b"]
    lines = [
        "#ifndef SECP521K1_PARAMS_H",
        "#define SECP521K1_PARAMS_H",
        "",
        "#include <stdint.h>",
        "",
        "/* Generated by gen_secp521k1.py. Regenerate rather than editing. */",
        f"/* p = 2^521 - {spec['c']}, b = {b}, generator ctr = {spec['ctr']} */",
        f"#define FIELD_C {spec['c']}ULL",
        f"#define CURVE_B {b}ULL",
        f"#define SECP521K1_CHECK_GROUP {1 if check_group else 0}",
        f"#define SECP521K1_CHECK_ORDER {1 if check_order else 0}",
        "",
        c_array("secp521k1_n", spec["n"]),
        c_array("secp521k1_Gx", spec["gx"]),
        c_array("secp521k1_Gy", spec["gy"]),
        c_array("secp521k1_2Gx", spec["two_x"]),
        c_array("secp521k1_2Gy", spec["two_y"]),
        c_array("secp521k1_3Gx", spec["three_x"]),
        c_array("secp521k1_3Gy", spec["three_y"]),
        "",
        "typedef struct { uint64_t a[9], b[9], r[9]; } fe_binop_vec;",
        f"static const fe_binop_vec secp521k1_add_vecs[{len(vectors['add'])}] = {{",
    ]
    lines.extend(c_vec(*row) for row in vectors["add"])
    lines.append("};")
    lines.append(f"static const fe_binop_vec secp521k1_sub_vecs[{len(vectors['sub'])}] = {{")
    lines.extend(c_vec(*row) for row in vectors["sub"])
    lines.append("};")
    lines.append(f"static const fe_binop_vec secp521k1_mul_vecs[{len(vectors['mul'])}] = {{")
    lines.extend(c_vec(*row) for row in vectors["mul"])
    lines.append("};")
    lines.append("")
    lines.append("#endif")
    lines.append("")
    text = "\n".join(lines)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def field_vectors(p, rng_seed=1):
    import random

    rng = random.Random(rng_seed)
    samples = [
        0,
        1,
        2,
        p - 1,
        p - 2,
        1 << 300,
        1 << 520,
        (1 << 520) - 1,
        p // 3,
        (p * 2) // 3,
    ]
    samples.extend(rng.randrange(p) for _ in range(24))
    adds, subs, muls = [], [], []
    pairs = list(zip(samples, samples[1:] + samples[:1]))
    # Edges the previous reduction got wrong, plus the random set.
    pairs = [
        (p - 1, 1),
        (p - 1, p - 1),
        (1 << 520, 1 << 520),
        (0, 0),
        (1, 1),
    ] + pairs
    for a, b in pairs:
        adds.append((a % p, b % p, (a + b) % p))
        subs.append((a % p, b % p, (a - b) % p))
        muls.append((a % p, b % p, (a * b) % p))
    muls.append((1 << 300, 1 << 300, (1 << 600) % p))
    muls.append((p - 2, p - 2, 4 % p))
    return {"add": adds, "sub": subs, "mul": muls}


def attach_group(spec):
    p, b = spec["p"], spec["b"]
    g = (spec["gx"], spec["gy"])
    two = affine_add(p, g, g)
    three = affine_add(p, two, g)
    spec["two_x"], spec["two_y"] = two
    spec["three_x"], spec["three_y"] = three
    # Independent of the Jacobian formulas used to accept n.
    if affine_mul(p, spec["n"], g) is not None and spec["n"] != 0:
        raise SystemExit("affine n*G is not infinity")
    return spec


def attach_group_unchecked(spec):
    p = spec["p"]
    g = (spec["gx"], spec["gy"])
    two = affine_add(p, g, g)
    three = affine_add(p, two, g)
    spec["two_x"], spec["two_y"] = two
    spec["three_x"], spec["three_y"] = three


def emit_arith(c, curve_b, x, check_group, check_order):
    """Write vectors for a chosen modulus. Group checks need a prime field."""
    p = P2 - c
    spec = {"c": c, "p": p, "b": curve_b, "ctr": -1, "n": 0, "q": 0, "t": 0}
    if check_group:
        if not is_probable_prime(p, PROOF_ROUNDS):
            raise SystemExit(f"p = 2^521 - {c} is not prime")
        rep = cornacchia(p)
        if rep is None:
            raise SystemExit("no representation")
        y = lift_even(p, curve_b, x)
        if y is None:
            raise SystemExit(f"x={x} is not on the curve")
        spec.update(gx=x, gy=y, ctr=0)
        attach_group_unchecked(spec)
        if check_order:
            n = curve_order(p, curve_b, rep[0], rep[1])
            if jmul(p, n, (x, y, 1)) is not None:
                raise SystemExit("order does not kill G")
            spec["n"] = n
            if affine_mul(p, n, (x, y)) is not None:
                raise SystemExit("affine order does not kill G")
    else:
        spec.update(gx=0, gy=0, two_x=0, two_y=0, three_x=0, three_y=0, ctr=-1)
    write_header(HEADER, spec, field_vectors(p, rng_seed=c), check_order and check_group, check_group)
    print(
        f"wrote {HEADER} c={c} b={curve_b} group={int(check_group)} order={int(check_order and check_group)}",
        flush=True,
    )


def search():
    checked = check_formula()
    print(f"order formula matched {checked} small curves", flush=True)
    init_sieve()
    # Negative control: the Mersenne prime has no prime-order j=0 curve.
    blocks = factor_blocks(_PRIMES)
    control = consider(1, blocks)
    if control is not None:
        raise SystemExit("c=1 was accepted; the search is wrong")
    print("c=1 rejected", flush=True)

    ctx = mp.get_context("fork")
    next_i = 0
    # c < 2^32 keeps the single-word Crandall fold in the C file.
    limit_i = (1 << 32) // 12
    started = time.time()
    primes_seen = 0
    with ctx.Pool(processes=os.cpu_count() or 8) as pool:
        while next_i < limit_i:
            spans = []
            for _ in range(os.cpu_count() or 8):
                if next_i >= limit_i:
                    break
                spans.append((next_i, min(limit_i, next_i + CHUNK)))
                next_i += CHUNK
            found_cs = []
            for found in pool.imap_unordered(primes_in_chunk, spans):
                found_cs.extend(found)
            # Whole wave, sorted, so a later chunk cannot hide a smaller c.
            for c in sorted(found_cs):
                primes_seen += 1
                hit = consider(c, blocks)
                if hit is not None:
                    pool.terminate()
                    return finish(hit, started, primes_seen)
            elapsed = time.time() - started
            print(
                f"scanned c up to {12 * next_i + 1}  primes {primes_seen}  {elapsed:.0f}s",
                flush=True,
            )
    raise SystemExit("no curve with c < 2^32")


def finish(hit, started, primes_seen):
    attach_group(hit)
    # Confirm the known addition identity against a second implementation.
    p = hit["p"]
    g = (hit["gx"], hit["gy"])
    if affine_add(p, g, g) != (hit["two_x"], hit["two_y"]):
        raise SystemExit("2G mismatch")
    vectors = field_vectors(p)
    write_header(HEADER, hit, vectors, check_order=True, check_group=True)
    public = {
        "c": hit["c"],
        "b": hit["b"],
        "ctr": hit["ctr"],
        "t": hit["t"],
        "seconds": round(time.time() - started, 1),
        "primes_seen": primes_seen,
        "p": hex(hit["p"]),
        "n": hex(hit["n"]),
        "q_twist": hex(hit["q"]),
        "Gx": hex(hit["gx"]),
        "Gy": hex(hit["gy"]),
        "mr_bases": PROOF_ROUNDS,
        "mr_note": "probable primes, first 64 prime bases, not ECPP",
    }
    with open(FOUND, "w", encoding="utf-8") as fh:
        json.dump(public, fh, indent=2)
        fh.write("\n")
    print(json.dumps(public, indent=2), flush=True)
    print(f"wrote {HEADER}", flush=True)
    return hit


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "search"
    if cmd == "arith-field":
        emit_arith(13, 1, 0, check_group=False, check_order=False)
    elif cmd == "arith-group":
        # The original curve. Composite order, still a group-law test.
        emit_arith(1, 7, 3, check_group=True, check_order=True)
    elif cmd == "search":
        search()
    elif cmd == "check-formula":
        print(check_formula())
    else:
        raise SystemExit(f"unknown command {cmd}")


if __name__ == "__main__":
    main()
