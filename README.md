secp521k1
========

Version 0.1.0.

C code for the curve `secp521k1`, $y^2 = x^3 + 10$ over $\mathbb{F}_p$, $p = 2^{521} - 43411369$. A prime-order group of this size has about 260 bits of classical security.

The parameter search is the one used by [secp384k1](https://github.com/callebtc/secp384k1). `gen_secp521k1.py` keeps the smallest $c \equiv 1 \pmod{12}$ with a prime field. On that field it keeps the smallest $b \ge 1$ for which the group order $n$ is prime, $n < 2^{521}$, and the quadratic twist has order $3q$ with $q$ prime. `secp521k1.c` is the field and the group law. `bench.c` is ECDSA, key generation, ECDH, and the timing program.

What the code does
------------------

* Field addition, subtraction, multiplication, squaring, and inversion modulo $p$.
* Jacobian addition and doubling for $y^2 = x^3 + 10$, so $a = 0$.
* Secret scalar multiplication by a constant-time GLV window.
* Public verification by a variable-time GLV wNAF.
* ECDSA signing and verification, key generation, and ECDH, in `bench.c`.
* A Python search that writes `secp521k1_params.h` and `secp521k1_found.json`.

The ECDSA nonce is one SHA-512 of the secret key concatenated with the message. ECDH returns SHA-512 of the 67-byte compressed point. `bench.c` links OpenSSL for SHA-512. `secp521k1.c` links nothing.

On the secret path the scalar is not used as a table index. Each window read scans the whole table and keeps one entry with a mask. Field and scalar reduction run a fixed number of folds and then masked subtractions. The secret group law computes a general sum and a double, then selects with a mask, so equal points and negations do not take a different branch. Secret inverses run 1536 plus-minus steps. Verification may stop the inverse early, and it may branch on the public scalars $u_1$ and $u_2$.

$p$, $n$, and $q$ are Miller-Rabin probable primes, tested against the first 64 primes. This repository has no ECPP certificate. There is no Schnorr, MuSig, or ElligatorSwift, and the sources are not a port of libsecp256k1.

Field, scalar, and group
------------------------

* `secp521k1.c` makes no heap allocation.
* A field element is nine little-endian `uint64_t` limbs in $[0, p)$.
* Reduction uses $2^{521} \equiv c$ with $c = 43411369$ (`0x29667a9`). A product of two reduced elements is folded twice, then $p$ is subtracted under a mask.
* Multiplication is schoolbook. Squaring uses the cross terms once.
* Arithmetic modulo $n$ is in `bench.c`. A wide product is reduced in four folds. Each fold multiplies the high half by $2^{521} - n$.
* The curve has $j = 0$, so $\phi(x, y) = (\beta x, y)$ is a GLV endomorphism. A scalar splits as $k = k_1 + k_2 \lambda \pmod n$ with both halves under $2^{260}$.
* Signing, key generation, and ECDH multiply with a 4-bit window on those halves. The two halves share their doublings. A zero digit leaves the accumulator unchanged, including when the accumulator is the point at infinity.
* Verification rewrites $u_1 G + u_2 Q$ as four GLV multiples and walks them with a width-5 wNAF.
* The sources are C11 and use `unsigned __int128`.

Curve parameters
----------------

`secp521k1` is $y^2 = x^3 + 10$ over $\mathbb{F}_p$.

* Field prime: $p = 2^{521} - 43411369$ (`c = 0x29667a9`, $p \equiv 7 \pmod{12}$)
* `p = 0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffd699857`
* Group order: `n = 0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff240a46ffe355282aee415c128e83467b31a200f14bc305c13dfaa797ba91e2f3f` (521 bits, cofactor $h = 1$)
* Quadratic twist: order $3q$, cofactor $h' = 3$, `q = 0xaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaf3fc9300098e47f1b094e14f25d43dd6ef74aa5a3c14536a40ac72cd6c5e7007b`
* Base point `G`: `SHA-512("secp521k1 generator:1")`, even $y$

`secp521k1_params.h` stores $n$, $G$, $2G$, and $3G$ as nine-limb constants. `secp521k1_glv.h` stores $\beta$ and the GLV basis. `secp521k1_found.json` stores the curve parameters as integers. The version of this tree is in `VERSION`.

Check the point-count formula on every prime $p \equiv 7 \pmod{12}$ below 200, then build the self-test. The self-test checks the field vectors, checks $2G$ and $3G$, checks a GLV product against the binary ladder, and checks that $nG$ is the point at infinity.

```
 $ python3 gen_secp521k1.py check-formula
 $ gcc -O2 -std=c11 -Wall -Wextra -Werror -o secp521k1 secp521k1.c
 $ ./secp521k1
```

`./secp521k1` prints `secp521k1 0.1.0` and then `all checks passed` when those checks hold.

`python3 gen_secp521k1.py search` runs the search again and rewrites the header and the JSON file. The recorded run tested 29988 candidate field primes and stopped at this curve after 336.4 seconds.

Benchmarks
----------

Single-core median latency on an Intel Core i7-1165G7, `gcc 16.2.1 -O2`, logical CPU 7, powersave governor. [libsecp256k1](https://github.com/bitcoin-core/secp256k1) is commit `813a75e`, configured with `--with-asm=no`, window size 15, and the default generator tables. [libsecp384k1](https://github.com/callebtc/secp384k1) is commit `5ec1579`, built at `-O2` with window size 15 and the modules enabled by its default `./configure`. `secp521k1` is `bench.c` from this tree, also at `-O2`, version 0.1.0.

Each number is the median of five averages, and each average is ten samples. The sample loop is the one in libsecp384k1 `bench.h`. Round 1 started near 4.0 GHz. Later rounds ran near 2.7 to 2.9 GHz. In every round, libsecp384k1 was slower than libsecp256k1, and `secp521k1` was slower than both on every operation it implements.

One scalar multiplication costs about $(521/384)^3 = 2.5$ times as much at 521 bits as at 384 bits when the algorithm stays the same. Verify here is 16.5 times libsecp384k1. Field multiplication is 6.6 times. Signing is 38 times, because the secret window pays for masked selection and the libraries multiply $G$ with a precomputed comb.

| Operation | `libsecp256k1` | `libsecp384k1` | `secp521k1` | 384:256 | 521:384 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `ec_keygen` | 22.7 µs | 50.9 µs | 1.99 ms | 2.2x | 39.1x |
| `ecdsa_sign` | 31.1 µs | 64.3 µs | 2.44 ms | 2.1x | 38.0x |
| `ecdsa_verify` | 50.1 µs | 137 µs | 2.26 ms | 2.7x | 16.5x |
| `ecdh` | 47.0 µs | 122 µs | 2.13 ms | 2.6x | 17.5x |
| `field_mul` | 20.3 ns | 41.0 ns | 269 ns | 2.0x | 6.6x |
| `scalar_mul` | 46.0 ns | 83.8 ns | 501 ns | 1.8x | 6.0x |
| `field_inverse` | 2.68 µs | 3.82 µs | 147 µs | 1.4x | 38.5x |

The same run also timed five operations. `bench.c` has no code for them:

| Operation | `libsecp256k1` | `libsecp384k1` | 384:256 |
| :--- | ---: | ---: | ---: |
| `ecdsa_recover` | 53.1 µs | 134 µs | 2.5x |
| `schnorrsig_sign` | 22.2 µs | 51.4 µs | 2.3x |
| `schnorrsig_verify` | 48.3 µs | 131 µs | 2.7x |
| `ellswift_encode` | 25.9 µs | 47.4 µs | 1.8x |
| `ellswift_decode` | 9.38 µs | 21.5 µs | 2.3x |

Library group operations used 5000 iterations per sample. `secp521k1` group operations used 80. `field_mul` and `scalar_mul` used 20000 for all three. `field_inverse` used 2000. The harness divides the sample time by the iteration count, so the table is microseconds or nanoseconds per call.

`bench.c` derives the nonce with one SHA-512. The libraries use RFC 6979. At 2.44 ms per signature, that hash is a small part of the measured sign time.

Build
-----

```
 $ gcc -O2 -std=c11 -Wall -Wextra -Werror -o secp521k1 secp521k1.c
 $ ./secp521k1
 $ gcc -O2 -std=c11 -Wall -Wextra -Werror -Wno-unused-function -o bench bench.c -lcrypto
```

`bench.c` includes `secp521k1.c` and needs `libcrypto` for SHA-512.

Run the benchmark
-----------------

`./bench` prints the libsecp384k1 columns: operation, minimum, average, and maximum microseconds across 10 samples. `SECP521K1_BENCH_ITERS` sets the iterations inside one sample. The default is 20000. `field_mul` and `scalar_mul` multiply that count by 10, as `bench_internal` does.

```
 $ ./bench ecdsa_verify
 $ ./bench | sed '2d;s/ \{1,\}//g' > bench.csv
```

One `ecdsa_verify` call is about 2.26 ms, so one default sample is about 45 seconds and the 10-sample row is about 8 minutes. The table in this file used 80 iterations for `secp521k1` group operations. Set `SECP521K1_BENCH_ITERS=80` to repeat that choice. Every timed `secp521k1` run prints `self-check ok` before the table.
