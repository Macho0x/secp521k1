secp521k1
========

C code for the curve `secp521k1`, $y^2 = x^3 + 10$ over $\mathbb{F}_p$, $p = 2^{521} - 43411369$. A prime-order group of this size has about 260 bits of classical security.

The parameter search is the one used by [secp384k1](https://github.com/callebtc/secp384k1). `gen_secp521k1.py` keeps the smallest $c \equiv 1 \pmod{12}$ with a prime field. On that field it keeps the smallest $b \ge 1$ for which the group order $n$ is prime, $n < 2^{521}$, and the quadratic twist has order $3q$ with $q$ prime. `secp521k1.c` is the field and the group law. `bench.c` is ECDSA, key generation, ECDH, and the timing program.

What the code does
------------------

* Field addition, subtraction, multiplication, squaring, and inversion modulo $p$.
* Jacobian addition and doubling for $y^2 = x^3 + 10$, so $a = 0$.
* Scalar multiplication by binary double-and-add.
* ECDSA signing and verification, key generation, and ECDH, in `bench.c`.
* A Python search that writes `secp521k1_params.h` and `secp521k1_found.json`.

The ECDSA nonce is one SHA-512 of the secret key concatenated with the message. ECDH returns SHA-512 of the 67-byte compressed point. `bench.c` links OpenSSL for SHA-512. `secp521k1.c` links nothing.

Signing, verification, and key generation branch on scalar bits and on field values. $p$, $n$, and $q$ are Miller-Rabin probable primes, tested against the first 64 primes. This repository has no ECPP certificate.

Field, scalar, and group
------------------------

* `secp521k1.c` makes no heap allocation.
* A field element is nine little-endian `uint64_t` limbs in $[0, p)$.
* Reduction uses $2^{521} \equiv c$ with $c = 43411369$ (`0x29667a9`). $c$ fits in 32 bits, so each fold is a fixed-width multiply-add.
* Multiplication is schoolbook. Folds repeat until bits 521 and above are clear. $p$ is then subtracted until the representative is in $[0, p)$.
* Arithmetic modulo $n$ is in `bench.c`. A wide product is split at bit 521, and the high half is multiplied by $2^{521} - n$.
* Inverses are Fermat exponentiation. The field computes $a^{p-2}$, and the scalar field computes $a^{n-2}$.
* Doubling uses the Jacobian formula for $a = 0$. Addition uses Jacobian coordinates and doubles when the two points are equal.
* Signing and key generation walk the scalar from bit 520 down to bit 0. Each bit doubles the accumulator and adds the generator when the bit is 1.
* Verification walks $u_1$ and $u_2$ together. Each bit doubles the accumulator, adds $G$ when the bit of $u_1$ is 1, and adds $Q$ when the bit of $u_2$ is 1.
* The sources are C11 and use `unsigned __int128`.

Curve parameters
----------------

`secp521k1` is $y^2 = x^3 + 10$ over $\mathbb{F}_p$.

* Field prime: $p = 2^{521} - 43411369$ (`c = 0x29667a9`, $p \equiv 7 \pmod{12}$)
* `p = 0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffd699857`
* Group order: `n = 0x1fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff240a46ffe355282aee415c128e83467b31a200f14bc305c13dfaa797ba91e2f3f` (521 bits, cofactor $h = 1$)
* Quadratic twist: order $3q$, cofactor $h' = 3$, `q = 0xaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaf3fc9300098e47f1b094e14f25d43dd6ef74aa5a3c14536a40ac72cd6c5e7007b`
* Base point `G`: `SHA-512("secp521k1 generator:1")`, even $y$

`secp521k1_params.h` stores $n$, $G$, $2G$, and $3G$ as nine-limb constants. `secp521k1_found.json` stores the same parameters as integers.

Check the point-count formula on every prime $p \equiv 7 \pmod{12}$ below 200, then build the self-test. The self-test checks the field vectors, checks $2G$ and $3G$, and checks that $nG$ is the point at infinity.

```
 $ python3 gen_secp521k1.py check-formula
 $ gcc -O2 -std=c11 -Wall -Wextra -Werror -o secp521k1 secp521k1.c
 $ ./secp521k1
```

`./secp521k1` prints `all checks passed` when those checks hold.

`python3 gen_secp521k1.py search` runs the search again and rewrites the header and the JSON file. The recorded run tested 29988 candidate field primes and stopped at this curve after 336.4 seconds.

Benchmarks
----------

Single-core median latency on an Intel Core i7-1165G7, `gcc 16.2.1 -O2`, logical CPU 7, powersave governor. [libsecp256k1](https://github.com/bitcoin-core/secp256k1) is commit `813a75e`, configured with `--with-asm=no`, window size 15, and the default generator tables. [libsecp384k1](https://github.com/callebtc/secp384k1) is commit `5ec1579`, built at `-O2` with window size 15 and the modules enabled by its default `./configure`. `secp521k1` is `bench.c` from this tree, also at `-O2`.

Each number is the median of five averages, and each average is ten samples. The sample loop is the one in libsecp384k1 `bench.h`. Round 1 ran near 4.1 GHz. Later rounds ran near 2.8 GHz. In every round, libsecp384k1 was slower than libsecp256k1, and `secp521k1` was slower than both on every operation it implements.

One scalar multiplication costs about $(521/384)^3 = 2.5$ times as much at 521 bits as at 384 bits when the algorithm stays the same. Verify here is 33.8 times libsecp384k1. Field multiplication is 5.3 times. `secp521k1` scans scalar bits. The two libraries use a window, a table of generator multiples, and the GLV endomorphism. `secp521k1` inverts by Fermat exponentiation. The libraries invert with SafeGCD.

| Operation | `libsecp256k1` | `libsecp384k1` | `secp521k1` | 384:256 | 521:384 |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `ec_keygen` | 23.5 µs | 57.4 µs | 3.09 ms | 2.4x | 53.9x |
| `ecdsa_sign` | 34.8 µs | 73.9 µs | 3.60 ms | 2.1x | 48.7x |
| `ecdsa_verify` | 54.1 µs | 153 µs | 5.17 ms | 2.8x | 33.8x |
| `ecdh` | 51.6 µs | 141 µs | 2.47 ms | 2.7x | 17.5x |
| `field_mul` | 24.7 ns | 51.1 ns | 270 ns | 2.1x | 5.3x |
| `scalar_mul` | 55.3 ns | 104 ns | 254 ns | 1.9x | 2.4x |
| `field_inverse` | 3.10 µs | 4.85 µs | 335 µs | 1.6x | 69.0x |

The same run also timed five operations. `bench.c` has no code for them:

| Operation | `libsecp256k1` | `libsecp384k1` | 384:256 |
| :--- | ---: | ---: | ---: |
| `ecdsa_recover` | 57.4 µs | 161 µs | 2.8x |
| `schnorrsig_sign` | 25.2 µs | 62.1 µs | 2.5x |
| `schnorrsig_verify` | 54.7 µs | 155 µs | 2.8x |
| `ellswift_encode` | 27.3 µs | 51.0 µs | 1.9x |
| `ellswift_decode` | 11.5 µs | 23.1 µs | 2.0x |

Library group operations used 5000 iterations per sample. `secp521k1` group operations used 80. `field_mul` and `scalar_mul` used 20000 for all three. `field_inverse` used 2000. The harness divides the sample time by the iteration count, so the table is microseconds or nanoseconds per call.

The [secp384k1 benchmark table](https://github.com/callebtc/secp384k1#benchmarks) reports verify at 16.0 µs and 39.6 µs on an Apple M5 Max. On this laptop the 384:256 ratios for sign, keygen, and verify are 2.1x to 2.8x. That table's matching ratios are 1.9x to 2.5x.

`bench.c` derives the nonce with one SHA-512. The libraries use RFC 6979. At 3.60 ms per signature, that hash is a small part of the measured sign time.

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

One `ecdsa_verify` call is about 5.17 ms, so one default sample is about 103 seconds and the 10-sample row is about 17 minutes. The table in this file used 80 iterations for `secp521k1` group operations. Set `SECP521K1_BENCH_ITERS=80` to repeat that choice. Every timed `secp521k1` run prints `self-check ok` before the table.
