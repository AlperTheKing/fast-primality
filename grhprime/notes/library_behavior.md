# What the libraries we compare against do, and what it costs: GMP 6.3.0, FLINT 3.5.0, OpenSSL 3.6.4

Note for the grhprime project, 27 Nov 2026. Part 1 was read in the source code at exactly the installed versions; wherever a behaviour can be seen from outside it was also checked by a measurement on this machine. Part 2 is measured. Code, inputs and raw samples are in `notes/library_behavior/` (list in section 9).

Notation: n is the odd number under test, n - 1 = 2^s d and n + 1 = 2^t e with d, e odd, (a/n) is the Jacobi symbol. "Unit" always means one `mpz_powm(r, B, (n-1)/2, n)` with B uniform in [2, n-2].

## 0. Findings in brief

1. **GMP `mpz_probab_prime_p(n, reps)`**, n above 35*2^46: trial division by the odd primes below the bit length of n (with a gap at the top, section 2.2), then a Baillie-PSW test: strong probable prime test to base 2, then a strong Lucas test with the parameters of Selfridge's method A. Only if reps > 24 it adds reps - 24 strong probable prime tests. The bases of these added tests come from a Mersenne Twister that is created inside every call from a constant built-in state and is never seeded: they are a fixed function of n (section 2.5). Base 2 is special-cased inside `mpn_powm`; no other one-limb base is (section 2.6).
2. **FLINT `fmpz_is_probabprime(n)`**, n of three or more limbs: trial division by the odd primes among the first 64*limbs + (bit length of the top limb) primes, a perfect-square test, a strong probable prime test to base 2 (through GMP's `mpz_powm`, hence with GMP's base-2 code), then an ordinary, not strong, Lucas test with method A parameters. No random choice, no rounds parameter. `fmpz_is_prime` returns a proof.
3. **OpenSSL `BN_check_prime`**: trial division, then 64 strong tests (n of at most 2048 bits) or 128 (larger) with fresh uniform bases from its private random generator.
4. **Cost for a prime input**, thread CPU time in units of one `mpz_powm`, range over the measured primes (estimator "cyc" of section 5.1; the other estimators are in Table 2):

   | bits | `mpz_probab_prime_p(n,24)`, (5/n) = -1 | same, (5/n) = +1 | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` | `mpz_powm` with base 2 |
   |---:|---:|---:|---:|---:|---:|---:|
   | 1024 | 4.03 - 4.13 | 4.47 - 4.49 | 11.07 - 11.52 | 2.88 - 2.97 | 1.00 | 0.85 - 0.87 |
   | 2048 | 3.64 - 3.66 | 4.05 - 4.06 | 10.77 - 11.38 | 2.85 - 2.87 | 1.00 - 1.01 | 0.85 |
   | 4096 | 3.47 - 3.53 | 3.63 - 3.68 | 11.05 - 11.41 | 2.62 - 2.74 | 1.00 - 1.01 | 0.87 - 0.88 |
   | 8192 | 3.12 - 3.17 | 3.48 - 3.55 | 10.43 - 11.02 | 2.54 - 2.59 | 1.02 - 1.06 | 0.86 - 0.91 |

   On a balanced semiprime all three probable-prime routines stop after the base-2 test: 0.85 to 0.93 units.
5. **Residue class.** The class of n modulo 8 (1 mod 8, 5 mod 8, 3 mod 4) has no measurable effect on either library (at 1024 bits, 20 primes per class: cell means differ by less than 0.02 units). GMP's cost does depend on the Jacobi symbol (5/n), that is on n mod 5: primes with n = 2 or 3 (mod 5) take a special Fibonacci code path and are 4 to 10 percent cheaper. FLINT shows no such dependence.
6. **Guarantees.** None of `mpz_probab_prime_p(n,24)`, `mpz_probab_prime_p(n,31)`, `fmpz_is_probabprime` uses any randomness, so none carries a probabilistic error bound for a fixed input; they are right or wrong on each composite, and no composite on which they are wrong is known. `BN_check_prime` and a seven-round test with uniform random bases carry the classical proven bound (section 6).
7. **Corrections to SPEC.md** (section 7): GMP's Baillie-PSW costs 3.1 to 4.5 units, not "2.6 to 3"; "GMP does not exploit short bases" is false for the base 2; the seven extra rounds of `(N, 31)` are deterministic; and above about 4000 bits the cycle count of one and the same `mpz_powm` call changes by up to 23 percent with the stack position of the caller, which the benchmark protocol has to control.

## 1. Sources

Web access was available. No tarball was downloaded; single files were read at the release tag.

- **GMP 6.3.0.** The repository browser of gmplib.org answered 404 for every path tried (`https://gmplib.org/repo/gmp-6.3/...`). The files were read as members of the release tarball `gmp-6.3.0.tar.xz` through `https://fossies.org/linux/misc/gmp-6.3.0.tar.xz/gmp-6.3.0/<path>?m=t` and compared byte for byte (SHA-256) with the copies in Debian's source package `gmp 2:6.3.0+dfsg-5`, `https://sources.debian.org/data/main/g/gmp/2:6.3.0+dfsg-5/<path>`. All 15 code files agree; the manual `doc/gmp.texi` is not contained in Debian's package and was read in the tarball view only. The checksum of the tarball itself was not verified, because the tarball was not fetched. Official location of the tarball: `https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz`.
- **FLINT 3.5.0.** Tag `v3.5.0` of `https://github.com/flintlib/flint` (commit `92f8444a0e9be75beff8b8413ebfa9a6c21dd260`), files at `https://raw.githubusercontent.com/flintlib/flint/v3.5.0/<path>`. Note: there is no file `src/fmpz/is_probabprime.c` in 3.5.0; `fmpz_is_probabprime` is defined in `src/fmpz/is_prime.c`.
- **OpenSSL 3.6.4** (the installed `openssl@3`; `openssl version` prints "OpenSSL 3.6.4 25 Aug 2026"). Tag `openssl-3.6.4` of `https://github.com/openssl/openssl`, files at `https://raw.githubusercontent.com/openssl/openssl/openssl-3.6.4/<path>`.
- **Installed builds.** `pkg-config --modversion gmp flint` gives 6.3.0 and 3.5.0. `gmp.h` records the build as `clang`, `-O2 -pedantic -march=armv8-a`, 64-bit limbs, no nails. `flint-config.h` has `FLINT_HAVE_FFT_SMALL 1` and `FLINT_HAVE_ASSEMBLY_armv8 1`; `libflint` links against the same `libgmp.10.dylib`.

SHA-256 of every file as read (also in `library_behavior/out/source_hashes.txt`):

| library | file | SHA-256 | second copy |
|---|---|---|---|
| gmp-6.3.0 | `mpz/pprime_p.c` | `d01396fb72f203907f5b5d404dab4961ff81866f427a7eb53591411a7fe2da8f` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/millerrabin.c` | `b06e31750fa168badecdbff38c7e0e2676a3d43697c418c4c205a2386acd540b` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/stronglucas.c` | `6593722b389e44d4e693cadf1476474b828b1ee72e32598998ac4d80d7b8ba8e` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/lucmod.c` | `0f5938af48af7cfd5c3ac9bc5ce500ae2fa708961df35f08277b40756bf0926c` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpn/generic/strongfibo.c` | `872b14a472cc6e59007cae70b54dbcaec211ccb1953f3566f29802b58c1bbaf9` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpn/generic/fib2m.c` | `9e97b65da3e07ac60105a3850ecc5f8ddf91cd5457f9c5276984f48de26e596f` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/powm.c` | `78f9a6940e32c13f0c6cf8e3d9ee8f7c0f1eaa1e67545fe654f40f6661a35203` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpn/generic/powm.c` | `00e94d31c7e9d086438c339577152a65c76d79859d09a3f5c6d874a749753db6` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `rand/randdef.c` | `793962087621f62f15b7952dbd3ae23a062bd139cb3f179577dc1e43c9ab5eea` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `rand/randmt.c` | `0926c82fb043f0d465b703620f2ce63c5236d5ae2c6648e3e27d1b0972f23fc2` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `rand/randmts.c` | `c44cfe21a5266671f57313f89e23f0bacac6803140e918cf47432596a762f291` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/urandomm.c` | `7240153161fd108a7cbd043ba6a9f6edd1996b2a2164a179ee9ada6f377a488e` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `mpz/mul.c` | `743b070fb0edeb35581aec7d440e486b8d4dfebb4b5fc0f492df2fd494af44f9` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `gmp-impl.h` | `7e10f925e81176a7f5e2c7af5c86b050449f949b49f8c258f00dbbe52b6d18dc` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `rand/randmt.h` | `6db0b838f0bbaeb9fdfbc8f2b3399b5fb6712ec42d3d02491d6fef7db03b7dac` | identical in Debian 2:6.3.0+dfsg-5 |
| gmp-6.3.0 | `doc/gmp.texi` | `affc59d578fe92a592b702336d782aa16fbb1a67edbf0f84b4c2e75d4ebe5e69` | not contained in Debian's package |
| flint-3.5.0 | `src/fmpz/is_prime.c` | `56a893f1408917417b1edb33c9457ea5d542fc5e5b196cb7bf355f2f50c44266` |  |
| flint-3.5.0 | `src/fmpz/is_strong_probabprime.c` | `091ac12f114ae672bbeb77ca85637906b6e7b91fc6987b43a2efbf7cb530426a` |  |
| flint-3.5.0 | `src/fmpz/is_probabprime_lucas.c` | `a2bb17fedd7584e33cc862e52be42388bb593d05f56e748774c63df45bef61b9` |  |
| flint-3.5.0 | `src/fmpz/is_probabprime_BPSW.c` | `c6add7e938b5e70cb55fae3225265d7b470bc8220c13245ca99937e9f69a79a4` |  |
| flint-3.5.0 | `src/fmpz/lucas_chain.c` | `9f6822ba176a4e6b8086170fc902286979e772a74889ae702cdbc10056e57e4e` |  |
| flint-3.5.0 | `src/fmpz/powm.c` | `a325ffdefa7a10b71ea501c55cd0a6de05008fed4bc831eb5ef24dee4b1a51df` |  |
| flint-3.5.0 | `src/mpn_extras/factor_trial.c` | `84b64302b66f120dd1553791402baa414eec29eeb235ddce965e944782e76fd5` |  |
| flint-3.5.0 | `src/fmpz_mod/ctx.c` | `73a8f5c7090304e997a0059f5b60fd249247d67860e78f1af2eb68f729d4670a` |  |
| flint-3.5.0 | `src/fmpz_mod/mul.c` | `e60779d09013ab0796ce0545ea9e7fb047bffa584aa1ddaba79b59aced4227cc` |  |
| flint-3.5.0 | `src/mpn_mod/ctx.c` | `d7992de2f176cb9cd73eebcfdecd9af5ee932e7f5e1f81b17be2b9397c9219ac` |  |
| flint-3.5.0 | `src/mpn_mod/ring.c` | `6997debd9dde45789306463943dc3d503cbe819cbccb01efdbfa7e9d14654615` |  |
| flint-3.5.0 | `src/mpn_mod.h` | `649bc09bfb18dc0a401ab3d97820d65346c8610ad75d0e13eea40196ca65229a` |  |
| flint-3.5.0 | `src/gr/fmpz_mod.c` | `9fb16ed8c22e56f1470ddc2f2db91f29f758c92a1dd57431f9cbad813e57858c` |  |
| flint-3.5.0 | `src/ulong_extras/ll_is_prime.c` | `f2b904346af95b8d148d19a1458b647c056201de27790f57376720f300be3457` |  |
| flint-3.5.0 | `doc/source/fmpz.rst` | `ad4e8d33e782d3a089f96a0e8803d401091a0ffab2244f986b79f4001ad75593` |  |
| openssl-3.6.4 | `crypto/bn/bn_prime.c` | `a7ca55502493a31580ee26d2bb445a46b34d52b89105df7dbc01b700f93feb19` |  |
| openssl-3.6.4 | `crypto/bn/bn_prime.h` | `931ec406e0bb3a5abd0dd542d4e1691b8373ebb09cf6f4336f98a2a7880b1817` |  |
| openssl-3.6.4 | `crypto/bn/bn_rand.c` | `cb28bd36f1c9ec65f97b62378b70bcca4008dacc4b79975d0897e31f36f0348c` |  |
| openssl-3.6.4 | `doc/man3/BN_generate_prime.pod` | `89d2ad5551fb8cbb33c450add33f6661381ab01243f69ee07e3fc2fc419bdc8b` |  |

## 2. GMP 6.3.0: `mpz_probab_prime_p(n, reps)`

### 2.1 Call sequence

`mpz_probab_prime_p` (file `mpz/pprime_p.c`):

1. If |n| <= 10^6: exact answer by trial division with the static function `isprime`; returns 2 or 0. A negative n is replaced by |n|.
2. If n is even: return 0.
3. Trial division, first part: `r = n mod PP` with one call of `MPN_MOD_OR_PREINV_MOD_1`, where `PP = 0xE221F97C30E94E1D` is the product of the primes 3 to 53 (`gmp-impl.h`, 64-bit limbs, `PP_FIRST_OMITTED` = 59); return 0 if r is divisible by one of these 15 primes.
4. Trial division, second part: the loop `for (q = PP_FIRST_OMITTED; q < ln2; q += 2)` with `ln2 = mpz_sizeinbase (n, 2)` (section 2.2).
5. `return mpz_millerrabin (n, reps);`

`mpz_millerrabin` (file `mpz/millerrabin.c`, exported as `__gmpz_millerrabin`):

1. Writes n - 1 = 2^k q.
2. `mpz_set_ui (x, 2); is_prime = millerrabin (n, x, y, q, k) && mpz_stronglucas (n, x, y);` This is the Baillie-PSW test.
3. If it passed and n < 35*2^46 (about 2.46*10^15): return 2. The compile-time switch `GMP_BPSW_NOFALSEPOSITIVES_UPTO_64BITS` that would raise this limit to 2^64 is 0 by default.
4. Otherwise `reps -= 24; if (reps > 0)`: the extra rounds of section 2.5.

The static `millerrabin (n, x, y, q, k)`: `mpz_powm (y, x, q, n)`; pass if y = 1 or y = n - 1; otherwise up to k - 1 times `mpz_powm_ui (y, y, 2L, n)`, pass as soon as y = n - 1; fail after the loop.

### 2.2 Trial division limits

The second loop multiplies consecutive primes q = 59, 61, ... into one limb `p` as long as the product fits (`umul_ppmm`, high limb zero). When the next prime would overflow, it computes n mod p (`MPN_MOD_OR_MODEXACT_1_ODD`), tests the remainder against the primes of that batch, and starts a new batch with q. **There is no test after the loop**: the batch that is still open when q reaches the bit length is never divided into n.

Simulation of this loop (`facts.c`, section A1):

| bits of n | odd primes really tested | largest tested | primes below the bit length that are not tested |
|---:|---:|---:|---|
| 1024 | 165 | 983 | 991, 997, 1009, 1013, 1019, 1021 |
| 2048 | 305 | 2017 | 2027, 2029, 2039 |
| 4096 | 560 | 4073 | 4079, 4091, 4093 |
| 8192 | 1026 | 8179 | 8191 |
| 16384 | 1898 | 16369 | 16381 |

Measurement (`facts.c`, section A2): for each of the 183 odd primes q < 1100 a composite q*P of exactly 1024 bits was built (P without prime factor below 2^16) and the retired instructions of `mpz_probab_prime_p(q*P, 24)` were counted. The call costs a few times 10^4 instructions when trial division finds q (at most 3.1*10^4 in the run on disk) and at least 3.37*10^6 (a full base-2 exponentiation) otherwise. The primes that were not found are exactly 991, 997, 1009, 1013, 1019, 1021 and all primes above 1024; zero disagreements with the simulation. This gap is harmless for correctness (the base-2 test follows) and its cost is nil; it is recorded because the task asked for the limits.

The cost of the whole trial division is negligible: in retired instructions, `mpz_probab_prime_p(n,24)` exceeds `__gmpz_millerrabin(n,24)` by 0.006 to 0.008 units at 1024 bits and by at most 0.003 units from 2048 bits on (Tables 2 and 3).

### 2.3 The Baillie-PSW part

**Strong test to base 2.** Function `millerrabin` above with x = 2. The exponentiation is `mpz_powm` with a one-limb base equal to 2, which takes a special path (section 2.6).

**Strong Lucas test.** `mpz_stronglucas (n, V, Qk)` (file `mpz/stronglucas.c`, exported as `__gmpz_stronglucas`). Parameter choice, for 64-bit limbs (g = n mod (2^48 - 1) by `mpn_mod_34lsub1`, from which the residues modulo 3, 5, 7, 13, 17 are read):

| order | condition | D | Q | code |
|---:|---|---:|---:|---|
| 1 | (5/n) = -1, i.e. n = 2, 3 (mod 5) | 5 | -1 | `return mpn_strongfibo (PTR (n), SIZ (n), PTR (V));` |
| 2 | n = 3, 5, 6 (mod 7) | -7 | 2 | general path |
| 3 | (n/11) = -1 | -11 | 3 | general path |
| 4 | n = 2, 5, 6, 7, 8, 11 (mod 13) | 13 | -3 | general path |
| 5 | n = 2 (mod 3) | -15 | 4 | general path |
| 6 | n not in {±1, ±2, ±4, ±8} (mod 17) | 17 | -4 | general path |
| 7 | otherwise: perfect-square test (only if n = 1 mod 8), then the absolute values 19, 23, 25, 29, 31, 35, ... (the integers prime to 6), with the sign that makes D = 1 (mod 4); the first with (D/n) = -1 is taken; (D/n) = 0 returns composite | that D | (1-D)/4 | general path |

In all cases P = 1 and Q = (1 - D)/4 (the code keeps |D| and computes `Q = (D & 2) ? (D >> 2) + 1 : -(long) (D >> 2)`).

*This is Selfridge's method A* (the first D in 5, -7, 9, -11, 13, -15, ... with (D/n) = -1, P = 1, Q = (1 - D)/4; statement of the method checked in [BFW21], section 2.3). GMP leaves out |D| = 9 and every later multiple of 3. That never changes the result: let n be odd and let D' = 1 (mod 4) with 3 | D' and |D'| = 9 or |D'| >= 21, and suppose (D/n) = 1 for every earlier member D of the sequence. For D = 1 (mod 4) and odd n > 0 the reciprocity law gives (D/n) = (n/|D|). Hence (n/5) = 1 and (n/15) = 1, so (n/3) = 1; and for every prime p with 5 <= p < |D'| one of p, -p is an earlier member, so (n/p) = 1. All prime factors of |D'| are 3 or such p, so (D'/n) = (n/|D'|) = 1. A symbol equal to 0 cannot occur for |D| <= 53 inside `mpz_probab_prime_p`, because the trial division has removed those n.

The test itself, with n + 1 = 2^t e (the code calls t `b0`): `mpz_lucas_mod` (file `mpz/lucmod.c`) computes U_e, then V_e and Q^e, and reports success if U_e = 0 or V_e = 0 (mod n); otherwise `mpz_stronglucas` iterates V <- V^2 - 2 Q^k, Q^k <- (Q^k)^2 and succeeds if some V_{2^r e}, 1 <= r < t, is 0 (mod n). This is the strong Lucas probable prime test in the sense of [BW80] (definition as restated in [BFW21], section 2.4, congruences (11), (12)). For D = 5 the same is done by `mpn_strongfibo` (file `mpn/generic/strongfibo.c`) on the Fibonacci and Lucas numbers, with `mpn_fib2m` (file `mpn/generic/fib2m.c`).

Work per exponent bit (read from the two loops):

- general path, `mpz_lucas_mod`: three squarings (`mpz_mul` with equal operands, which `mpz/mul.c` turns into `mpn_sqr`), two reductions `mpz_tdiv_r` of a double-length number, one or two multiplications by the small integer Q, and additions;
- Fibonacci path, `mpn_fib2m`: two squarings `mpn_sqr`, two reductions `mpn_tdiv_qr` of 2m+1 limbs by m limbs, shifts and additions.

Both paths divide by n with a general division routine; neither uses Montgomery reduction or a precomputed inverse. One `mpz_powm` spends one squaring and one Montgomery reduction per bit plus one multiplication per window. That is why the Lucas step alone costs 2.2 to 3.6 units (Table 3, column `__gmpz_stronglucas`).

### 2.4 What `reps` does

- reps <= 24 (including 0 and negative values): trial division and Baillie-PSW, nothing else.
- reps > 24: after a successful Baillie-PSW test, exactly reps - 24 further strong probable prime tests (fewer if one fails). `mpz_probab_prime_p(n, 31)` runs seven. Measured, in instructions: the difference between `(n,31)` and `(n,24)` is 6.999 to 7.011 units, and seven strong tests with a wide base cost 6.988 to 7.004 units (Table 6).
- For n < 35*2^46 that pass Baillie-PSW the function returns 2 and runs no further test, whatever reps is.

Checked on the installed library (`facts.c`, section F). Instructions of `mpz_probab_prime_p(n, reps)` for the 1024-bit prime id 0, in units: 3.012 to 3.014 for reps = -5, 0, 1 and 24 (single calls; the four counts agree within 0.06 percent); 4.018, 5.009, 9.999, 18.994 for reps = 25, 26, 31, 40, that is 1.004, 1.995, 6.985, 15.980 units more than for 24. Return values: 2 for the prime 2462906046118411 just below 35*2^46 = 2462906046218240 (called with reps = 31), 1 for the prime 2462906046218251 just above it (with reps = 24 and 31).

The manual (`doc/gmp.texi`, `mpz_probab_prime_p`) describes the function as trial divisions, a Baillie-PSW test and then reps - 24 Miller-Rabin tests, and says that a composite is accepted with "an asymptotic probability of less than 4^(-reps)". No such statement is proved for this code; see section 6.

### 2.5 The bases of the extra rounds

Code (`mpz/millerrabin.c`): `gmp_randinit_default (rstate);` then in a loop `mpz_urandomm (x, rstate, nm); mpz_add_ui (x, x, 3L);` with nm = (n - 5)/2, and `gmp_randclear (rstate);` at the end. So x is drawn from [3, (n-1)/2].

- Generator: `gmp_randinit_default` is `gmp_randinit_mt` (`rand/randdef.c`), a Mersenne Twister with N = 624, M = 397 (`rand/randmt.h`).
- Seed: none. `__gmp_randinit_mt_noseed` (`rand/randmt.c`) copies the constant table `default_state` (described in the source as the buffer for the default seed, `DEFAULT_SEED 5489`) and sets the index to `WARM_UP % N` = 2000 mod 624 = 128. `mpz/millerrabin.c` contains no call of a seeding function, and the state is created anew in every call.
- Draw: `mpz_urandomm` (`mpz/urandomm.c`) takes L random bits, L the bit length of nm (one less if nm is a power of two), and repeats while the value is >= nm (at most 80 times).

Consequences. (i) The bases are a deterministic function of n; two calls with the same n use the same bases. (ii) More is true: for a fixed bit length L the generator produces one universal sequence of L-bit strings c_1, c_2, ..., and the bases for n are 3 + c_j for those j with c_j < (n-5)/2, in order. All n of the same size share the candidate list.

Check with the public API (`facts.c`, section D): for the six 1024-bit primes of the benchmark, the first four bases drawn exactly as above start with the 64-bit prefixes

- id 0 and id 5 (the two largest n): `bc1775bc70409cc6`, `96cee4f26eabce90`, `a7cc2c11068c69d5`, `8fcfa0a14ca914ca`;
- id 4: `96cee4f26eabce90`, `a7cc2c11068c69d5`, `8fcfa0a14ca914ca`, `a2d65f123a41a1ef`;
- id 1: `96cee4f26eabce90`, `8fcfa0a14ca914ca`, ...; id 2 and id 3: `8fcfa0a14ca914ca`, ...

identical in two passes, and each list is the universal list with the values above (n-5)/2 struck out. The bases used inside `mpz_probab_prime_p` itself cannot be observed from outside; that they are these follows from the source only.

### 2.6 Is the base-2 exponentiation special-cased? Yes

`mpz_powm` (`mpz/powm.c`) calls `mpn_powm` (`mpn/generic/powm.c`), which begins with

```c
  if (bn == 1 && bp[0] == 2)
    {
      mpn_2powm (rp, ep, en, mp, n, tp);
      return;
    }
```

`mpn_2powm` (same file, static) takes the top bits of the exponent (about log2 of the bit length of n) at once by starting from a power of two, converts it to Montgomery form, and then for every remaining exponent bit does one squaring, one Montgomery reduction, and for a 1-bit a doubling modulo n (a shift, or `mpn_rsblsh1_n`). There is no table and no window multiplication. Every other base, one-limb or not, goes through the sliding-window code of `mpn_powm` (window width from `win_size`: 6 for a 1023-bit exponent, 7 for 2047 and 4095 bits, 8 for 8191 bits).

Measured (`facts.c`, section E, retired instructions of one `mpz_powm(r, base, (n-1)/2, n)`, minimum of five calls, relative to a wide base):

| bits | base 2 | base 3 | random 64-bit base |
|---:|---:|---:|---:|
| 1024 | 0.831 | 1.000 | 1.000 |
| 2048 | 0.845 | 1.000 | 1.000 |
| 4096 | 0.860 | 1.000 | 1.000 |
| 8192 | 0.874 | 0.999 | 0.999 |

In time (Table 3): base 2 costs 0.85 to 0.91 units, a 64-bit base 0.99 to 1.03 units.

## 3. FLINT 3.5.0

### 3.1 `fmpz_is_probabprime(n)`

`fmpz_is_probabprime(n)` is `_fmpz_is_prime(n, 0)` and `fmpz_is_prime(n)` is `_fmpz_is_prime(n, 1)` (file `src/fmpz/is_prime.c`). For proved = 0:

1. n that fits a small `fmpz`, or one limb: `n_is_prime`. Negative: 0. Even: 0.
2. Two limbs: `n_ll_is_prime` (file `src/ulong_extras/ll_is_prime.c`; according to the comments there and in `is_prime.c`: trial division, a base-2 strong test, and a certified strong test for n below about 2^81.5); if it returns "undecided", step 6.
3. Three or more limbs: `flint_mpn_factor_trial(d, size, 1, trial_primes)` with `bits = size * FLINT_BITS + FLINT_BIT_COUNT(d[size-1]); trial_primes = bits;` (section 3.2). A factor: return 0.
4. `fmpz_is_square(n)`: return 0.
5. `fmpz_is_strong_probabprime(n, 2)`; failure: return 0.
6. `return fmpz_is_probabprime_lucas(n);`

There is no rounds parameter and no random number is used. The same input always follows the same path.

### 3.2 Trial division limit

`flint_mpn_factor_trial(x, xsize, start, stop)` (file `src/mpn_extras/factor_trial.c`) tests `primes[i]` for start <= i < stop, with `primes[0]` = 2. With start = 1 and stop = `bits`, the primes tried are p_2 = 3, ..., p_stop (p_j the j-th prime). The variable `bits` is not the bit length of n: it is 64*size plus the bit length of the top limb, 64 more than the bit length. For n of exactly 1024, 2048, 4096, 8192, 16384 bits the last prime tried is p_1088 = 8731, p_2112 = 18439, p_4160 = 39541, p_8256 = 84719, p_16448 = 181457.

Measurement (`facts.c`, section B, instructions of `fmpz_is_probabprime(q*P)`): for a 1024-bit n the call is cheap (1.9*10^5 instructions) for q = p_1086, p_1087, p_1088 and costs a full base-2 test (3.5*10^6) for q = p_1089, p_1090; for a 1000-bit n (also 16 limbs, top limb of 40 bits) the cut is between p_1064 and p_1065; for a 2048-bit n between p_2112 and p_2113. All three agree with the formula.

Cost of this trial division for a prime n (Table 3, last column): 0.076, 0.056, 0.017, 0.008 units at 1024, 2048, 4096, 8192 bits.

### 3.3 `fmpz_is_strong_probabprime(n, a)`

File `src/fmpz/is_strong_probabprime.c`. No trial division. The base is reduced modulo n; if it is 0, 1 or n - 1 the function returns 1 at once. Otherwise y = a^d mod n by `fmpz_powm`; pass if y = 1 or y = n - 1; otherwise up to s - 1 squarings (`fmpz_mul`, `fmpz_mod`), pass when y = n - 1.

`fmpz_powm` (file `src/fmpz/powm.c`): for a multi-limb modulus it calls GMP's `mpz_powm`, both for a small and for a large base, unless the modulus has 70000 bits or more and `FLINT_HAVE_FFT_SMALL` is set (then FLINT's own generic exponentiation is used). So below 70000 bits the base-2 test of FLINT runs GMP's `mpn_2powm`, and FLINT has no base-2 special case of its own. Measured: `fmpz_powm` with a wide base executes the same number of instructions as `mpz_powm` (ratio 1.000) and costs 1.00 to 1.01 units up to 4096 bits (1.02 to 1.06 at 8192 bits, see section 5.6); `fmpz_is_strong_probabprime(n, 2)` costs the same as `mpz_powm` with base 2 (Table 3).

### 3.4 `fmpz_is_probabprime_lucas(n)`

File `src/fmpz/is_probabprime_lucas.c`. Returns 0 for n <= 1, `n == 2` for even n, 0 for a perfect square. Then:

1. D runs through 5, -7, 9, -11, 13, ... until `fmpz_jacobi(D, n) == -1`. This is method A literally.
2. Q = (1 - D)/4 and g = gcd(Q, n). If g = n: next D. If 1 < g < n: return 0.
3. A = Q^(-1) - 2 mod n, m = (n + 1)/2, and `fmpz_lucas_chain(Vm, Vm1, A, m, n)` (file `src/fmpz/lucas_chain.c`) computes V_m and V_{m+1} of the sequence V_0 = 2, V_1 = A, V_{k+1} = A V_k - V_{k-1}.
4. Return whether n divides A V_m - 2 V_{m+1}.

**Claim.** Step 4 tests U_{n+1}(1, Q) = 0 (mod n), where U_k(P, Q) is the Lucas sequence with U_0 = 0, U_1 = 1, U_{k+1} = P U_k - Q U_{k-1}. So this is the ordinary Lucas probable prime test with method A parameters ("lprp(P, Q)" in [BFW21]), not the strong one.

*Proof.* Work in the ring R = (Z/n)[x]/(x^2 - x + Q) and let a be the class of x and b = 1 - a, so a + b = 1, ab = Q, U_k(1, Q)(a - b) = a^k - b^k, V_k(1, Q) = a^k + b^k. Q is invertible modulo n (step 2), hence a and b are units of R. Put c = a b^(-1). Then c + c^(-1) = (a^2 + b^2)/Q = (1 - 2Q)/Q = A and c c^(-1) = 1, so the sequence of step 3 is V_k(A, 1) = c^k + c^(-k), and U_k(A, 1)(c - c^(-1)) = c^k - c^(-k). The identity 2 V_{k+1} = P V_k + (P^2 - 4Q) U_k, applied to the pair (A, 1), gives A V_m - 2 V_{m+1} = -(A^2 - 4) U_m(A, 1). Now A^2 - 4 = (A - 2)(A + 2) = (1 - 4Q)/Q^2 = D/Q^2, a unit modulo n because (D/n) = -1 forces gcd(D, n) = 1. And c^m - c^(-m) = (a^(2m) - b^(2m))/Q^m while c - c^(-1) = (a^2 - b^2)/Q = (a - b)/Q, so (a - b) U_m(A, 1) = Q^(1-m) (a - b) U_{2m}(1, Q); since (a - b)^2 = D is a unit, a - b is a unit and U_m(A, 1) = Q^(1-m) U_{2m}(1, Q) in Z/n. With 2m = n + 1: n divides A V_m - 2 V_{m+1} if and only if n divides U_{n+1}(1, Q). ∎

Every strong Lucas probable prime is a Lucas probable prime ([BFW21], section 2.4), so FLINT's test accepts every n that GMP's Lucas step accepts for the same (P, Q), and possibly more.

Work per bit of m (`_gr_lucas_chain`): one modular multiplication V_j V_{j+1} and one modular squaring, two subtractions. The ring is chosen in `fmpz_lucas_chain`: `gr_ctx_init_mpn_mod` for 2 to 16 limbs (`MPN_MOD_MAX_LIMBS` = 16 in `src/mpn_mod.h`; `mpn_mod_mul` in `src/mpn_mod/ring.c` multiplies and then reduces with the precomputed inverse of `flint_mpn_preinvn`), otherwise `gr_ctx_init_fmpz_mod`, whose multiplication `_fmpz_mod_mulN` (`src/fmpz_mod/mul.c`) is `fmpz_mul` followed by `fmpz_fdiv_r_preinvn` when n has more than 20*64 = 1280 bits and by a plain `fmpz_mod` between 1025 and 1280 bits (`src/fmpz_mod/ctx.c`). So at 1024 bits the chain runs in the fixed-size ring and from 2048 bits on in `fmpz_mod` with a precomputed inverse. Measured cost of the Lucas step: 1.96 to 2.02, 1.94 to 1.96, 1.73 to 1.76, 1.61 to 1.65 units at 1024, 2048, 4096, 8192 bits.

### 3.5 `fmpz_is_probabprime_BPSW(n)`

File `src/fmpz/is_probabprime_BPSW.c`: `fmpz_is_strong_probabprime(n, 2) && fmpz_is_probabprime_lucas(n)` and nothing else; no trial division. It is `fmpz_is_probabprime` without steps 3 and 4 of section 3.1.

### 3.6 `fmpz_is_prime(n)`

Same file as 3.1 with proved = 1: the same trial division, square test and base-2 strong test, and then, instead of the Lucas test, a primality proof. Up to four passes with a trial-division bound (ln n)^3/100 + 20, multiplied by 10 from pass to pass, collect the primes below the bound dividing n - 1 and n + 1; then `fmpz_is_prime_pocklington` (n - 1 method) with a refinement when the factored part F of n - 1 satisfies F^2 < n <= F^3, otherwise `fmpz_is_prime_morrison` (n + 1 method) with the analogous refinement, then the combined n - 1 / n + 1 criterion, `fmpz_divisor_in_residue_class_lenstra`, and finally `aprcl_is_prime`. No random bases. The return value 1 means "proved prime" (the function throws if it cannot decide).

One call each, for the 3 mod 4 benchmark primes (id 4): 1024 bits: 1.445 s of thread CPU time, about 6.2*10^3 units; 2048 bits: 24.5 s, about 1.6*10^4 units; both returned 1 (`out/isprime_1024.txt`, `out/isprime_2048.txt`). Not run at 4096 and 8192 bits.

### 3.7 Answers to "the same questions" in one table

| function | trial division | strong test | Lucas test | parameter rule | random bases | base 2 special-cased |
|---|---|---|---|---|---|---|
| `fmpz_is_probabprime` | odd primes up to p_stop, stop = 64*limbs + bit length of the top limb | base 2 | ordinary, U_{n+1} = 0 | method A | none | only through GMP's `mpz_powm` |
| `fmpz_is_strong_probabprime(n, a)` | none | base a given by the caller | none | | none | only through GMP |
| `fmpz_is_probabprime_lucas` | none | none | ordinary | method A | none | |
| `fmpz_is_probabprime_BPSW` | none | base 2 | ordinary | method A | none | only through GMP |
| `fmpz_is_prime` | as `fmpz_is_probabprime` | base 2, as a filter | none | | none | only through GMP |

## 4. OpenSSL 3.6.4: `BN_check_prime`

File `crypto/bn/bn_prime.c`. `BN_check_prime(p, ctx, cb)` is `ossl_bn_check_prime(p, 0, ctx, 1, cb)`, which raises the number of checks to `bn_mr_min_checks(bits)` = 64 if bits <= 2048 and 128 otherwise, and calls `bn_is_prime_int`:

1. Trial division by `primes[1]`, ..., `primes[k-1]` of the table in `bn_prime.h` (`primes[0]` = 2), k = `calc_trial_divisions(bits)` = 64, 128, 384, 1024, 2048 for at most 512, 1024, 2048, 4096 bits and above. The last primes tried are 311, 719, 2657, 8161, 17863.
2. `ossl_bn_miller_rabin_is_prime(w, checks, ctx, cb, 0, &status)`: in each round a new base `BN_priv_rand_range_ex(b, w3, 0, ctx)` plus 2, with w3 = w - 3, i.e. uniform on [2, w - 2] by rejection sampling from the private random generator (`crypto/bn/bn_rand.c`, `bnrand_range`); z = b^m mod w with `BN_mod_exp_mont`; the usual strong test.

So: 64 rounds up to 2048 bits, 128 rounds above, and the bases are random. The manual page (`doc/man3/BN_generate_prime.pod`) states the same counts and the error rates 2^-128 and 2^-256.

Measured with the installed library (`ossl_rounds.c`; the callback is invoked once per completed round): primes of 256, 512, 1024, 2047, 2048 bits: 64 rounds; 2049, 3072, 4096, 8192 bits: 128 rounds. Thread CPU time for a prime (benchmark input id 4; ratio of minima, in brackets ratio of medians): 42 [46] units at 1024 bits (9 repetitions), 49 [54] at 2048 (7), 109 [96] at 4096 (3 repetitions only), 112 at 8192 (a single run); for a semiprime 0.7 to 0.9 units. These few-repetition numbers are rough (10 percent). OpenSSL's own exponentiation is cheaper than `mpz_powm` at these sizes (about 0.7 to 0.9 units per round), which is a fact about this build and was not examined further.

## 5. Measurements

### 5.1 Protocol

- Machine: Apple M4 Max (12 performance and 4 efficiency cores), macOS 27.2.1, Apple clang 21.0.0, programs compiled with `-O2`. Load average between 137 and 190 during all runs (unrelated jobs). Never more than four of my single-thread processes at a time. My processes received 13 to 21 percent of a core, so wall time is meaningless here, as expected.
- Clock: `clock_gettime(CLOCK_THREAD_CPUTIME_ID)`; one call costs 0.10 to 0.16 microseconds (`probe_sched.c`). Each sample also records wall time and, from `proc_pid_rusage(RUSAGE_INFO_V4)`, the retired instructions and cycles of the (single-threaded) process.
- Program `bench.c`. Per input: one untimed pass, then R interleaved repetitions. In each repetition every routine is called once, in an order rotated from repetition to repetition, and the unit is measured four times, spread over the repetition. R = 101, 61, 31, 15 for 1024, 2048, 4096, 8192 bits (so 404, 244, 124, 60 unit samples per input). A sample is 8 consecutive calls at 1024 bits, 2 at 2048 bits, 1 otherwise; all numbers below are per call. Total thread CPU time of the main run: 480 s.
- The unit: `mpz_powm(r, B, E, n)`, E = (n-1)/2 (one bit shorter than n), B uniform in [2, n-2] from a seeded generator, fixed per input.
- Return values were recorded for every sample (Table 7 in `out/tables.md`): all probable-prime routines returned 1 on the 24 primes and 0 on the 4 semiprimes, always.

Four estimators of "cost of X in units", U being the unit for the same input:

- **t-min** = min CPU time of X / min CPU time of U; **t-med** = median / median. These are the measures prescribed for the project.
- **cyc** = min cycles of X / min cycles of U. A ratio of cycle counts is the ratio of CPU times at one common core frequency.
- **ins** = median instructions of X / median instructions of U. Instructions are reproducible to 0.1 percent here and independent of load, core type and frequency, but they measure work, not time.

Why cyc is the estimator I rely on. The performance cores were seen at several frequency levels (cycles per CPU-second of single unit samples cluster at 3.10, 3.30 and 3.47 GHz; a sample that ran on an efficiency core shows 2.59 GHz and less than half the instructions per cycle). The minimum CPU time of a routine is reached in whichever sample happened to run at the highest level, so t-min compares samples taken at different frequencies and moves by several percent from run to run. A second, independent run of the 1024- and 2048-bit inputs (41 and 25 repetitions) reproduced cyc within 0.9 percent for every routine of Table 2 and within 0.5 percent for `mpz_probab_prime_p(n,24)` (largest changes: 4.483 to 4.501, and 11.127 to 11.221 for `(n,31)`), whereas t-min moved by up to 5 percent (for example 4.04 against 4.22, and 4.69 against 4.48, for the same input). t-med is biased for long routines, which are rarely free of interference from start to end. Where the estimators disagree, the truth is best described by cyc; the disagreement itself (a few percent) is the honest error bar of the time-based numbers.

The instruction ratio is systematically lower than the time ratio for GMP's Lucas step (for example 2.19 against 3.17 at 1024 bits), because its division code executes fewer instructions per cycle than the multiplication kernels of `mpz_powm`. For FLINT the two agree within about 3 percent.

### 5.2 Inputs

`gen_inputs.c`, fixed seeds, 28 inputs: for each size six probable primes, one for each class {1 mod 8, 5 mod 8, 3 mod 4} and each value of (5/n), and one balanced semiprime (two primes of half size with their two top bits set). Candidates are uniform in their class, screened by trial division below 2^16 and accepted when `mpz_probab_prime_p(c, 50)` > 0. They are probable primes, not certified ones (the two inputs of section 3.6 were then proved prime by `fmpz_is_prime`). The class modulo 5 was added to the design after reading section 2.3. Generation is reproducible (three inputs were regenerated and compared). The full numbers are in `library_behavior/inputs.txt`; the SHA-256 is that of the lower-case hexadecimal string without prefix or newline.

| bits | id | kind | seed | n mod 8 | n mod 5 | (5/n) | D (method A) | Q | v2(n-1) | v2(n+1) | first 16 hex digits | last 16 hex digits | SHA-256 of the hex string |
|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| 1024 | 0 | probable prime | 20261127010240 | 1 | 3 | -1 | 5 | -1 | 7 | 1 | `f7db19e44d5d00a6` | `bf80516219184d81` | `c69aa7edacb29d1ebb1906f3cadc6090e45ef86ea04a1d1263156571c3325b3f` |
| 1024 | 1 | probable prime | 20261127010241 | 1 | 1 | +1 | -7 | 2 | 4 | 1 | `a1e3698bf86e05db` | `c61887fd7a3a45f1` | `35d19fb15833ec06652edd3404108bc62d37e3f11e2368a201ca977453706fe3` |
| 1024 | 2 | probable prime | 20261127010242 | 5 | 2 | -1 | 5 | -1 | 2 | 1 | `848c7ea322e6d0bb` | `ad3be1191fb91d3d` | `f042aaa4c60809f897349aedc3ec6f842a334a0f67592f0327bf70ca2d685726` |
| 1024 | 3 | probable prime | 20261127010243 | 5 | 4 | +1 | -7 | 2 | 2 | 1 | `855b911137616e85` | `08261490f9618c35` | `16b9b9f73e5986c517dd9fa5fc78d2d27335955a40fae479e88353d5caed35cd` |
| 1024 | 4 | probable prime | 20261127010244 | 3 | 3 | -1 | 5 | -1 | 1 | 2 | `b8bfd29711933ef2` | `0c397d34df9d38cb` | `98dad52a8f1337209949c09e86f1e30df0599754eba8f7a41fb027dbbff46752` |
| 1024 | 5 | probable prime | 20261127010245 | 7 | 1 | +1 | -7 | 2 | 1 | 5 | `d44b45c76b69e3c3` | `9fd29143aaf28b9f` | `3c00a72a9b8aa59c1a69765072925f23c13d755aea503dd7393402aa83c7016c` |
| 1024 | 6 | semiprime | 20261127010246 | 3 | 1 | +1 | -7 | 2 | 1 | 2 | `b577024949d5fee0` | `bced6dbe6fe9f42b` | `315f5336dbc8acca1649ffc0d12a0cf1bf57411edf3bd3a1fafc5576c6582823` |
| 2048 | 0 | probable prime | 20261127020480 | 1 | 2 | -1 | 5 | -1 | 3 | 1 | `8504c387d83cf108` | `e0df71a650e72e29` | `aedeb002d0e7e117f5f0ea688e6b8253306754ee81ebf8b0d60cfc285a08cc88` |
| 2048 | 1 | probable prime | 20261127020481 | 1 | 4 | +1 | -11 | 3 | 3 | 1 | `f69c7d36a8010303` | `64b0f7a28d0acad9` | `1099c0aae7889f86fd52481ff4a2d7ab0d39ec4bb4c9aaca8ce6af95879031b1` |
| 2048 | 2 | probable prime | 20261127020482 | 5 | 2 | -1 | 5 | -1 | 2 | 1 | `e2f77074796b8a91` | `58555547e08eb485` | `63d705baf9e394ed3524d8413efe51abc00543ea82cf25d728f395aae5bb9b63` |
| 2048 | 3 | probable prime | 20261127020483 | 5 | 4 | +1 | -7 | 2 | 2 | 1 | `fcbff25048812581` | `6d384d11bfc4f80d` | `65071882b8cf834015a94e6f28de4acc00bdfb6aff122fcc3fd490f397e00419` |
| 2048 | 4 | probable prime | 20261127020484 | 7 | 2 | -1 | 5 | -1 | 1 | 4 | `b18573371478f9d3` | `2c7bd095c77b166f` | `8c8584ee4d3e9dbf02047d23217844b7f5a609cc02576aa35d42ae7eb15ee7b6` |
| 2048 | 5 | probable prime | 20261127020485 | 7 | 1 | +1 | 41 | -10 | 1 | 3 | `a44db59b0990313f` | `149731699a38c737` | `fd5a409376caf9af7ea0315848aaf830510dd157b3fad2036d80c92f9810fe1d` |
| 2048 | 6 | semiprime | 20261127020486 | 1 | 1 | +1 | -19 | 5 | 3 | 1 | `a4f2f3b70f725240` | `adaeace5ddeeca09` | `dbd6d43faaeeac79d754b71bc745b23755fe698da2d4fb202bf16dbda3e95062` |
| 4096 | 0 | probable prime | 20261127040960 | 1 | 2 | -1 | 5 | -1 | 4 | 1 | `9e6c36a07d4da3c6` | `a0215ea1b00beb51` | `b8fdbb0597de5f67843bea274edeeb88bf93f2adac1fe41af79dd96a40beb7b3` |
| 4096 | 1 | probable prime | 20261127040961 | 1 | 4 | +1 | -7 | 2 | 4 | 1 | `b1bc99fd42a92053` | `c3fb7daf80764ab1` | `7695652ea91da6ad2aa0109ac3887ea246960f5f164117e8f058add8f18b7d19` |
| 4096 | 2 | probable prime | 20261127040962 | 5 | 3 | -1 | 5 | -1 | 2 | 1 | `acf03cac6c14e629` | `9f9ee5a044c57a25` | `acdd532fb0dc99b821a34eaf97eae9be04528c68d908d60acc8b39e532ace45c` |
| 4096 | 3 | probable prime | 20261127040963 | 5 | 1 | +1 | -11 | 3 | 2 | 1 | `ff1ef8783cd13500` | `3ec7f2ef2a215025` | `b09c3e234a8c27daea4c9eb9e9279fd065a331bdfcd25ccb8c9fb34126bd8fca` |
| 4096 | 4 | probable prime | 20261127040964 | 7 | 2 | -1 | 5 | -1 | 1 | 3 | `b57d680d51a93f42` | `d1235f60fc2426c7` | `d96b6a2a10ab4413ebab989952889e27cf963b24dc065dba852aec3998f85320` |
| 4096 | 5 | probable prime | 20261127040965 | 7 | 1 | +1 | -7 | 2 | 1 | 3 | `8941812b06869ee4` | `433ab4ca691c6da7` | `3e0cef2038365d4aa4292ddd3935af4c6a28238d96719c89ba1715e592dd9ad9` |
| 4096 | 6 | semiprime | 20261127040966 | 5 | 4 | +1 | -15 | 4 | 2 | 1 | `b1ac9cfcbdc0d5b0` | `3d9b43ad4eafd8cd` | `5a06cdd54cdac8cfeb3d166382f8c7a84a9dc7c54c315674054ce95bfebda0c7` |
| 8192 | 0 | probable prime | 20261127081920 | 1 | 3 | -1 | 5 | -1 | 3 | 1 | `f9ec42ee2a932310` | `c61f3e3a5bbfded9` | `62695dda310c603e5c4601aa4f27f204e5845fa8d6d9aeeb7ef489eacc0a8f4b` |
| 8192 | 1 | probable prime | 20261127081921 | 1 | 1 | +1 | -7 | 2 | 3 | 1 | `fbfe9a8be7f9f901` | `d06f4490b0371769` | `1318e318112af2f5ee39a76d5395aa0c1a78c44525035e28428f1744503fa4f8` |
| 8192 | 2 | probable prime | 20261127081922 | 5 | 2 | -1 | 5 | -1 | 2 | 1 | `8e148207a78d2239` | `a56037f75e6c2a6d` | `2498d5d89018f7fc7b9d74c5f4773fd0c525a000db070ed9f94bea39dd0e6c47` |
| 8192 | 3 | probable prime | 20261127081923 | 5 | 1 | +1 | -7 | 2 | 2 | 1 | `f11347a204c4254f` | `bde85918ed6e6c9d` | `5df943b2dee1000d9f0e294775db1a4bbd287abf1e4da1d9be0254112df463d1` |
| 8192 | 4 | probable prime | 20261127081924 | 3 | 3 | -1 | 5 | -1 | 1 | 2 | `dcb8c7d33e1ca726` | `cf3dc148a1516503` | `a53dd7b573a8bdf666c4487b02bb0506f304e24d532d75bf4d95a5654b731d29` |
| 8192 | 5 | probable prime | 20261127081925 | 3 | 1 | +1 | -7 | 2 | 1 | 2 | `d3946060b091d7e5` | `21c7a8377b66cdf3` | `ce53be8c62c35b07fc51b81a24cab0306bba49ee7cb760770855554e86eb51db` |
| 8192 | 6 | semiprime | 20261127081926 | 5 | 1 | +1 | -7 | 2 | 2 | 1 | `cdc8cce3289bfaf6` | `597ee2069f670305` | `81aadcd720a7eb3fa05cf298b69c1c4697cf5a68672b1e630268176339ec6f3f` |

### 5.3 Results

Absolute numbers:

**Table 1.** Absolute thread CPU time per call, milliseconds (minimum / median)

| bits | class of n | (5/n) | samples U / other | `mpz_powm` (unit) | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 mod 8 | -1 | 404 / 101 | 0.2222 / 0.2352 | 0.8969 / 1.033 | 2.578 / 3.023 | 0.6551 / 0.7083 | 0.222 / 0.2343 |
| 1024 | 1 mod 8 | +1 | 404 / 101 | 0.2194 / 0.2458 | 1.03 / 1.152 | 2.647 / 3.076 | 0.6828 / 0.7439 | 0.2294 / 0.2448 |
| 1024 | 5 mod 8 | -1 | 404 / 101 | 0.2169 / 0.243 | 0.9001 / 1.017 | 2.55 / 3.041 | 0.6527 / 0.7285 | 0.2163 / 0.2432 |
| 1024 | 5 mod 8 | +1 | 404 / 101 | 0.219 / 0.2318 | 1.006 / 1.143 | 2.62 / 2.984 | 0.6571 / 0.7287 | 0.22 / 0.2317 |
| 1024 | 3 mod 4 | -1 | 404 / 101 | 0.2194 / 0.2319 | 0.9182 / 1.01 | 2.547 / 3.007 | 0.6513 / 0.736 | 0.2194 / 0.2312 |
| 1024 | 3 mod 4 | +1 | 404 / 101 | 0.2215 / 0.2343 | 0.9911 / 1.111 | 2.649 / 2.994 | 0.642 / 0.7197 | 0.2216 / 0.2337 |
| 1024 | semiprime |  | 404 / 101 | 0.221 / 0.2332 | 0.1909 / 0.2025 | 0.1908 / 0.2019 | 0.207 / 0.2182 | 0.221 / 0.2331 |
| 2048 | 1 mod 8 | -1 | 244 / 61 | 1.462 / 1.555 | 5.37 / 6.096 | 16.26 / 18.61 | 4.282 / 4.87 | 1.469 / 1.564 |
| 2048 | 1 mod 8 | +1 | 244 / 61 | 1.491 / 1.593 | 6.202 / 6.917 | 18.02 / 19.85 | 4.434 / 4.849 | 1.549 / 1.637 |
| 2048 | 5 mod 8 | -1 | 244 / 61 | 1.521 / 1.658 | 5.652 / 6.604 | 16.97 / 19.49 | 4.417 / 4.871 | 1.548 / 1.658 |
| 2048 | 5 mod 8 | +1 | 244 / 61 | 1.545 / 1.645 | 6.268 / 6.965 | 17.17 / 20.03 | 4.419 / 4.933 | 1.551 / 1.65 |
| 2048 | 3 mod 4 | -1 | 244 / 61 | 1.552 / 1.675 | 5.642 / 6.582 | 17.11 / 20.57 | 4.474 / 5.359 | 1.556 / 1.769 |
| 2048 | 3 mod 4 | +1 | 244 / 61 | 1.547 / 1.68 | 6.282 / 7.462 | 18.14 / 20.87 | 4.431 / 5.135 | 1.551 / 1.664 |
| 2048 | semiprime |  | 244 / 61 | 1.547 / 1.733 | 1.316 / 1.447 | 1.319 / 1.444 | 1.397 / 1.538 | 1.548 / 1.664 |
| 4096 | 1 mod 8 | -1 | 124 / 31 | 10.63 / 12.64 | 38.88 / 42.38 | 128.3 / 136.3 | 30.1 / 33.52 | 10.83 / 11.86 |
| 4096 | 1 mod 8 | +1 | 124 / 31 | 10.93 / 12.27 | 39.76 / 45.85 | 124.7 / 139.7 | 29.16 / 33.4 | 11.01 / 12.35 |
| 4096 | 5 mod 8 | -1 | 124 / 31 | 10.5 / 11.93 | 38.85 / 42.77 | 121.7 / 132.9 | 28.48 / 32.42 | 10.87 / 12 |
| 4096 | 5 mod 8 | +1 | 124 / 31 | 10.67 / 11.77 | 39.9 / 44.17 | 127.1 / 137.2 | 28.76 / 31.91 | 10.71 / 12.12 |
| 4096 | 3 mod 4 | -1 | 124 / 31 | 10.46 / 12.03 | 38.67 / 41.49 | 120.6 / 133.2 | 30.16 / 33.88 | 10.65 / 11.91 |
| 4096 | 3 mod 4 | +1 | 124 / 31 | 10.77 / 12.96 | 41.05 / 46.04 | 125.7 / 137.4 | 29.85 / 33.5 | 10.95 / 11.99 |
| 4096 | semiprime |  | 124 / 31 | 10.92 / 12.63 | 10.05 / 11.54 | 10.14 / 11.49 | 9.797 / 11.08 | 11.23 / 12.66 |
| 8192 | 1 mod 8 | -1 | 60 / 15 | 74.21 / 80.96 | 237.6 / 255.2 | 797.2 / 830.1 | 196.3 / 208 | 77.29 / 81.05 |
| 8192 | 1 mod 8 | +1 | 60 / 15 | 72.61 / 82.85 | 260.9 / 270.7 | 808.8 / 834.2 | 189.4 / 201.6 | 76.18 / 81.92 |
| 8192 | 5 mod 8 | -1 | 60 / 15 | 75.48 / 82.98 | 233.9 / 257 | 799.6 / 832.1 | 196.2 / 213.5 | 78.58 / 85.47 |
| 8192 | 5 mod 8 | +1 | 60 / 15 | 72.78 / 83.4 | 260.7 / 277.9 | 811.3 / 854 | 192.8 / 206 | 79.53 / 86.5 |
| 8192 | 3 mod 4 | -1 | 60 / 15 | 73.4 / 81.34 | 237.9 / 249.3 | 777.1 / 813.8 | 192.4 / 206 | 76.72 / 82.85 |
| 8192 | 3 mod 4 | +1 | 60 / 15 | 74.71 / 83.02 | 267.9 / 284.4 | 833 / 858.6 | 192.5 / 208.7 | 74.53 / 83.79 |
| 8192 | semiprime |  | 60 / 15 | 73.64 / 80.2 | 64.99 / 71.49 | 65.93 / 69.41 | 65.62 / 71.27 | 73.61 / 81.24 |

The same in units:

**Table 2.** The same routines in units of one `mpz_powm` (four estimators: t-min / t-med / cyc / ins)

| bits | class of n | (5/n) | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` |
|---:|---|---:|---:|---:|---:|---:|
| 1024 | 1 mod 8 | -1 | 4.04 / 4.39 / **4.03** / 3.02 | 11.60 / 12.85 / **11.07** / 10.02 | 2.95 / 3.01 / **2.88** / 2.83 | 1.00 / 1.00 / **1.00** / 1.00 |
| 1024 | 1 mod 8 | +1 | 4.69 / 4.69 / **4.48** / 3.50 | 12.06 / 12.52 / **11.52** / 10.50 | 3.11 / 3.03 / **2.97** / 2.85 | 1.05 / 1.00 / **1.00** / 1.00 |
| 1024 | 5 mod 8 | -1 | 4.15 / 4.18 / **4.13** / 3.05 | 11.75 / 12.51 / **11.21** / 10.06 | 3.01 / 3.00 / **2.97** / 2.88 | 1.00 / 1.00 / **1.00** / 1.00 |
| 1024 | 5 mod 8 | +1 | 4.59 / 4.93 / **4.49** / 3.49 | 11.96 / 12.87 / **11.52** / 10.50 | 3.00 / 3.14 / **2.96** / 2.85 | 1.00 / 1.00 / **1.00** / 1.00 |
| 1024 | 3 mod 4 | -1 | 4.18 / 4.36 / **4.10** / 3.04 | 11.61 / 12.97 / **11.22** / 10.05 | 2.97 / 3.17 / **2.96** / 2.86 | 1.00 / 1.00 / **1.00** / 1.00 |
| 1024 | 3 mod 4 | +1 | 4.47 / 4.74 / **4.47** / 3.49 | 11.96 / 12.78 / **11.52** / 10.49 | 2.90 / 3.07 / **2.90** / 2.83 | 1.00 / 1.00 / **1.00** / 1.00 |
| 1024 | semiprime |  | 0.86 / 0.87 / **0.86** / 0.84 | 0.86 / 0.87 / **0.86** / 0.84 | 0.94 / 0.94 / **0.93** / 0.88 | 1.00 / 1.00 / **1.00** / 1.00 |
| 2048 | 1 mod 8 | -1 | 3.67 / 3.92 / **3.65** / 2.82 | 11.12 / 11.96 / **10.77** / 9.82 | 2.93 / 3.13 / **2.87** / 2.92 | 1.00 / 1.01 / **1.01** / 1.00 |
| 2048 | 1 mod 8 | +1 | 4.16 / 4.34 / **4.06** / 3.16 | 12.08 / 12.46 / **11.38** / 10.16 | 2.97 / 3.04 / **2.86** / 2.90 | 1.04 / 1.03 / **1.00** / 1.00 |
| 2048 | 5 mod 8 | -1 | 3.72 / 3.98 / **3.66** / 2.82 | 11.16 / 11.76 / **10.89** / 9.82 | 2.90 / 2.94 / **2.85** / 2.92 | 1.02 / 1.00 / **1.00** / 1.00 |
| 2048 | 5 mod 8 | +1 | 4.06 / 4.23 / **4.05** / 3.16 | 11.11 / 12.17 / **11.10** / 10.17 | 2.86 / 3.00 / **2.86** / 2.91 | 1.00 / 1.00 / **1.00** / 1.00 |
| 2048 | 3 mod 4 | -1 | 3.64 / 3.93 / **3.64** / 2.80 | 11.02 / 12.28 / **10.78** / 9.81 | 2.88 / 3.20 / **2.86** / 2.91 | 1.00 / 1.06 / **1.00** / 1.00 |
| 2048 | 3 mod 4 | +1 | 4.06 / 4.44 / **4.06** / 3.16 | 11.72 / 12.42 / **11.13** / 10.17 | 2.86 / 3.06 / **2.86** / 2.90 | 1.00 / 0.99 / **1.00** / 1.00 |
| 2048 | semiprime |  | 0.85 / 0.83 / **0.85** / 0.85 | 0.85 / 0.83 / **0.85** / 0.85 | 0.90 / 0.89 / **0.90** / 0.87 | 1.00 / 0.96 / **1.00** / 1.00 |
| 4096 | 1 mod 8 | -1 | 3.66 / 3.35 / **3.47** / 2.80 | 12.07 / 10.78 / **11.34** / 9.80 | 2.83 / 2.65 / **2.73** / 2.64 | 1.02 / 0.94 / **1.00** / 1.00 |
| 4096 | 1 mod 8 | +1 | 3.64 / 3.74 / **3.63** / 3.09 | 11.40 / 11.39 / **11.24** / 10.09 | 2.67 / 2.72 / **2.66** / 2.64 | 1.01 / 1.01 / **1.01** / 1.00 |
| 4096 | 5 mod 8 | -1 | 3.70 / 3.59 / **3.53** / 2.79 | 11.59 / 11.15 / **11.09** / 9.79 | 2.71 / 2.72 / **2.63** / 2.63 | 1.04 / 1.01 / **1.00** / 1.00 |
| 4096 | 5 mod 8 | +1 | 3.74 / 3.75 / **3.66** / 3.09 | 11.92 / 11.65 / **11.41** / 10.09 | 2.70 / 2.71 / **2.66** / 2.63 | 1.00 / 1.03 / **1.00** / 1.00 |
| 4096 | 3 mod 4 | -1 | 3.70 / 3.45 / **3.52** / 2.79 | 11.53 / 11.07 / **11.05** / 9.79 | 2.88 / 2.82 / **2.74** / 2.63 | 1.02 / 0.99 / **1.00** / 1.00 |
| 4096 | 3 mod 4 | +1 | 3.81 / 3.55 / **3.68** / 3.08 | 11.68 / 10.61 / **11.30** / 10.08 | 2.77 / 2.59 / **2.62** / 2.63 | 1.02 / 0.92 / **1.00** / 1.00 |
| 4096 | semiprime |  | 0.92 / 0.91 / **0.92** / 0.86 | 0.93 / 0.91 / **0.92** / 0.86 | 0.90 / 0.88 / **0.89** / 0.87 | 1.03 / 1.00 / **1.00** / 1.00 |
| 8192 | 1 mod 8 | -1 | 3.20 / 3.15 / **3.17** / 2.90 | 10.74 / 10.25 / **10.49** / 9.90 | 2.64 / 2.57 / **2.58** / 2.58 | 1.04 / 1.00 / **1.03** / 1.00 |
| 8192 | 1 mod 8 | +1 | 3.59 / 3.27 / **3.48** / 3.18 | 11.14 / 10.07 / **10.73** / 10.18 | 2.61 / 2.43 / **2.55** / 2.58 | 1.05 / 0.99 / **1.02** / 1.00 |
| 8192 | 5 mod 8 | -1 | 3.10 / 3.10 / **3.12** / 2.91 | 10.59 / 10.03 / **10.43** / 9.91 | 2.60 / 2.57 / **2.54** / 2.59 | 1.04 / 1.03 / **1.03** / 1.00 |
| 8192 | 5 mod 8 | +1 | 3.58 / 3.33 / **3.50** / 3.18 | 11.15 / 10.24 / **10.87** / 10.18 | 2.65 / 2.47 / **2.57** / 2.58 | 1.09 / 1.04 / **1.06** / 1.00 |
| 8192 | 3 mod 4 | -1 | 3.24 / 3.06 / **3.16** / 2.89 | 10.59 / 10.00 / **10.44** / 9.89 | 2.62 / 2.53 / **2.58** / 2.58 | 1.05 / 1.02 / **1.04** / 1.00 |
| 8192 | 3 mod 4 | +1 | 3.59 / 3.43 / **3.55** / 3.19 | 11.15 / 10.34 / **11.02** / 10.19 | 2.58 / 2.51 / **2.59** / 2.58 | 1.00 / 1.01 / **1.02** / 1.00 |
| 8192 | semiprime |  | 0.88 / 0.89 / **0.87** / 0.87 | 0.90 / 0.87 / **0.88** / 0.87 | 0.89 / 0.89 / **0.88** / 0.88 | 1.00 / 1.01 / **1.00** / 1.00 |

Components (internal symbols `__gmpz_millerrabin` and `__gmpz_stronglucas` of libgmp are exported by the shared library and were called directly; this is documented in `bench.c`). "Strong test, wide base" is one round of the `mr7` baseline: `mpz_powm` with the wide base and exponent d, then the squarings:

**Table 3.** Components, in units of one `mpz_powm` (estimator cyc; in parentheses ins)

| bits | class of n | (5/n) | `mpz_powm`, base 2 | `mpz_powm`, 64-bit base | strong test, wide base | `__gmpz_millerrabin(n,24)` | `__gmpz_stronglucas` | `fmpz_is_strong_probabprime(n,2)` | `fmpz_is_probabprime_lucas` | `fmpz_is_probabprime_BPSW` | `flint_mpn_factor_trial` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 mod 8 | -1 | 0.849 (0.829) | 0.995 (0.999) | 1.001 (0.998) | 4.010 (3.010) | 3.168 (2.187) | 0.839 (0.824) | 1.957 (1.966) | 2.809 (2.791) | 0.076 (0.045) |
| 1024 | 1 mod 8 | +1 | 0.860 (0.834) | 0.997 (0.999) | 1.000 (0.999) | 4.475 (3.490) | 3.591 (2.655) | 0.865 (0.834) | 2.019 (1.974) | 2.894 (2.809) | 0.077 (0.045) |
| 1024 | 5 mod 8 | -1 | 0.868 (0.838) | 1.001 (0.999) | 1.000 (1.000) | 4.113 (3.047) | 3.243 (2.210) | 0.872 (0.838) | 2.006 (1.992) | 2.887 (2.830) | 0.078 (0.045) |
| 1024 | 5 mod 8 | +1 | 0.859 (0.834) | 1.002 (1.000) | 1.003 (0.999) | 4.488 (3.485) | 3.613 (2.650) | 0.866 (0.834) | 2.001 (1.974) | 2.866 (2.809) | 0.077 (0.045) |
| 1024 | 3 mod 4 | -1 | 0.858 (0.834) | 1.004 (1.000) | 0.996 (1.000) | 4.080 (3.038) | 3.215 (2.203) | 0.860 (0.834) | 2.015 (1.981) | 2.891 (2.817) | 0.077 (0.045) |
| 1024 | 3 mod 4 | +1 | 0.852 (0.829) | 0.997 (0.999) | 1.000 (1.000) | 4.463 (3.483) | 3.595 (2.653) | 0.853 (0.829) | 1.970 (1.956) | 2.828 (2.785) | 0.076 (0.045) |
| 1024 | semiprime |  | 0.854 (0.830) | 0.994 (0.999) | 1.001 (1.000) | 0.855 (0.831) | 3.600 (2.654) | 0.856 (0.831) | 1.995 (1.962) | 0.856 (0.831) | 0.076 (0.045) |
| 2048 | 1 mod 8 | -1 | 0.854 (0.847) | 1.004 (1.000) | 1.002 (0.999) | 3.666 (2.815) | 2.793 (1.967) | 0.852 (0.847) | 1.957 (2.055) | 2.811 (2.902) | 0.057 (0.021) |
| 2048 | 1 mod 8 | +1 | 0.848 (0.842) | 1.001 (1.000) | 0.999 (1.001) | 4.048 (3.155) | 3.187 (2.313) | 0.846 (0.842) | 1.938 (2.038) | 2.804 (2.879) | 0.056 (0.021) |
| 2048 | 5 mod 8 | -1 | 0.853 (0.847) | 0.999 (0.999) | 1.000 (1.000) | 3.658 (2.815) | 2.792 (1.968) | 0.851 (0.847) | 1.943 (2.049) | 2.802 (2.895) | 0.056 (0.021) |
| 2048 | 5 mod 8 | +1 | 0.850 (0.845) | 0.996 (1.000) | 1.001 (1.000) | 4.044 (3.160) | 3.180 (2.314) | 0.849 (0.845) | 1.942 (2.045) | 2.817 (2.890) | 0.056 (0.021) |
| 2048 | 3 mod 4 | -1 | 0.847 (0.843) | 1.000 (1.000) | 1.002 (1.000) | 3.632 (2.802) | 2.766 (1.958) | 0.847 (0.843) | 1.943 (2.044) | 2.803 (2.888) | 0.056 (0.021) |
| 2048 | 3 mod 4 | +1 | 0.851 (0.843) | 1.002 (1.000) | 1.001 (1.000) | 4.047 (3.158) | 3.192 (2.314) | 0.850 (0.843) | 1.944 (2.037) | 2.804 (2.881) | 0.056 (0.021) |
| 2048 | semiprime |  | 0.849 (0.846) | 0.991 (0.999) | 1.002 (0.999) | 0.845 (0.846) | 3.197 (2.322) | 0.849 (0.847) | 1.955 (2.057) | 0.850 (0.846) | 0.056 (0.021) |
| 4096 | 1 mod 8 | -1 | 0.874 (0.862) | 1.000 (0.999) | 1.003 (1.000) | 3.315 (2.795) | 2.426 (1.934) | 0.876 (0.861) | 1.757 (1.763) | 2.643 (2.623) | 0.018 (0.013) |
| 4096 | 1 mod 8 | +1 | 0.876 (0.861) | 1.002 (1.000) | 1.002 (1.000) | 3.635 (3.085) | 2.701 (2.224) | 0.875 (0.862) | 1.736 (1.761) | 2.604 (2.622) | 0.017 (0.013) |
| 4096 | 5 mod 8 | -1 | 0.872 (0.860) | 1.003 (1.000) | 1.003 (1.000) | 3.290 (2.787) | 2.369 (1.926) | 0.875 (0.860) | 1.748 (1.756) | 2.610 (2.616) | 0.018 (0.013) |
| 4096 | 5 mod 8 | +1 | 0.871 (0.861) | 1.001 (1.000) | 1.000 (1.000) | 3.694 (3.091) | 2.733 (2.230) | 0.874 (0.861) | 1.742 (1.758) | 2.631 (2.619) | 0.017 (0.013) |
| 4096 | 3 mod 4 | -1 | 0.876 (0.859) | 1.000 (1.000) | 1.002 (1.000) | 3.350 (2.790) | 2.378 (1.930) | 0.872 (0.859) | 1.739 (1.759) | 2.639 (2.617) | 0.017 (0.013) |
| 4096 | 3 mod 4 | +1 | 0.872 (0.859) | 1.001 (1.000) | 1.001 (0.999) | 3.630 (3.079) | 2.717 (2.220) | 0.873 (0.859) | 1.726 (1.754) | 2.625 (2.613) | 0.017 (0.013) |
| 4096 | semiprime |  | 0.873 (0.860) | 1.001 (1.000) | 1.002 (1.000) | 0.912 (0.860) | 2.715 (2.230) | 0.873 (0.860) | 1.746 (1.762) | 0.875 (0.861) | 0.017 (0.013) |
| 8192 | 1 mod 8 | -1 | 0.892 (0.875) | 1.000 (1.000) | 1.013 (1.000) | 3.171 (2.902) | 2.270 (2.027) | 0.890 (0.874) | 1.642 (1.703) | 2.559 (2.578) | 0.008 (0.007) |
| 8192 | 1 mod 8 | +1 | 0.882 (0.875) | 1.005 (1.000) | 1.004 (1.000) | 3.475 (3.179) | 2.545 (2.304) | 0.871 (0.875) | 1.640 (1.700) | 2.551 (2.574) | 0.008 (0.007) |
| 8192 | 5 mod 8 | -1 | 0.857 (0.875) | 1.018 (1.000) | 1.019 (1.000) | 3.169 (2.905) | 2.256 (2.031) | 0.863 (0.874) | 1.612 (1.705) | 2.569 (2.579) | 0.008 (0.007) |
| 8192 | 5 mod 8 | +1 | 0.886 (0.875) | 1.030 (1.000) | 1.023 (1.000) | 3.472 (3.182) | 2.604 (2.307) | 0.878 (0.875) | 1.614 (1.702) | 2.611 (2.577) | 0.008 (0.007) |
| 8192 | 3 mod 4 | -1 | 0.894 (0.874) | 1.022 (1.000) | 1.027 (1.000) | 3.218 (2.890) | 2.240 (2.016) | 0.883 (0.874) | 1.649 (1.698) | 2.605 (2.572) | 0.008 (0.007) |
| 8192 | 3 mod 4 | +1 | 0.913 (0.874) | 1.007 (1.000) | 1.008 (1.000) | 3.549 (3.190) | 2.610 (2.316) | 0.880 (0.874) | 1.610 (1.701) | 2.587 (2.575) | 0.008 (0.007) |
| 8192 | semiprime |  | 0.856 (0.874) | 0.994 (1.000) | 1.000 (1.000) | 0.884 (0.873) | 2.503 (2.306) | 0.888 (0.873) | 1.626 (1.701) | 0.883 (0.873) | 0.008 (0.007) |

Summary (range over the three primes of each group):

**Table 4.** Summary per size: range over the primes of each group (estimator cyc; in brackets t-min)

| bits | `mpz_probab_prime_p(n,24)`, (5/n) = -1 | `mpz_probab_prime_p(n,24)`, (5/n) = +1 | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` | `mpz_powm`, base 2 |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 4.03-4.13 [4.04-4.18] | 4.47-4.49 [4.47-4.69] | 11.07-11.52 [11.60-12.06] | 2.88-2.97 [2.90-3.11] | 1.00-1.00 [1.00-1.05] | 0.85-0.87 [0.85-0.91] |
| 2048 | 3.64-3.66 [3.64-3.72] | 4.05-4.06 [4.06-4.16] | 10.77-11.38 [11.02-12.08] | 2.85-2.87 [2.86-2.97] | 1.00-1.01 [1.00-1.04] | 0.85-0.85 [0.85-0.88] |
| 4096 | 3.47-3.53 [3.66-3.70] | 3.63-3.68 [3.64-3.81] | 11.05-11.41 [11.40-12.07] | 2.62-2.74 [2.67-2.88] | 1.00-1.01 [1.00-1.04] | 0.87-0.88 [0.88-0.90] |
| 8192 | 3.12-3.17 [3.10-3.24] | 3.48-3.55 [3.58-3.59] | 10.43-11.02 [10.59-11.15] | 2.54-2.59 [2.58-2.65] | 1.02-1.06 [1.00-1.09] | 0.86-0.91 [0.84-0.91] |

The decomposition is exact in instructions, which are additive (gmp24, gmp31 = `mpz_probab_prime_p(n,24)`, `(n,31)`; flint = `fmpz_is_probabprime`; sprp(2) = `fmpz_is_strong_probabprime(n,2)`; trial = `flint_mpn_factor_trial`; Lucas = `fmpz_is_probabprime_lucas`):

**Table 6.** Consistency of the decomposition (estimator ins, which is additive)

| bits | class of n | (5/n) | gmp24 | base-2 powm + strong Lucas | gmp31 - gmp24 | 7 x strong test, wide base | flint | trial + sprp(2) + Lucas |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 1 mod 8 | -1 | 3.018 | 3.016 | 7.002 | 6.988 | 2.835 | 2.835 |
| 1024 | 1 mod 8 | +1 | 3.496 | 3.489 | 7.005 | 6.990 | 2.854 | 2.853 |
| 1024 | 5 mod 8 | -1 | 3.054 | 3.047 | 7.010 | 6.999 | 2.876 | 2.875 |
| 1024 | 5 mod 8 | +1 | 3.492 | 3.484 | 7.003 | 6.994 | 2.854 | 2.853 |
| 1024 | 3 mod 4 | -1 | 3.044 | 3.037 | 7.011 | 6.999 | 2.861 | 2.860 |
| 1024 | 3 mod 4 | +1 | 3.489 | 3.482 | 7.004 | 7.001 | 2.830 | 2.830 |
| 2048 | 1 mod 8 | -1 | 2.817 | 2.814 | 7.003 | 6.996 | 2.924 | 2.923 |
| 2048 | 1 mod 8 | +1 | 3.157 | 3.155 | 7.005 | 7.004 | 2.900 | 2.901 |
| 2048 | 5 mod 8 | -1 | 2.818 | 2.815 | 7.002 | 6.997 | 2.917 | 2.917 |
| 2048 | 5 mod 8 | +1 | 3.163 | 3.159 | 7.003 | 7.001 | 2.911 | 2.912 |
| 2048 | 3 mod 4 | -1 | 2.805 | 2.801 | 7.005 | 6.998 | 2.910 | 2.909 |
| 2048 | 3 mod 4 | +1 | 3.161 | 3.157 | 7.007 | 7.001 | 2.901 | 2.901 |
| 4096 | 1 mod 8 | -1 | 2.797 | 2.796 | 7.001 | 6.999 | 2.637 | 2.637 |
| 4096 | 1 mod 8 | +1 | 3.087 | 3.085 | 7.000 | 6.999 | 2.636 | 2.636 |
| 4096 | 5 mod 8 | -1 | 2.788 | 2.786 | 7.002 | 6.998 | 2.629 | 2.629 |
| 4096 | 5 mod 8 | +1 | 3.092 | 3.091 | 7.001 | 7.000 | 2.633 | 2.633 |
| 4096 | 3 mod 4 | -1 | 2.791 | 2.790 | 7.003 | 7.002 | 2.632 | 2.631 |
| 4096 | 3 mod 4 | +1 | 3.080 | 3.079 | 6.999 | 6.996 | 2.627 | 2.626 |
| 8192 | 1 mod 8 | -1 | 2.902 | 2.902 | 7.001 | 7.000 | 2.585 | 2.584 |
| 8192 | 1 mod 8 | +1 | 3.179 | 3.178 | 6.999 | 7.000 | 2.582 | 2.581 |
| 8192 | 5 mod 8 | -1 | 2.906 | 2.905 | 7.000 | 6.998 | 2.586 | 2.587 |
| 8192 | 5 mod 8 | +1 | 3.183 | 3.182 | 7.001 | 6.999 | 2.584 | 2.584 |
| 8192 | 3 mod 4 | -1 | 2.891 | 2.890 | 6.999 | 7.000 | 2.579 | 2.579 |
| 8192 | 3 mod 4 | +1 | 3.190 | 3.190 | 6.999 | 6.998 | 2.582 | 2.582 |

So: `mpz_probab_prime_p(n,24)` = base-2 exponentiation + strong Lucas step (trial division invisible); `(n,31)` adds seven generic exponentiations; `fmpz_is_probabprime` = trial division + base-2 exponentiation + Lucas chain.

### 5.4 Does the cost of Baillie-PSW depend on the residue class of n?

Second experiment, `class_scan.c`: fresh primes (20 per cell at 1024 bits, 12 at 2048, 6 at 4096; other seeds than section 5.2), each measured 7, 5, 5 times interleaved. Columns: powm2 = `mpz_powm` with base 2, gmp24 = `mpz_probab_prime_p(n,24)`, gmpLuc = `__gmpz_stronglucas`, flint = `fmpz_is_probabprime`, flLuc = `fmpz_is_probabprime_lucas`, all divided by the unit of the same prime. Estimator cyc, mean and sample standard deviation over the primes of a cell, 1024 bits:

| cell | primes | powm2 | gmp24 | gmpLuc | flint | flLuc |
|---|---:|---:|---:|---:|---:|---:|
| 1 mod 8, (5/n)=-1 | 20 | 0.855 ± 0.007 | 4.073 ± 0.026 | 3.197 ± 0.020 | 2.941 ± 0.034 | 1.991 ± 0.030 |
| 1 mod 8, (5/n)=+1 | 20 | 0.855 ± 0.007 | 4.497 ± 0.024 | 3.618 ± 0.021 | 2.932 ± 0.026 | 1.988 ± 0.022 |
| 5 mod 8, (5/n)=-1 | 20 | 0.855 ± 0.007 | 4.078 ± 0.027 | 3.201 ± 0.019 | 2.948 ± 0.044 | 1.991 ± 0.032 |
| 5 mod 8, (5/n)=+1 | 20 | 0.855 ± 0.005 | 4.482 ± 0.024 | 3.604 ± 0.018 | 2.944 ± 0.033 | 1.993 ± 0.022 |
| 3 mod 4, (5/n)=-1 | 20 | 0.854 ± 0.004 | 4.071 ± 0.025 | 3.192 ± 0.019 | 2.941 ± 0.024 | 1.997 ± 0.024 |
| 3 mod 4, (5/n)=+1 | 20 | 0.854 ± 0.006 | 4.497 ± 0.032 | 3.621 ± 0.030 | 2.934 ± 0.037 | 1.990 ± 0.026 |

Instructions, 1024 bits:

| cell | primes | powm2 | gmp24 | gmpLuc | flint | flLuc |
|---|---:|---:|---:|---:|---:|---:|
| 1 mod 8, (5/n)=-1 | 20 | 0.833 ± 0.002 | 3.028 ± 0.008 | 2.192 ± 0.006 | 2.846 ± 0.010 | 1.972 ± 0.007 |
| 1 mod 8, (5/n)=+1 | 20 | 0.833 ± 0.002 | 3.494 ± 0.009 | 2.659 ± 0.009 | 2.839 ± 0.010 | 1.964 ± 0.008 |
| 5 mod 8, (5/n)=-1 | 20 | 0.833 ± 0.003 | 3.031 ± 0.011 | 2.193 ± 0.008 | 2.848 ± 0.014 | 1.972 ± 0.010 |
| 5 mod 8, (5/n)=+1 | 20 | 0.833 ± 0.002 | 3.492 ± 0.010 | 2.655 ± 0.009 | 2.841 ± 0.010 | 1.966 ± 0.008 |
| 3 mod 4, (5/n)=-1 | 20 | 0.832 ± 0.002 | 3.025 ± 0.007 | 2.189 ± 0.005 | 2.848 ± 0.008 | 1.973 ± 0.006 |
| 3 mod 4, (5/n)=+1 | 20 | 0.833 ± 0.003 | 3.495 ± 0.015 | 2.659 ± 0.015 | 2.840 ± 0.009 | 1.965 ± 0.007 |

By discriminant, and by 2-adic valuations (instructions, 1024 bits):

| D | primes | gmp24 | gmpLuc | flint | flLuc |
|---:|---:|---:|---:|---:|---:|
| 5 | 60 | 3.028 ± 0.009 | 2.191 ± 0.007 | 2.847 ± 0.010 | 1.972 ± 0.008 |
| -7 | 33 | 3.490 ± 0.010 | 2.654 ± 0.008 | 2.841 ± 0.010 | 1.965 ± 0.008 |
| -11 | 11 | 3.500 ± 0.006 | 2.664 ± 0.006 | 2.839 ± 0.006 | 1.964 ± 0.004 |
| 13 | 6 | 3.484 ± 0.005 | 2.648 ± 0.005 | 2.835 ± 0.015 | 1.961 ± 0.012 |
| -15 | 4 | 3.509 ± 0.004 | 2.672 ± 0.003 | 2.844 ± 0.008 | 1.969 ± 0.007 |
| 17 | 4 | 3.493 ± 0.007 | 2.658 ± 0.006 | 2.837 ± 0.013 | 1.964 ± 0.011 |
| -23 | 2 | 3.525 ± 0.006 | 2.689 ± 0.005 | 2.845 ± 0.003 | 1.970 ± 0.002 |

| v2(n-1) | v2(n+1) | primes | gmp24 | flint |
|---:|---:|---:|---:|---:|
| 1 | 2 | 5 | 3.025 ± 0.006 | 2.846 ± 0.005 |
| 1 | 3 | 11 | 3.026 ± 0.008 | 2.848 ± 0.009 |
| 1 | >=4 | 4 | 3.021 ± 0.006 | 2.849 ± 0.007 |
| 2 | 1 | 20 | 3.031 ± 0.011 | 2.848 ± 0.014 |
| 3 | 1 | 11 | 3.025 ± 0.007 | 2.845 ± 0.011 |
| >=4 | 1 | 9 | 3.030 ± 0.008 | 2.847 ± 0.008 |

2048 bits (cyc):

| cell | primes | powm2 | gmp24 | gmpLuc | flint | flLuc |
|---|---:|---:|---:|---:|---:|---:|
| 1 mod 8, (5/n)=-1 | 12 | 0.846 ± 0.005 | 3.729 ± 0.119 | 2.780 ± 0.015 | 2.853 ± 0.017 | 1.940 ± 0.008 |
| 1 mod 8, (5/n)=+1 | 12 | 0.848 ± 0.003 | 4.061 ± 0.058 | 3.176 ± 0.050 | 2.920 ± 0.212 | 1.997 ± 0.161 |
| 5 mod 8, (5/n)=-1 | 12 | 0.848 ± 0.004 | 3.654 ± 0.046 | 2.782 ± 0.018 | 2.879 ± 0.059 | 1.944 ± 0.012 |
| 5 mod 8, (5/n)=+1 | 12 | 0.846 ± 0.004 | 4.036 ± 0.028 | 3.184 ± 0.062 | 2.868 ± 0.024 | 1.948 ± 0.021 |
| 3 mod 4, (5/n)=-1 | 12 | 0.846 ± 0.004 | 3.642 ± 0.025 | 2.793 ± 0.031 | 2.877 ± 0.039 | 1.946 ± 0.020 |
| 3 mod 4, (5/n)=+1 | 12 | 0.847 ± 0.006 | 4.022 ± 0.022 | 3.165 ± 0.021 | 2.870 ± 0.046 | 1.935 ± 0.013 |

4096 bits (cyc; six primes per cell and five repetitions, so the scatter is that of the measurement):

| cell | primes | powm2 | gmp24 | gmpLuc | flint | flLuc |
|---|---:|---:|---:|---:|---:|---:|
| 1 mod 8, (5/n)=-1 | 6 | 0.882 ± 0.013 | 3.534 ± 0.051 | 2.389 ± 0.032 | 2.670 ± 0.045 | 1.764 ± 0.044 |
| 1 mod 8, (5/n)=+1 | 6 | 0.868 ± 0.039 | 3.699 ± 0.186 | 2.739 ± 0.086 | 2.680 ± 0.135 | 1.758 ± 0.106 |
| 5 mod 8, (5/n)=-1 | 6 | 0.868 ± 0.018 | 3.474 ± 0.074 | 2.389 ± 0.042 | 2.631 ± 0.044 | 1.743 ± 0.067 |
| 5 mod 8, (5/n)=+1 | 6 | 0.876 ± 0.016 | 3.810 ± 0.068 | 2.747 ± 0.038 | 2.686 ± 0.059 | 1.796 ± 0.056 |
| 3 mod 4, (5/n)=-1 | 6 | 0.877 ± 0.032 | 3.425 ± 0.125 | 2.345 ± 0.080 | 2.686 ± 0.082 | 1.747 ± 0.069 |
| 3 mod 4, (5/n)=+1 | 6 | 0.877 ± 0.014 | 3.804 ± 0.107 | 2.744 ± 0.056 | 2.693 ± 0.088 | 1.744 ± 0.021 |

Answer.

- **Class modulo 8: no.** For fixed (5/n) the three classes give the same cost: at 1024 bits the cell means of `mpz_probab_prime_p(n,24)` are 4.071, 4.073, 4.078 for (5/n) = -1 and 4.482, 4.497, 4.497 for (5/n) = +1, with a standard error of about 0.006 each; for `fmpz_is_probabprime` 2.932 to 2.948 with a standard error of about 0.01. In instructions, for fixed (5/n), the cell means agree within 0.006 units for GMP and 0.002 for FLINT, and grouping by the valuations of n - 1 and n + 1 shows no trend. The reason is visible in the code: the class modulo 8 only decides how many of the last steps of the base-2 chain and of the Lucas chain are done as plain squarings, and the main loop is shorter by the same number of steps.
- **Jacobi symbol (5/n): yes for GMP, no for FLINT.** GMP takes the Fibonacci path when (5/n) = -1 and the general path otherwise; the general path costs 0.42 units more at 1024 bits (4.07 against 4.49, 10 percent), 0.40 at 2048 bits (3.65 against 4.05), 0.1 to 0.3 at 4096 bits (where the measurement is less sharp), 0.36 at 8192 bits (3.15 against 3.51, Table 4). In instructions the difference is 0.47, 0.35, 0.29, 0.28 units. Among the primes with (5/n) = +1 the particular D changes the instruction count by about 1 percent at most. FLINT uses one code path for every D; its instruction count differs by 0.3 percent between the two groups and its time not measurably.

For the project this means: the branch of our algorithm (Phi8, Phi4, S7) does not change the cost of the baselines, but a benchmark against GMP must either balance the inputs over n mod 5 or report both groups.

### 5.5 Balanced semiprimes

**Table 5.** Balanced semiprimes, in units of one `mpz_powm` (t-min / t-med / cyc / ins)

| bits | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` | `mpz_powm`, base 2 | `flint_mpn_factor_trial` |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 0.864 / 0.869 / 0.865 / 0.837 | 0.863 / 0.866 / 0.864 / 0.837 | 0.936 / 0.936 / 0.934 / 0.875 | 1.000 / 1.000 / 0.998 / 1.000 | 0.855 / 0.855 / 0.854 / 0.830 | 0.076 / 0.079 / 0.076 / 0.045 |
| 2048 | 0.851 / 0.835 / 0.852 / 0.849 | 0.852 / 0.833 / 0.853 / 0.849 | 0.903 / 0.888 / 0.903 / 0.867 | 1.001 / 0.960 / 1.002 / 1.000 | 0.848 / 0.815 / 0.849 / 0.846 | 0.056 / 0.053 / 0.056 / 0.021 |
| 4096 | 0.920 / 0.914 / 0.920 / 0.861 | 0.929 / 0.910 / 0.922 / 0.861 | 0.897 / 0.877 / 0.891 / 0.874 | 1.028 / 1.002 / 1.000 / 1.000 | 0.872 / 0.853 / 0.873 / 0.860 | 0.017 / 0.016 / 0.017 / 0.013 |
| 8192 | 0.883 / 0.891 / 0.873 / 0.874 | 0.895 / 0.866 / 0.879 / 0.874 | 0.891 / 0.889 / 0.879 / 0.881 | 1.000 / 1.013 / 0.998 / 1.000 | 0.857 / 0.877 / 0.856 / 0.874 | 0.007 / 0.007 / 0.008 / 0.007 |

All three routines return after the base-2 strong test. `fmpz_is_probabprime` is slightly dearer at small sizes because of its larger trial division. At 4096 bits `mpz_probab_prime_p` shows 0.92 where the bare base-2 `mpz_powm` shows 0.87, with identical instruction counts: this is the placement effect of section 5.6, not extra work.

### 5.6 A caveat that affects every number at 4096 bits and above: stack placement

GMP takes most temporaries from the stack (`alloca`). I observed that the cycle count of one and the same call depends on the position of the stack at the call. Probe `probe_align.c`: the same four calls are made behind a dummy `alloca` of 0, 32, 64, ... bytes (steps of 64 at 8192 bits), each padding visited several times in shuffled order, and the minimum cycles per padding are compared (instruction counts are independent of the padding, as they must be).

| bits, input | paddings x visits | U: highest/lowest of the per-padding minima | `mpz_probab_prime_p(n,24)`/U, lowest/lowest | same, median/median | `fmpz_is_probabprime`/U, lowest/lowest | same, median/median |
|---|---:|---:|---:|---:|---:|---:|
| 1024, id 0 | 40 x 9 | 1.012 | 4.04 | 4.03 | 2.89 | 2.89 |
| 1024, id 1 | 40 x 9 | 1.012 | 4.48 | 4.45 | 2.97 | 2.95 |
| 2048, id 0 | 40 x 7 | 1.012 | 3.66 | 3.65 | 2.85 | 2.86 |
| 2048, id 1 | 40 x 7 | 1.008 | 4.03 | 4.03 | 2.84 | 2.85 |
| 4096, id 0 | 40 x 6 | 1.226 | 3.44 | 3.45 | 2.64 | 2.67 |
| 4096, id 1 | 40 x 6 | 1.225 | 3.68 | 3.66 | 2.62 | 2.62 |
| 8192, id 0 | 24 x 4 | 1.130 | 3.22 | 3.12 | 2.55 | 2.54 |
| 8192, id 1 | 24 x 4 | 1.085 | 3.48 | 3.40 | 2.57 | 2.54 |

At 1024 and 2048 bits there is no effect (about 1 percent, the noise of the minimum). At 4096 bits the unit itself varies by up to 23 percent with the padding. That this is systematic and not noise is shown by `probe_align2.c` (only the unit, 16 paddings, 15 visits each in shuffled order): eleven paddings reach 35.7 to 36.3 million cycles, while the padding of 768 bytes never does better than 40.25, 40.26, 40.47 million in its three best visits, and 704 bytes never better than 38.5 million (`out/probe_align2.txt`). At 8192 bits the same is seen with fewer visits. I did not identify the cause; the address relation between the stack temporaries and the heap operands is the only thing that changes.

Consequences.

- The ratios of this note at 4096 and 8192 bits use, in the denominator, a unit at a favourable placement (the unit minima of `bench.c`, 35.8 to 36.1 and 237 to 241 million cycles, are within 3 percent of the lowest values of the probe). Composite routines call their exponentiations from deeper frames, at placements one does not control. The probe's lowest/lowest and median/median columns agree with Table 2 within about 0.1 units, so the table stands, but I would not quote the 4096- and 8192-bit ratios to better than about 5 percent.
- A single-configuration comparison of two exponentiation routines at these sizes can be off by 10 to 20 percent for this reason alone. This applies to the table in SPEC.md section 1 (see section 7).

### 5.7 What was cut short or not done

- 8192 bits: 15 repetitions per input; no class scan; placement probe with 4 visits per padding.
- 4096 bits class scan: 6 primes per cell, 5 repetitions.
- OpenSSL: inputs id 4 and id 6 only; 3 repetitions at 4096 bits, a single run at 8192 bits.
- `fmpz_is_prime`: one call at 1024 and one at 2048 bits.
- 16384 bits (named in SPEC.md section 6) was not part of this task and was not measured.
- A first version of the placement probe discarded the result of `mpz_probab_prime_p`, and the compiler removed the call (`gmp.h` declares the function with the `pure` attribute). The probe was corrected and rerun; only the corrected results are reported. The data of `bench.c` and `class_scan.c` are not affected: their instruction counts for `mpz_probab_prime_p` equal those of `__gmpz_millerrabin`, which has no attribute, to 0.3 percent, and equal the sum of the parts (Table 6). After the runs both programs were nevertheless changed to add every result to a volatile variable; check runs of the changed programs (`raw/check_1024.csv`, `raw/check_2048.csv`, `raw/class_1024_check.csv`, the latter on the same 120 primes) reproduce the instruction counts of the data on disk within 0.3 and 0.5 percent.

## 6. What each column of a comparison table may claim

The only general theorem used here:

**Theorem ([R80], Theorem 1; statement checked against a scan of the paper).** Call b a witness for n if 1 <= b < n and either b^(n-1) is not 1 modulo n, or for some i with 2^i dividing n - 1 the number gcd(b^((n-1)/2^i) - 1, n) lies strictly between 1 and n. If n > 4 is composite, at least 3(n-1)/4 of the integers b in [1, n-1] are witnesses.

*Link with the strong test.* For odd n and 1 <= b < n: b is not a witness if and only if n is a strong probable prime to base b (b^d = 1, or b^(2^r d) = -1 for some 0 <= r < s, modulo n). If n is a strong probable prime to base b, then b^(n-1) = 1, and every x = b^((n-1)/2^i) is either 1 (gcd n) or a 2^k-th root of -1 for some k >= 0, hence different from 1 modulo every prime factor of n (gcd 1). Conversely, if b is not a witness, take the largest i <= s with b^((n-1)/2^i) = 1; if i = s we are done; otherwise x = b^((n-1)/2^(i+1)) satisfies x^2 = 1, x not 1, so gcd(x - 1, n) < n, hence equal to 1 as b is not a witness, and then n divides x + 1. ∎

*Corollary.* Let n be odd and composite (so n >= 9). The bases 1 and n - 1 are never witnesses, so at most (n-1)/4 - 2 bases in [2, n-2] are non-witnesses, and a base uniform on [2, n-2] passes with probability at most ((n-1)/4 - 2)/(n-3) = (n-9)/(4(n-3)) < 1/4. Seven independent uniform bases all pass with probability less than 4^-7 = 1/16384 < 6.2*10^-5. Six rounds give only 4^-6 > 2.4*10^-4, so seven is the smallest number of rounds for which this theorem yields 10^-4.

([M80] proves the same bound with an exact count of the non-witnesses; bibliographic data checked, statement not checked against the paper: UNVERIFIED.)

What a table may say, column by column:

| column | what runs | randomness | proven bound on Pr[accept] for a fixed composite n chosen by an adversary | what may be written |
|---|---|---|---|---|
| unit, `mpz_powm`, `fmpz_powm` | one exponentiation | none | not a test | "unit" |
| `mr7`: 7 strong tests, uniform wide bases from the system generator | 7 units for a prime | 7 independent uniform bases | < 4^-7 < 6.2*10^-5, unconditional, by the corollary (in the model of ideal random bits, the same model as SPEC.md section 2.3) | "proven worst-case bound 6.2*10^-5" |
| `gmp24`: `mpz_probab_prime_p(n, 24)` | trial division + Baillie-PSW (strong base 2, strong Lucas, method A) | none | **none.** The outcome is a function of n; the acceptance "probability" of a composite is 0 or 1 | "no proven bound; deterministic; no composite known that passes; none below 2^64" |
| `gmp31`: `mpz_probab_prime_p(n, 31)` | the same + 7 strong tests | none: the 7 bases are computed from n by a fixed rule (section 2.5) | **none**, for the same reason. In particular not 4^-7 and not 4^-31 | "no proven bound; deterministic". It must not be labelled "Baillie-PSW + 7 random rounds" |
| `flint`: `fmpz_is_probabprime` | trial division + strong base 2 + ordinary Lucas, method A | none | **none** | as `gmp24`; the Lucas part is the weaker, non-strong test |
| `fmpz_is_prime` | proof | none | 0 (a proof), at 6*10^3 units for 1024 bits and 1.6*10^4 for 2048 bits | "proves primality" |
| OpenSSL `BN_check_prime` | trial division + 64 or 128 strong tests | fresh uniform bases from a cryptographic generator | < 4^-64 or < 4^-128 by the theorem, if the generator's output is uniform and unknown to whoever chose n (a computational assumption) | "proven bound 2^-128 / 2^-256 in the random-bit model", at 42 to 112 units |
| ours: S7, Phi4, Phi8 | SPEC.md section 2 | bases from the law mu | the bounds of SPEC.md section 2.5, which rest on the lemma delta(N) <= 4*10^-4 and through it on GRH; marked PENDING there and not examined in this note | whatever `notes/THEOREMS.md` ends up proving |

Supporting facts for the "none known" entries, all checked in the text of [BFW21]: no base-2 pseudoprime below 2^64 is a Lucas pseudoprime for the parameters of method A* (section 3 there, using the list of base-2 pseudoprimes below 2^64 cited there as [11]), so that test is exact below 2^64; methods A and A* produce the same Lucas pseudoprimes and the same strong Lucas pseudoprimes (section 2.3 and Appendix A there); every strong Lucas probable prime is a Lucas probable prime. A composite accepted by GMP's or by FLINT's Baillie-PSW would be a base-2 pseudoprime and a Lucas pseudoprime for method A, hence there is none below 2^64 for either library. Above 2^64 nothing is proved, and [BFW21], section 8, recalls the heuristic argument that infinitely many composites should pass. The original observations are in [PSW80] and [BW80] (bibliographic data checked; their statements were read only as reported in [BFW21]).

Two remarks on wording.

- Comparing "ours" with `gmp24` or `flint` compares a routine with a proven bound against routines with none. Comparing with `gmp31` does not repair this: its extra rounds are not random. The baselines whose guarantee is of the same kind as ours are `mr7` and `BN_check_prime`.
- The sentence of the GMP manual about "an asymptotic probability of less than 4^(-reps)" is not a theorem about the implementation: with reps = 24 no random base is used at all, and with reps = 31 seven bases are used that anyone can compute beforehand from n. [AMPS18] exploited exactly this predictability in the GMP of that time, whose test consisted only of such rounds (their abstract reports 1024-bit composites that always pass with the then recommended minimum number of rounds; the body of the paper was not read: details UNVERIFIED). Since GMP 6.2 the Baillie-PSW test stands in front, and an input now has to be a Baillie-PSW pseudoprime as well.

## 7. Errors and inaccuracies found

In `SPEC.md`:

1. Section 1: "GMP's and FLINT's default probable-prime routines run Baillie-PSW, about 2.6 to 3 `powm` equivalents". Measured: FLINT 2.5 to 3.0, yes; **GMP 3.1 to 4.5** (4.0 to 4.5 at 1024 bits, 3.6 to 4.1 at 2048, 3.4 to 3.7 at 4096, 3.1 to 3.6 at 8192). The expectation built on it ("we do not expect to beat them single-threaded except marginally for N = 1 (mod 8)") should be re-derived separately for the two libraries, and for GMP separately for the two values of (5/n).
2. Section 1: "`mpz_powm` takes the same time for a one-limb base as for a full-width base, so GMP does not exploit short bases". True for every one-limb base except 2. For base 2, `mpn_powm` switches to `mpn_2powm`, which costs 0.85 to 0.91 units (0.83 to 0.88 in instructions). The base-2 test inside both libraries' Baillie-PSW therefore already enjoys a saving of the size that the one-limb ladder of the table in section 1 brings (ratio 1.09 to 1.21 there; 1/0.91 to 1/0.85 = 1.10 to 1.18 here).
3. Section 4, baseline `gmp31`: "(plus seven Miller-Rabin rounds)" is correct as a count, but the rounds use bases fixed by n. Any table has to say so (section 6).
4. Section 1, table "`mpz_powm` against one-limb ladder": not re-measured here, but at 4096 bits and above a single-configuration ratio is exposed to the placement effect of section 5.6 (up to 23 percent on one `mpz_powm`). The non-monotonic ratios (1.20, 1.12, 1.19, 1.21, 1.11 from 3072 to 16384 bits) are of the size this effect produces. They should be re-measured with the stack position varied.
5. Section 6, protocol: "thread CPU time: minimum and median" is not enough on this machine. Minima of CPU time are taken at whichever frequency level the core had (3.10, 3.30, 3.47 GHz seen), so ratios of minima move by up to 5 percent between runs; cycle counts from `proc_pid_rusage` remove this. And the protocol needs a rule for stack placement at large sizes.

In the libraries' own documentation (not our errors, but they must not be copied):

6. GMP, comment at the head of `mpz/pprime_p.c` and of `mpz/millerrabin.c`, and the manual: the error probability "(1/4)**reps" or "4^(-reps)" is not established for this code (section 6).
7. FLINT, `doc/source/fmpz.rst`: `fmpz_is_probabprime_BPSW` is said to return 1 "if n is a Lucas probable prime" (it returns 1 if n passes both tests); `fmpz_is_prime` is said to use a strong test with the first 13 primes up to about 81 bits (the 3.5.0 code calls `n_ll_is_prime` for two-limb n); `fmpz_is_probabprime` is described as "some probabilistic primality tests", while nothing in it is randomized.
8. FLINT, `src/fmpz/is_prime.c`: the variable `bits` is 64 larger than the bit length of n (section 3.2). Harmless.
9. GMP, `mpz/pprime_p.c`: the last batch of trial primes is never tested (section 2.2). Harmless.

## 8. References

- [R80] M. O. Rabin, Probabilistic algorithm for testing primality, Journal of Number Theory 12 (1980), no. 1, 128-138, DOI 10.1016/0022-314X(80)90084-0. Theorem 1 and the definition of W_n(b) on p. 130 were read in a scan (`https://math.nyu.edu/~goodman/teaching/Algebra_2_2021/MillerRabinTest.pdf`). Verified.
- [M80] L. Monier, Evaluation and comparison of two efficient probabilistic primality testing algorithms, Theoretical Computer Science 12 (1980), no. 1, 97-108, DOI 10.1016/0304-3975(80)90007-9. Bibliographic data verified (Crossref); content UNVERIFIED.
- [BW80] R. Baillie, S. S. Wagstaff Jr., Lucas pseudoprimes, Mathematics of Computation 35 (1980), no. 152, 1391-1417, DOI 10.1090/S0025-5718-1980-0583518-6. Bibliographic data verified; content read only through [BFW21].
- [PSW80] C. Pomerance, J. L. Selfridge, S. S. Wagstaff Jr., The pseudoprimes to 25*10^9, Mathematics of Computation 35 (1980), no. 151, 1003-1026, DOI 10.1090/S0025-5718-1980-0572872-7. Bibliographic data verified; content read only through [BFW21].
- [BFW21] R. Baillie, A. Fiori, S. S. Wagstaff Jr., Strengthening the Baillie-PSW primality test, Mathematics of Computation 90 (2021), no. 330, 1931-1955, DOI 10.1090/mcom/3616; arXiv:2006.14425. The arXiv text was read: method A and A* (section 2.3), strong Lucas probable primes (section 2.4), the statement up to 2^64 (section 3), the heuristic (section 8). Verified against the arXiv version.
- [AMPS18] M. R. Albrecht, J. Massimo, K. G. Paterson, J. Somorovsky, Prime and Prejudice: Primality Testing Under Adversarial Conditions, Proceedings of the 2018 ACM SIGSAC Conference on Computer and Communications Security, 281-298, DOI 10.1145/3243734.3243787; IACR ePrint 2018/749. Abstract read; body UNVERIFIED.
- GMP 6.3.0 manual, `doc/gmp.texi`, entry `mpz_probab_prime_p`. FLINT 3.5.0 documentation, `doc/source/fmpz.rst`. OpenSSL 3.6.4, `doc/man3/BN_generate_prime.pod`. All read at the tags of section 1.

## 9. Files

In `notes/library_behavior/`:

- `run.sh`: every command, in order.
- `gen_inputs.c`, `inputs.txt` (28 inputs), `inputs.sha256`, `gen_log.txt` (seeds, candidate counts, the factors of the semiprimes).
- `bench.c` (main benchmark), `raw/raw_1024.csv`, `raw_2048.csv`, `raw_4096.csv`, `raw_8192.csv` (every sample: CPU time, wall time, instructions, cycles, return value), `raw/rep2_1024.csv`, `raw/rep2_2048.csv` (replication), `make_tables.py`, `analyze.py`, `out/tables.md`, `out/analyze_full.md`.
- `class_scan.c`, `raw/class_*.csv`, `class_analyze.py`, `out/class_tables.md`; `raw/check_*.csv`, `raw/class_1024_check.csv` (check runs of section 5.7).
- `facts.c`, `out/facts.txt` (trial division limits, discriminants, bases, base-2 path, reps).
- `probe_sched.c`, `probe_align.c`, `probe_align2.c`, `out/probe_align*.txt` (scheduling and stack placement).
- `ossl_rounds.c`, `out/ossl_rounds.txt`; `isprime_once.c`, `out/isprime_*.txt`.
- `out/source_hashes.txt`, `out/inputs_table.md`.
