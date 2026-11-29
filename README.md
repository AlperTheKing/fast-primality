# Primality testing of one large integer

Code and notes on deciding whether one odd integer N of 512 to 16384 bits is prime, with the error bound of every method stated. The work was done on Apple silicon (M4 Max and M5 Max). Three parts, newest first.

## A4: a probable-prime test with a proven bound (`speedup/anchor4/`)

A4 never rejects a prime. A composite is reported "probable prime" with probability at most 2^-k, where the caller sets k (default 128). The bound holds for every composite input and is proved in [`speedup/anchor4/PROOF.md`](speedup/anchor4/PROOF.md) and [`speedup/anchor4/v2/PROOF-v2.md`](speedup/anchor4/v2/PROOF-v2.md). The program is portable C on GMP.

Cost of one decision on random primes, in units of one Miller-Rabin round on the same input and in the same arithmetic (Apple M5 Max, one core; [`speedup/anchor4/v2/README.md`](speedup/anchor4/v2/README.md)):

| Bits | 512 | 1024 | 2048 | 4096 | 8192 |
|---|---:|---:|---:|---:|---:|
| A4, error at most 2^-128 | 7.7 | 6.9 | 5.4 | 5.4 | 5.5 |
| SQFT3, 8 rounds, same bound | 25.7 | 23.7 | 21.6 | 19.9 | 19.3 |
| Miller-Rabin, same bound | 64 | 64 | 64 | 64 | 64 |
| A4, error at most 2^-256 | 11.5 | 10.2 | 7.6 | 7.9 | 8.0 |
| SQFT3, 15 rounds, same bound | 47.7 | 44.1 | 39.8 | 36.6 | 35.5 |
| Miller-Rabin, same bound | 128 | 128 | 128 | 128 | 128 |

So at an equal proven bound A4 takes 8 to 17 times less time than Miller-Rabin and 3.3 to 5.2 times less than SQFT3 (Seysen 2005), the fastest published test with a proven per-composite bound that was measured here. A composite without small prime factors is rejected after about one Miller-Rabin round.

What these numbers do not say:

- They are means over random primes. An input whose N^2 - 1 has few small prime factors gets no help from the method and costs what SQFT3 costs.
- Baillie-PSW, which most libraries use, is cheaper than A4 (about three Miller-Rabin rounds). No error bound is proved for it.
- A4 does not prove primality. A proof by elliptic curves (ECPP) of the same inputs takes about 4 seconds at 2048 bits and about a minute at 4096 bits on one core, against 7 and 50 milliseconds for A4.
- The mathematical ingredients are published: the generalized strong test of Berrizbeitia and Berry (2000) and the quadratic Frobenius tests of Damgård and Frandsen (2006) and Seysen (2005). A4 takes its roots of unity from the small prime factors of N - 1 and N + 1 that trial division finds anyway, verifies their order modulo every prime divisor of N, and certifies a bound for each input from the orders it verified.

## Earlier parts

**Short random bases (`grhprime/`).** Probable-prime tests whose random bases are 64-bit primes, which bounds that assume the generalized Riemann hypothesis (GRH) allow, combined in one program that picks the cheapest test for each residue class of N (worst-case error at most 1e-4; the short-base branches assume GRH, the other branch uses the bound of Seysen's 2005 preprint). Costs on primes, 512 to 16384 bits, in units of one GMP `mpz_powm` with a full-width base and exponent (N-1)/2 on one performance core of an Apple M4 Max (`grhprime/impl-r2/REPORT_2b2.md`):

| Method | Error bound | Units |
|---|---|---|
| combined program | at most 1e-4 | 2.3 to 2.7 for N = 1 mod 8, 2.9 to 3.4 otherwise |
| seven Miller-Rabin rounds (GMP) | 4^-7 | 7.0 to 7.2 |
| FLINT `fmpz_is_probabprime` (Baillie-PSW) | none proven | 2.4 to 3.1 |
| GMP `mpz_probab_prime_p(N, 24)` (Baillie-PSW) | none proven | 3.2 to 4.9 |

Result: short bases make one exponentiation only 1.12 to 1.14 times cheaper (from 1024 bits up), and on primes FLINT's test stays cheaper than the combined program except for N = 1 mod 8 up to 2048 bits.

**Arithmetic on the SME2 unit (`speedup/neon-ilp/`).** Montgomery arithmetic on the SME2 outer-product unit of the M4 and later chips that computes up to eight exponentiations modulo the same N in one call; these are the independent rounds of one test. Wall-clock timing against `mpz_powm` with a full-width base, eight exponentiations at once, 64-bit bases (`speedup/claude-check/time_multi_p1.txt`):

| Bits | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---|---|---|
| times faster per exponentiation | 1.2 | 2.3 | 4.4 | 5.4 | 5.6 |

The kernel passes 10568 test records with adversarial moduli against Python-integer results (`speedup/claude-check/`). All SME2 work of the chip together saturates at about 3.3 times one process (`speedup/micro/sme_load_results.txt`), so these gains do not multiply with the number of cores. On an Apple M5 Max the same programs run 6 to 9 percent faster for one process, and the whole chip saturates at about 2.5 times one process (`speedup/m5-max/`).

Nothing here has been peer reviewed.

## Layout

| Path | Contents |
|---|---|
| `speedup/anchor4/` | A4, version 1: program, proof, exhaustive checks of the counting lemmas, timing panels |
| `speedup/anchor4/v2/` | A4, version 2: the current program, the proofs of its refinements, checks, timing panels |
| `speedup/neon-ilp/snapshots/p1/` | SME2 kernel, first frozen state (`speedup/neon-ilp/READY_P1` has its table) |
| `speedup/micro/`, `speedup/neon-ilp/micro_bench/` | hardware probes and the first SME2 prototypes |
| `speedup/claude-check/`, `speedup/notes/` | independent checks of the kernel and of two derivations |
| `speedup/m5-max/` | the kernel measurements on an Apple M5 Max, with a comparison to the M4 Max |
| `grhprime/SPEC.md` | specification of the first part (`SPEC_v0.md` is the superseded first version) |
| `grhprime/impl-r2/` | final Rust crate of the first part: program, benchmark drivers, certified corpus, reports |
| `grhprime/neon-kernel-r2/`, `grhprime/neon-kernel/` | scalar Montgomery kernel, second and first round (the second is also vendored in `impl-r2`) |
| `grhprime/impl/` | first-round crate |
| `grhprime/bench/vectors/` | certified test vectors and their verifier |
| `grhprime/notes/` | theorems with proof status (`THEOREMS.md`), derivations, literature, a study of GMP, FLINT and OpenSSL, and `frobenius/`: specifications and reference implementations of the quadratic Frobenius tests (`sqft3_fast.c` is the arithmetic kernel A4 is built on) |
| `grhprime/referee/` | internal review of the final program of the first part: report and harness |

## Building

A4 needs a C11 compiler, GMP and Python 3:

```sh
cd speedup/anchor4/v2 && make && target/a4v2 selftest
target/a4v2 -v 170141183460469231731687303715884105727
```

The earlier parts need macOS on Apple silicon, Rust 1.95, `pkg-config`, GMP 6.3.0 and FLINT 3.5.0, Python 3.11. The SME2 path needs SME2 with a 512-bit streaming vector length (Apple M4 and later); elsewhere the kernel uses its scalar code.

```sh
cd grhprime/impl-r2 && cargo build --release --offline --locked && cargo test --release --offline --locked
cd grhprime/neon-kernel-r2 && cargo test --release --offline
cd speedup/neon-ilp/snapshots/p1 && cargo test --release --offline --test correctness_r3
cd speedup/claude-check/r3check && cargo build --release --offline --features p1
```

## Notes

- `neon` in crate names is the project's name for the Montgomery kernel, not the ARM NEON instruction set.
- The snapshot `speedup/neon-ilp/snapshots/p1/` was changed once after it was frozen: `mont_sqr_multi` and `mont_mul_multi` returned wrong results when a scratch buffer was reused for a smaller modulus after a larger one. This is fixed and has a regression test; `speedup/neon-ilp/READY_P1` lists the changes. The timings above use `pow_limb_multi`, which was not affected.
- The tree holds programs, proofs, reports and the inputs they need. Raw result files, run logs and the working folders of the internal reviews were removed from it; reports that cite such files refer to commit `537f7fa`, the last one that contains them. Absolute paths of the machine the work ran on are written as `/repo` (the root of this repository).
- Licence: MIT (`LICENSE`). Short excerpts of third-party code quoted in the notes (from GMP, FLINT and a Lean formalization) remain under their own licences.
