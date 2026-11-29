# Primality testing of large integers on Apple silicon

A4 v2 now includes the reviewed scalar cubic test and shared exponent chain. In a paired one-worker 4096-bit trial, the combined implementation led the five measured algorithms on SME2 at the 128-bit error target. Fable v2 led the other three backend/target combinations. [A4 results and paper handoff](speedup/anchor4/v2/FABLE-HANDOFF.md)

This code was developed for Apple silicon: it runs the modular arithmetic of primality tests on the SME2 matrix unit of the M4 and later chips. It decides whether one odd integer N of 512 to 16384 bits is prime.

## Goal

A primality test for a single large N that is faster than today's libraries (GMP, FLINT, OpenSSL) on the same machine, with the error bound of every method stated. Costs are given in units of one GMP `mpz_powm` with a full-width base and exponent (N-1)/2, measured on one performance core of an Apple M4 Max.

## What was done

**1. Short random bases (`grhprime/`, finished).** Probable-prime tests whose random bases are 64-bit primes, which bounds that assume the generalized Riemann hypothesis (GRH) allow, combined in one program that picks the cheapest test for each residue class of N (worst-case error at most 1e-4; the short-base branches assume GRH, the other branch uses the bound of Seysen's 2005 preprint). Costs on primes, 512 to 16384 bits (`grhprime/impl-r2/REPORT_2b2.md`):

| Method | Error bound | Units |
|---|---|---|
| combined program | at most 1e-4 | 2.3 to 2.7 for N = 1 mod 8, 2.9 to 3.4 otherwise |
| seven Miller-Rabin rounds (GMP) | 4^-7 | 7.0 to 7.2 |
| FLINT `fmpz_is_probabprime` (Baillie-PSW) | none proven | 2.4 to 3.1 |
| GMP `mpz_probab_prime_p(N, 24)` (Baillie-PSW) | none proven | 3.2 to 4.9 |

Result: short bases make one exponentiation only 1.12 to 1.14 times cheaper (from 1024 bits up), and on primes FLINT's test stays cheaper than the combined program except for N = 1 mod 8 up to 2048 bits. A large gain has to come from the arithmetic.

**2. Arithmetic on the SME2 unit (`speedup/`, in progress).** Montgomery arithmetic on the SME2 outer-product unit that computes up to eight exponentiations modulo the same N in one call; these are the independent rounds of one test. The first frozen state is `speedup/neon-ilp/snapshots/p1/`. Wall-clock timing against `mpz_powm` with a full-width base, eight exponentiations at once, 64-bit bases (`speedup/claude-check/time_multi_p1.txt`):

| Bits | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---|---|---|
| times faster per exponentiation | 1.2 | 2.3 | 4.4 | 5.4 | 5.6 |

The kernel passes 10568 test records with adversarial moduli against Python-integer results (`speedup/claude-check/`). All SME2 work of the chip together saturates at about 3.3 times one process (`speedup/micro/sme_load_results.txt`), so these gains do not multiply with the number of cores. On an Apple M5 Max the same programs run 6 to 9 percent faster for one process, and the whole chip saturates at about 2.5 times one process (`speedup/m5-max/`).

## Where it stands

Complete primality tests on this kernel are being measured: Baillie-PSW variants, and a test with an error bound of 24^-28 < 2^-128 for every composite, built from seven rounds of Seysen's simplified quadratic Frobenius test (SQFT3) and one Miller-Rabin round. The algorithm comes from the quadratic Frobenius tests of Damgård and Frandsen (2006) and Seysen (2005); the speed comes from the SME2 arithmetic. First measurements (one thread, prime inputs, elapsed time):

- the 2^-128 test is 3.4 times faster than OpenSSL's check at 2048 bits (same bound); at 4096 bits it is 9.4 times faster than 64 Miller-Rabin rounds at the speed of GMP's arithmetic, and about 6.8 times faster than OpenSSL per 2^-128 (OpenSSL runs 128 rounds at that size);
- a Baillie-PSW test (FLINT's predicate) is 1.4 times faster than FLINT at 2048 bits and 2.1 times at 4096 bits;
- on composite inputs the libraries are still faster.

The code of these tests and their results will be added here with the paper. Nothing here has been peer reviewed yet; the review reports in this repository are internal.

## Layout

| Path | Contents |
|---|---|
| `grhprime/SPEC.md` | specification of phase one (`SPEC_v0.md` is the superseded first version) |
| `grhprime/impl-r2/` | final Rust crate of phase one: benchmark drivers, certified corpus, raw results, report |
| `grhprime/neon-kernel-r2/`, `grhprime/neon-kernel/` | scalar Montgomery kernel, second and first round (the second is also vendored in `impl-r2`) |
| `grhprime/impl/` | first-round crate |
| `grhprime/bench/vectors/` | certified test vectors and their verifier |
| `grhprime/notes/` | theorems with proof status (`THEOREMS.md`), derivations, literature, a study of GMP, FLINT and OpenSSL, and `frobenius/`: specifications and reference implementations of the quadratic Frobenius tests |
| `grhprime/referee/` | internal review of the final program: report, raw results, harness |
| `speedup/neon-ilp/snapshots/p1/` | SME2 kernel, first frozen state (`speedup/neon-ilp/READY_P1` has its table) |
| `speedup/micro/`, `speedup/neon-ilp/micro_bench/` | hardware probes and the first SME2 prototypes |
| `speedup/claude-check/`, `speedup/notes/` | independent checks of the kernel and of two derivations |
| `speedup/m5-max/` | the same measurements on an Apple M5 Max, with a comparison to the M4 Max |

## Building

Requirements: macOS on Apple silicon, Rust 1.95, a C compiler, `pkg-config`, GMP 6.3.0 and FLINT 3.5.0, Python 3.11. The SME2 path needs SME2 with a 512-bit streaming vector length (Apple M4 and later); elsewhere the kernel uses its scalar code.

```sh
cd grhprime/impl-r2 && cargo build --release --offline --locked && cargo test --release --offline --locked
cd grhprime/neon-kernel-r2 && cargo test --release --offline
cd speedup/neon-ilp/snapshots/p1 && cargo test --release --offline --test correctness_r3
cd speedup/claude-check/r3check && cargo build --release --offline --features p1
```

## Notes

- `neon` in crate names is the project's name for the Montgomery kernel, not the ARM NEON instruction set.
- The snapshot `speedup/neon-ilp/snapshots/p1/` was changed once after it was frozen: `mont_sqr_multi` and `mont_mul_multi` returned wrong results when a scratch buffer was reused for a smaller modulus after a larger one. This is fixed and has a regression test; `speedup/neon-ilp/READY_P1` lists the changes. The timings above use `pow_limb_multi`, which was not affected.
- Absolute paths of the machine the work ran on are written as `/repo` (the root of this repository). Identical copies of files, mostly source snapshots stored with each benchmark run, were removed and one copy of each is kept; hash records inside the result folders refer to the files as they were.
- Licence: MIT (`LICENSE`). Short excerpts of third-party code quoted in the notes (from GMP, FLINT and a Lean formalization) remain under their own licences.
