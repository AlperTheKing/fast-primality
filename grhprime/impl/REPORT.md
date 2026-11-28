# Round 1 implementation and measurements

The Rust library and CLI implement S7, Phi4 and Phi8 with either base law, both schedules and all four baselines. The maximum fixed-composite false-pass bound is 0.000064 for wide bases and 0.000067759165 for short bases under GRH. Short probable-prime results include `bound_basis="GRH"` in the JSON. The latter bound uses the specification’s conservative δ = 0.0004, supported here by a finite character estimate and an independent check. [Specification review](REVIEW_spec.md) · [Finite estimate](REVIEW_bias.md) · [Independent check](evidence/bias_review.md)

## Single-thread measurements

Short bases gave a lower minimum decision time on all 15 certified primes and a lower median on 14. The exception was the 2,048-bit S7 prime, where wide took 11.102 ms and short took 11.473 ms at the median. On the 16,384-bit Phi8 prime the short, wide and FLINT medians were 1,291.347, 1,458.806 and 1,237.659 ms respectively. Each cell below gives minimum / median thread CPU milliseconds across nine interleaved repetitions on the same input. The 20 inputs and six policies yielded 1,080 decisions and 2,340 explicit witness rounds. Every decision agreed with its certified input. [Decision CSV](bench/results-final/summary.csv) · [Combined manifest and raw-file index](bench/results-final/manifest.json)

The worst-case fixed-composite bounds for these columns are 0.000067759165 for ours-short under GRH, 0.000064 for ours-wide unconditionally, and 1/16384 for mr7 unconditionally. No per-fixed-composite numerical guarantee is assigned here to gmp24, gmp31 or flint. On the Apple M4 Max, the one-minute load averages at the start and end were 159.84 and 149.25 for 1,024 through 8,192 bits, and 153.20 and 111.85 for 16,384 bits.

| Bits | Input | Ours short | Ours wide | mr7 | gmp24 | gmp31 | flint |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1024 | phi8 | 0.657 / 0.666 | 0.718 / 0.726 | 1.581 / 1.642 | 1.005 / 1.053 | 2.555 / 2.708 | 0.649 / 0.681 |
| 1024 | phi4 | 0.875 / 0.895 | 0.929 / 0.992 | 1.561 / 1.646 | 0.897 / 0.944 | 2.461 / 2.587 | 0.650 / 0.689 |
| 1024 | s7 | 1.526 / 1.542 | 1.640 / 1.650 | 1.635 / 1.649 | 1.001 / 1.059 | 2.692 / 2.709 | 0.653 / 0.686 |
| 1024 | semiprime | 0.225 / 0.234 | 0.238 / 0.254 | 0.226 / 0.237 | 0.202 / 0.205 | 0.194 / 0.206 | 0.217 / 0.221 |
| 2048 | phi8 | 4.162 / 4.373 | 4.510 / 4.825 | 10.942 / 11.441 | 5.382 / 5.753 | 16.611 / 17.901 | 4.273 / 4.621 |
| 2048 | phi4 | 5.282 / 5.606 | 6.023 / 6.351 | 10.922 / 11.756 | 5.612 / 6.377 | 16.476 / 17.921 | 4.386 / 4.455 |
| 2048 | s7 | 9.213 / 11.473 | 10.956 / 11.102 | 10.930 / 13.111 | 5.551 / 6.060 | 16.461 / 19.719 | 4.229 / 4.649 |
| 2048 | semiprime | 1.309 / 1.365 | 1.569 / 1.597 | 1.494 / 1.557 | 1.277 / 1.337 | 1.280 / 1.335 | 1.342 / 1.477 |
| 4096 | phi8 | 31.458 / 34.806 | 35.713 / 38.349 | 88.817 / 96.207 | 35.801 / 38.386 | 123.497 / 131.427 | 29.960 / 34.239 |
| 4096 | phi4 | 41.484 / 44.271 | 48.498 / 54.201 | 84.659 / 91.294 | 40.840 / 42.945 | 126.633 / 134.419 | 30.297 / 33.754 |
| 4096 | s7 | 71.512 / 81.962 | 86.264 / 93.661 | 84.860 / 92.028 | 41.233 / 45.157 | 129.415 / 137.371 | 31.017 / 33.778 |
| 4096 | semiprime | 10.320 / 11.264 | 11.470 / 13.839 | 11.701 / 12.699 | 9.851 / 10.552 | 9.880 / 10.429 | 9.472 / 10.052 |
| 8192 | phi8 | 204.434 / 222.321 | 231.912 / 249.487 | 547.128 / 576.015 | 259.182 / 281.634 | 839.401 / 875.386 | 199.345 / 202.171 |
| 8192 | phi4 | 284.637 / 293.609 | 312.781 / 329.057 | 558.460 / 572.756 | 232.910 / 248.930 | 806.666 / 834.192 | 205.322 / 210.601 |
| 8192 | s7 | 500.309 / 511.504 | 547.103 / 580.491 | 540.949 / 562.911 | 267.142 / 287.312 | 830.697 / 882.669 | 194.291 / 203.438 |
| 8192 | semiprime | 66.698 / 72.123 | 77.900 / 81.861 | 77.053 / 85.891 | 67.422 / 73.984 | 66.865 / 71.878 | 63.315 / 73.109 |
| 16384 | phi8 | 1229.028 / 1291.347 | 1370.781 / 1458.806 | 3232.680 / 3331.029 | 1585.201 / 1667.700 | 4774.570 / 4922.387 | 1170.438 / 1237.659 |
| 16384 | phi4 | 1632.980 / 1719.512 | 1796.191 / 1852.822 | 3146.228 / 3348.638 | 1413.686 / 1497.370 | 4627.485 / 4784.815 | 1160.348 / 1225.192 |
| 16384 | s7 | 2908.944 / 2968.764 | 3261.431 / 3306.510 | 3219.455 / 3321.524 | 1595.122 / 1675.138 | 4654.649 / 4842.300 | 1148.714 / 1204.331 |
| 16384 | semiprime | 400.402 / 413.424 | 453.408 / 474.043 | 450.110 / 465.953 | 393.963 / 412.562 | 395.266 / 421.559 | 396.458 / 422.350 |

### Sampling and exponentiation

These are first-round results on the five Phi8 primes, measured in thread CPU time. Each cell gives the minimum / median across nine rounds. Sampling is in microseconds and long powering is in milliseconds. The short and wide columns belong to procedures with the same respective bounds as in the decision table. The full CSV gives each observed round of each explicit method on all 20 inputs. [Per-round CSV](bench/results-final/round_summary.csv)

| Bits | Short sampling, µs | Short power, ms | Wide sampling, µs | Wide power, ms |
|---:|---:|---:|---:|---:|
| 1024 | 1.875 / 4.209 | 0.213 / 0.215 | 4.916 / 6.250 | 0.232 / 0.232 |
| 2048 | 3.625 / 8.167 | 1.311 / 1.380 | 10.625 / 12.625 | 1.483 / 1.562 |
| 4096 | 2.709 / 6.750 | 10.549 / 11.925 | 23.334 / 74.166 | 11.691 / 12.124 |
| 8192 | 3.500 / 6.417 | 68.303 / 72.446 | 52.666 / 53.625 | 77.297 / 83.268 |
| 16384 | 2.792 / 6.791 | 408.430 / 428.563 | 130.458 / 197.875 | 447.927 / 482.579 |

## Build and interface

Run these commands from the crate root. The package has no Rust dependencies. The build checks the library versions with pkg-config, compiles the small native bridge, and links GMP 6.3.0 and FLINT 3.5.0. The bridge checks the integer layout, 64-bit limbs and 64-bit unsigned long at compile time. The timing and entropy interfaces target the host’s native C library. The decision CLI uses the native libraries directly. The benchmark subcommand also requires the crate checkout at its build-time path, Python 3 with the standard library, pkg-config and a C compiler to verify the certificates and produce the archive.

```sh
cargo build --release --offline --locked
cargo test --release --offline --locked
target/release/grhprime --file bench/fixtures/1024-phi8.txt
target/release/grhprime --threads 3 --schedule eager --bases wide --file bench/fixtures/1024-phi4.txt
target/release/grhprime --method mr7 --file bench/fixtures/1024-s7.txt
target/release/grhprime bench --help
```

The public entry point is `check(&Integer, &Config) -> Outcome`. Decimal and `0x` hexadecimal inputs work both as arguments and in files. Automatic routing uses wide bases below 768 bits, short bases from 768 through 131,072 bits, and wide bases above that. Explicit short mode is available below 768 bits for inputs above the exact range. Inputs of at most 64 bits and the integer $2^{64}$ are decided exactly. Negative integers, 0 and 1 receive the requested nonprime verdict `composite`.

Serial execution stops on the first failed check. With multiple workers, gated execution tests the first base alone. Eager execution starts independent rounds immediately. Both schedules cap simultaneously running rounds at the requested count. Comparisons use the anchor from round one even when another worker finishes sooner. Each thread draws from its own OS-backed buffer. The same retained prime can legitimately occur again. [Decision engine](src/lib.rs) · [CLI](src/main.rs)

The JSON field `rounds_run` counts explicit rounds attempted, including a sampled nonunit that terminates a round before exponentiation. Pre-screens and the opaque native calls have zero explicit rounds. The `bases` field records the effective witness law when the program ran witnesses. A definitive verdict carries bound zero. A positive wide decision carries a per-fixed-composite bound, at most 1/16384 for S7, Phi4 and mr7 and 1/15625 for Phi8. This field describes the algorithm's false-pass guarantee, never the posterior probability that the supplied integer is composite. Positive short decisions carry the GRH-conditional bounds listed below. Native library probable-prime decisions carry null.

Timing starts after parsing. `elapsed_ns` is monotonic wall time. `cpu_ns` is caller thread CPU time plus measured worker thread CPU time when workers are used. For explicit witnesses, `Outcome.rounds` exposes sampling CPU time, long-power CPU time, and total round CPU time. Sampling includes discarded proposals, sign filtering and immediate factor checks. The short long-power interval includes converting its result limbs to a GMP integer. Decision totals also include modulus setup and checks. The two native libraries expose no per-round breakdown through the public functions used here.

## Word certification and kernel

The sampler takes the minimum of three independent words drawn from buffered `arc4random_buf`. It rejects even or composite minima. It uses FLINT 3.5.0's deterministic `n_is_prime` for every candidate. The full-word proof is computational. FLINT uses the exhaustive list of 31,894,014 base-2 strong pseudoprimes below $2^{64}$, exact small tables, detection of selected semiprime families, and a checked table of 32,768 witness buckets for the remaining large candidates. The pinned manual describes the exhaustive data and verification program. The full enumeration was not rerun here. [FLINT 3.5.0 word-test documentation](https://github.com/flintlib/flint/blob/v3.5.0/doc/source/ulong_extras.rst#L873-L903) · [Pinned implementation](https://github.com/flintlib/flint/blob/v3.5.0/src/ulong_extras/is_prime.c) · [Sampler](src/sampler.rs)

The ladder squares once per remaining exponent bit and multiplies by the one-limb base on set bits. The quotient estimate normalizes only the leading words of the product and divisor. Its underestimate is at most two. The residue stays canonical after each correction. The implementation binds the private GMP 6.3.0 symbols `__gmpn_redc_1`, `__gmpn_redc_n`, `__gmpn_binvert`, and `__gmpn_binvert_itch`. It switches reduction at 43 limbs, matching the installed arm64 library. Precomputation is immutable and each call allocates private scratch. The round-one kernel has no crate dependencies outside the standard library and the GMP ABI. [Kernel](src/kernel.rs) · [Installed reduction branch](evidence/gmp-threshold.txt) · [Swap-in differential test](tests/kernel.rs)

## Verification

The specified offline, locked release build passed with Rust 1.95.0. The regular release suite passed all 17 active tests. All three separately invoked extended tests also passed. The test harness labels those three as ignored in its routine run. [Build output](evidence/build-release.txt) · [Host and toolchain](evidence/host.txt) · [Full test output](evidence/test-release.txt)

The kernel matched GMP `mpz_powm` in 1,792 comparisons covering all 64 normalization shifts, small and full-limb bases, two-limb moduli, top limb one, exponent one, leading zero exponent limbs, multiples of a common factor, and full exponents up to 16,384 bits. Tests cover both sides of the 43-limb reduction switch. [Kernel evidence](evidence/kernel-test.txt)

Word certification matched a sieve on 0 through 1,000,000 and a separate 65,536-number interval centered at $2^{32}$. The test includes strong pseudoprimes up to 3,825,123,056,546,413,051. At scaled $T=32$, enumeration of all 32,768 triples gave exactly the predicted weight on every odd prime. A separate deterministic simulation of 200,000 accepted draws gave a chi-squared statistic of 4.739758 on nine degrees of freedom. The exact enumeration checks the law directly. [Sampler results](evidence/sampler-test.txt) · [Test code](src/sampler.rs)

A separate fixture verifier checks the explicit factors of the 397-digit example, its 62 prime-base congruences below 307, the products in the two square discriminants, and the prime certificate for the exponent-1536 regression. On the latter input, the verifier checks $1019^{(N-1)/2}=-1\pmod N$ and $N=k2^{1536}+1$ with odd $k<2^{1536}$. Every prime divisor then exceeds the square root of the input. [Fixture generator and verifier](evidence/verdict_fixtures.py) · [Frozen cases](evidence/verdict_fixtures.tsv)

Separate scripted tests force a sampled factor on every branch and verify zero calls to long powering in those rounds. On each anchored branch, either of two particular bases passes when repeated on a known composite. Changing bases across rounds exposes incompatible roots and rejects in round two. The deterministic source is linked only into the integration-test executable. [Cases](tests/scripted.rs) · [Test run](evidence/scripted-test.txt)

Two full unscreened decisions exercise the exact upper boundary. Both candidates have factor 1019 and pass all four pre-screens. With short bases explicitly requested, the 131,072-bit candidate reached Phi8 using a word base, while the 131,073-bit candidate reached Phi8 using a wide base. Each rejected after one round. [Generator and assertions](evidence/boundary.py) · [Recorded verdicts](evidence/boundary.jsonl)

### Verdict census

All 1,000,000 seeded odd inputs agreed with a separate call to GMP’s `mpz_probab_prime_p(N,31)`. The audit passes the generated limbs directly to GMP. On the same 100,000 inputs of 64 bits, an independent exact test using the first twelve prime bases agreed with every `prime` or `composite` verdict. The least composite passing those twelve bases exceeds `2^64`. Above 64 bits, a positive count records agreement with the GMP reference decision. [Reference test and input generator](tests/verdicts.rs) · [Twelve-base theorem](https://doi.org/10.1090/mcom/3134) · [Test output](evidence/test-release.txt)

Section 5.3 leaves the size classes unspecified. We used ten exact bit widths covering the word cutoff, the automatic short threshold, all five benchmark widths, and the mandatory wide domain. The unrestricted generator fills each integer from seeded binary words, sets the top and low bits of the integer, and applies no divisibility filter. The factor-three column uses a separate seed and retains just the odd multiples of three. Every such input rejected at trial division before any witness round. At 8,192 and 16,384 bits only the 512 unrestricted inputs at each width exercised the ordinary distribution. The separate boundary decisions above exercised long powers at the mandatory wide cutoff. [Unrestricted census](evidence/verdict-census.txt) · [Large-width census](evidence/verdict-large.txt)

| Bits | Unrestricted inputs | Odd multiples of 3 | GMP positive | Reached Phi8 | Reached Phi4 | Reached S7 |
|---:|---:|---:|---:|---:|---:|---:|
| 64 | 100,000 | 0 | 4,335 | 0 | 0 | 0 |
| 65 | 100,000 | 0 | 4,439 | 4,034 | 4,032 | 7,958 |
| 128 | 100,000 | 0 | 2,211 | 4,031 | 4,035 | 8,105 |
| 768 | 100,000 | 0 | 382 | 4,037 | 4,139 | 8,065 |
| 1,024 | 100,000 | 0 | 294 | 4,035 | 4,081 | 8,251 |
| 2,048 | 100,000 | 0 | 147 | 4,180 | 4,075 | 8,259 |
| 4,096 | 100,000 | 0 | 63 | 4,005 | 3,970 | 8,177 |
| 8,192 | 512 | 99,488 | 0 | 22 | 25 | 45 |
| 16,384 | 512 | 99,488 | 1 | 19 | 16 | 43 |
| 131,073 | 0 | 100,000 | 0 | 0 | 0 | 0 |

A separate 131,073-bit run used one serial worker per residue class, with independently seeded inputs and no planted factors. All 24 draws agreed with GMP and received `composite`. Trial division rejected 21. Phi4 reached a full modular power on draw 1, Phi8 on draw 7 and S7 on draw 16. Despite an explicit short-base request, each of those three inputs used wide bases and rejected after one round. The log records every draw, and the digest file identifies each powered input by SHA-256 of its 16,385-byte unsigned little-endian representation. [Per-draw results](evidence/verdict-wide-branches.txt) · [Input digests](evidence/verdict-wide-digests.csv) · [Independent input reconstruction](evidence/verdict_wide_digests.py)

## Measurement protocol

There is one certified prime in each of the classes 1, 5 and 3 modulo 8 at each requested width. Each semiprime is the product of two different certified half-width primes. Their class is 5 modulo 8. Fourteen of the fifteen benchmark primes use a seeded multiplier and a prime power dividing the predecessor. The verifier proves the large prime at the bottom of those certificates by a modular recurrence. For the 16,384-bit Phi4 case I used an available seeded recursive certificate from the shared corpus while an alternative search was still running. It proves the input through ten linked large-factor steps and an exact small leaf. Both the source data and the generator are frozen here. [Recursive certificate](bench/chain/prime_16384_m5_0.txt) · [Fixture metadata](bench/fixtures/16384-phi4.json) · [Seed replay](bench/chain/replay-result.txt)

Every prime has a known large factor of its predecessor. The timing corpus therefore describes these particular exponent bit patterns. The random input census serves a separate purpose. [Certificate method and reproduction](bench/README.md) · [Verifier](bench/certify.c) · [Inputs and certificates](bench/fixtures)

The host was an Apple M4 Max running arm64 Darwin 27.2.0. The driver interleaves the six methods across all four inputs in each block at a given size. It measures complete in-process, single-thread decisions. Timing excludes fixture verification, input parsing and CSV writes. Input generation and block order have recorded seeds. The witness stream uses the OS and has no replay seed. Raw files give per-round and end-to-end observations in nanoseconds. Each manifest records SHA-256 values, toolchain and compiler flags, native library versions, the order seed and the beginning and ending load averages. [Driver](src/bench.rs) · [Manifest and summaries](bench/archive.py)

All three wide procedures and mr7 use fresh independent wide bases. The native columns call the requested GMP and FLINT entry points. On benchmark-size primes, GMP's parameter 24 uses the combined probable-prime test, and 31 requests seven additional strong checks. This report assigns no per-fixed-composite numerical bound to any of the native columns. [GMP 6.3.0 manual](https://gmplib.org/manual/Number-Theoretic-Functions.html)

## Three-worker scheduling at 4,096 bits

Each cell is minimum / median wall time in milliseconds across nine interleaved decisions. Both columns use short bases and have the same GRH-conditional worst-case bound of 0.000067759165. The load column gives the observed range of the one-minute load average. The separate 16,384-bit single-thread campaign was also running. [Raw wall timings](bench/schedules-4096/wall.csv) · [Manifest](bench/schedules-4096/manifest.json) · [Driver](bench/schedules.py)

| Input | Gated, ms | Eager, ms | One-minute load |
|---|---:|---:|---:|
| phi8 | 25.661 / 40.036 | 10.651 / 19.095 | 184.65–185.32 |
| phi4 | 22.952 / 28.289 | 20.543 / 28.855 | 184.65–185.32 |
| s7 | 53.103 / 70.801 | 37.444 / 120.955 | 184.65–185.32 |
| semiprime | 9.707 / 10.143 | 20.017 / 30.352 | 184.65–185.32 |

The gated semiprime runs stopped at the first failure. Eager execution ran all four rounds on this Phi4 input. The prime cases ran the full round count on either schedule.

## Specification decisions and remaining proof work

- The CLI adds `bound_basis="GRH"` to a short probable-prime verdict so that its numerical bound is self-describing. All seven required JSON fields are present in every decision.
- Both square discriminants return a definite composite verdict in the specified domain. Exact word dispatch precedes every screen. The algebraic factorizations and small exceptions are given in the review.
- The wide interval excludes the two unit residues ±1. Its nonprincipal character means can therefore be nonzero. In the anchored classes both excluded units have positive quadratic sign. In the strong test both are in the subgroup that contains all liars. The specified wide acceptance bounds follow.
- At the proposed bias limit of 0.0004, rounding upwards gives short false-pass bounds of 0.000061722041 for S7, 0.000063411680 for Phi4 and 0.000067759165 for Phi8. The transfer needs a bound on every nonprincipal character of the unit group, including induced and complex characters, after removing the mass of dividing primes. The separate paper derivation gives δ < 0.000254 for the exact discrete law throughout the required interval. A second review checked the source formulas, integral endpoints, finite corrections and exact arithmetic. This is a paper-level conditional result. Formal verification of this application is open. The implementation uses the more conservative δ = 1/2500 in §2.5 and rounds the resulting rational bounds upwards to twelve decimal places. [Derivation](REVIEW_bias.md) · [Arithmetic](evidence/bias_arithmetic.py) · [Cross-check](evidence/bias_review.md) · [Constants](src/constants.rs)
- The 100,000-input strata at 8,192 and 16,384 bits each contain 512 unrestricted draws. At 131,073 bits the bulk census conditions on a small factor. A 100,000-draw unrestricted survey at each of these three widths remains unmeasured. The unrestricted driver accepts these widths through `GRH_AUDIT_BITS`.
- The measurements apply to the round-one kernel in this crate. Selection between interchangeable kernels remains open.
- The 768-bit automatic threshold is the specified round-one default. The benchmark grid starts at 1,024 bits. No crossover or universal speed ratio is inferred below the grid.
- The native baselines run their own prefilters above the word range. The independent wide mr7 control uses a parity check and seven strong rounds with early stopping. Only the new procedures use the four specified pre-screens above the word range.
- The main six-method campaign used one worker per decision. The supplemental 4,096-bit scheduling table used three workers and the public CLI wall clock. Its load averages are included alongside its timings.
- Exhaustive acceptance probabilities in §5.4 are outside this implementation assignment. The sampled census and the deterministic anchor regressions address §5.3.

## Reproducing the evidence

The unrestricted census and the two upper-boundary decisions began before the short-bound metadata was enabled. The arithmetic, base laws, screening and scheduling were the same. The final release suite checks the JSON bounds and both scripted cross-base failures. The normal Rust test suite runs serially by default. The extended verdict censuses have separate entry points so that an ordinary build check stays short. The larger regressions below are the commands used for the recorded evidence. The census RNG controls inputs only. Both the CLI and the ordinary library checks continue to obtain their witnesses from the operating system.

```sh
cargo test --release --offline --locked --test kernel -- --test-threads=1
cargo test --release --offline --locked --lib -- --nocapture
cargo test --release --offline --locked --test scripted -- --nocapture
cargo test --release --offline --locked --test verdicts random_odd_census -- --ignored --nocapture
CARGO_BUILD_JOBS=1 cargo test --release --offline --locked --test verdicts large_width_census -- --ignored --nocapture
cargo test --release --offline --locked --test verdicts mandatory_wide_unplanted_branches -- --ignored --nocapture > evidence/verdict-wide-branches.txt 2>&1
python3 -B evidence/verdict_wide_digests.py
python3 -B evidence/verdict_fixtures.py
python3 -B evidence/bias_arithmetic.py
python3 -B evidence/boundary.py
python3 -B bench/fixtures.py
python3 -B bench/schedules.py --out bench/schedule-reproduction
```

Run the full benchmark in one invocation with a fresh output directory. The recorded final campaign used two invocations so already certified widths could run while the 16,384-bit inputs were being certified.

```sh
target/release/grhprime bench --out bench/reproduction --reps 9 --seed 20261127
```

The recorded invocations used these output paths, which now contain evidence. Replays need new directory names.

```sh
target/release/grhprime bench --bits 1024,2048,4096,8192 --out bench/results-final-1024-8192 --reps 9 --seed 20261127
target/release/grhprime bench --bits 16384 --out bench/results-final-16384 --reps 9 --seed 20261127
python3 -B bench/index.py bench/reproduction-index bench/results-final-1024-8192 bench/results-final-16384
```

The earlier `bench/results-1024-8192` directory preserves the exploratory run completed before the short-bound metadata change. Its observations are excluded from the final campaign.
