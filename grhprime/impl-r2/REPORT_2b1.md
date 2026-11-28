# Round 2b-1

The corrected release build and all requested timing campaigns are complete. At 1024 bits Neon short took 0.804 times the cycles of the wide GMP unit, and Neon wide took 0.918 times. The vector campaign recorded 68,104 decisions with zero wrong verdicts. Its open item is the Miller prime matrix: 28 of 10,464 requested proof calls are complete. The 16,384-bit stratum alone projects to 31 CPU-years on this machine. [Scalar tables](bench/results-2b1/single/tables.md) · [Kernel counts](evidence/round2b1/kernel/summary.json) · [Vector coverage by size and method](bench/results-2b1/correctness/vector-table.md)

## Release build

The root release profile sets optimization level 3, thin LTO and one codegen unit. Cargo’s resolved compilation units confirm all three settings on the application and on the vendored arithmetic library. The timing launcher checks the executable digest against the build record. Each scalar size uses the same pinned executable. Earlier application timings that exercised Neon were discarded. The native proof comparator and the sampler use independent code paths and keep their original manifests, clocks and compiler settings. [Release settings](Cargo.toml) · [Resolved compilation units](bench/results-2b1/build/units.json) · [Executable and build record](bench/results-2b1/build/manifest.json)

## Decision implementation

The default kernel is the vendored round-2 crate. For `ours`, the base law and kernel are independent selectors. Short bases call `pow_limb`, wide bases call `pow_wide`, and a leading-zero wide base is padded to the modulus width. The reference control implements full-width multiplication in its existing binary ladder. The `mr7` baseline uses GMP and `mr7-neon` uses the fast wide kernel. Both draw seven independent uniform wide bases on a passing input. Each definitive verdict has false-pass bound zero. GMP and FLINT probable-prime verdicts report a null bound. [Decision dispatch](src/lib.rs) · [Kernel adapter and ladder](src/kernel.rs) · [Vendor hashes](evidence/round2b1/kernel/vendor-sha256.csv) · [Vendored API](vendor/neon-kernel-r2/API.md)

With δ = 31/1,000,000, set f(x) = x + 2(1−x)δ/(1−δ). The unit test forms the exact numerator and denominator of each bound and takes the integer ceiling after multiplying by 10¹⁶. [Rational arithmetic test](src/integer.rs) · [Published constants](src/constants.rs)

| Procedure | Short formula | Short upper bound (GRH) | Wide formula | Wide upper bound |
|---|---|---:|---|---:|
| S7 | ((1+3δ)/4)⁷ | 6.10749012242e−5 | (1/4)⁷ | 1/16384 |
| Phi4 | f(1/4) f(1/16)³ | 6.12169926379e−5 | (1/4)(1/16)³ | 1/16384 |
| Phi8 | f(1/4) f(1/64)² | 6.15243506890e−5 | (1/4)(1/64)² | 1/16384 |

The exact S7 round factor is 1,000,093/4,000,000. The anchored round factors f(1/4), f(1/16) and f(1/64) are 1,000,155/3,999,876, 1,000,899/15,999,504 and 1,003,875/63,998,016. The powers and products in the table use these fractions before rounding.

The same unconditional wide bound applies to both seven-round baselines. On every thread that enters FLINT the implementation registers a destructor to call `flint_cleanup` on exit. The CLI accepts native file paths and validates text options as UTF-8. On this Rust runtime a closed standard descriptor is reopened during startup. A loader constructor records fd 1's inherited state. The verdict writer uses `write_all` on fd 1, checks the flush and returns exit 2 on error. The integration tests cover a closed descriptor, a pipe with its reader gone, invalid byte arguments and a byte-valued file path. Both arithmetic kernels pass through the same once-per-process GMP version and limb-width check. [CLI](src/main.rs) · [Native startup check](native.c) · [CLI regressions](tests/cli.rs) · [Runtime ABI check](src/kernel.rs)

The reference ladder switches at 57 limbs. The archived stack scan measured paired per-size minima across 32 placements. At 43, 46 and 48 limbs the former `redc_n` dispatch took 1.125, 1.083 and 1.091 times the `redc_1` time. At 56 limbs the ratio was 1.005, and at 60 it was 0.945. The chosen switch follows the measured bracket. Individual points at 57–59 were not measured in that scan. [Source and archived readings](evidence/round2b1/kernel/crossover-prior.log)

## Deterministic proof

The exact perfect-power check eliminates all composite prime powers. Each surviving composite has at least two distinct prime divisors. Write N−1 = 2ˢd with d odd, and t = min v₂(p−1) over primes p dividing N. Let H be the inverse image of {1,−1} under the unit-group power map with exponent 2^(t−1) times d. Every strong liar belongs to H. A pass with aᵈ = 1 maps to 1. For a pass with a^(2ʲd) = −1, the order of aᵈ modulo every prime factor is 2^(j+1), hence j ≤ t−1. The image is again a global sign. To see that H is proper, prescribe an element of order 2ᵗ modulo a prime attaining t and prescribe 1 on the other prime-power components. A unit lift by simultaneous congruences maps to −1 at the first prime and +1 at another.

The code checks N ≥ 3000. It encloses (ln N)² with a 128-bit real ball and rounds the upper endpoint up to an inclusive integer cutoff. The CLI returns an error if that upper endpoint exceeds a one-limb base. The even screen and trial division through that cutoff establish the theorem's no-small-prime-factor hypothesis. Under GRH, a proper subgroup misses a prime at most (ln N)². The full prime-base strong scan must therefore reject a surviving composite, and every base passes on a surviving prime. [Theorem 1.1(2), v3, p. 2](https://arxiv.org/pdf/1309.3595v3#page=2) · [Cutoff implementation](grh_bound.c) · [Two scans](src/deterministic.rs) · [Timing driver](bench/results-2b1/proof/run.py)

All three corrected prime-base scans accepted. The 1024-bit proof used the same 41,758 bases with both worker counts. Each timing manifest contains the input digest, executable digest, result, clocks, load and known concurrent jobs. A separate sieve checks the number of prime bases. The native comparator calls `fmpz_is_prime` on the same input. [Serial proof](bench/results-2b1/proof/1024-miller-k1.json) · [Comparison driver](bench/results-2b1/proof/run.py) · [Native 1024](bench/results-2b1/proof/1024-flint-k1.json) · [Native 2048](bench/results-2b1/proof/2048-flint-k1.json)

| Bits | Method | Workers | Inclusive cutoff | Bases | CPU s | Wall s | CPU / native |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1024 | Prime-base scan | 1 | 502,984 | 41,758 | 8.519276 | 23.345506 | 6.71 |
| 1024 | Prime-base scan | 4 | 502,984 | 41,758 | 7.481577 | 1.934790 | 5.90 |
| 1024 | Native proof | 1 | — | — | 1.268834 | 1.943694 | 1.00 |
| 2048 | Prime-base scan | 4 | 2,014,775 | 149,968 | 199.150574 | 50.473507 | 9.18 |
| 2048 | Native proof | 1 | — | — | 21.693671 | 37.697864 | 1.00 |

[Measurements under load and exact commands](bench/results-2b1/proof/tables.md) · [Four-worker 1024](bench/results-2b1/proof/1024-miller-k4.json) · [Four-worker 2048](bench/results-2b1/proof/2048-miller-k4.json)

## Correctness

The corrected build passed all 25 routine release tests. Six extended tests have separate campaign entry points. The short-lived-thread FLINT regression measured 27,392 live heap bytes before its 64-thread run and 27,424 after it. [Build log](bench/results-2b1/build/build.log) · [Tests and heap measurement](bench/results-2b1/build/test.log)

The vendored release and overflow-checked builds each passed five tests, including 1,000,884 GMP comparisons per power API, 1,100,000 Montgomery/lazy/quadratic operations, the eight edge modulus shapes and a shared-modulus stress test. Both application builds, with and without overflow checks, also produced the GMP residue in one million random cases for each pair of API and kernel over 2–512 limbs, plus 20,864 edge cases per API and kernel and full-width exponents at 256 and 512 limbs. [Vendored release](evidence/round2b1/kernel/vendor-release.log) · [Vendored overflow checks](evidence/round2b1/kernel/vendor-checked.log) · [Integrated census](evidence/round2b1/kernel/summary.json) · [Release edges](evidence/round2b1/kernel/release-edge.json) · [Overflow-checked edges](evidence/round2b1/kernel/checked-edge.json)

The independent arithmetic review on the integrated kernel passed both profiles. Each exercised 1,891,584 edge cases, 2,211,840 exponent-window cases, 50,400 concurrent calls and 61,000 guarded-allocation cases. In each profile the instrumented arithmetic also passed 181,000,000 small-kernel operations and 500,000 powers. The full original release corpus seed exercised 158,520 Euler identities and 158,520 Fermat identities on all 96 certified benchmark primes. The checked corpus pass exercised both identities on every prime with fewer bases. The sibling team’s second corpus seed was still running at handoff. Its additional 1,426,680 identity pairs were not repeated here. The kernel README gives the command and distinguishes the sampled and full-volume passes. [Counts by profile and seed](evidence/round2b1/kernel/summary.json) · [Independent review and exact commands](evidence/round2b1/kernel/README.md) · [Per-prime records](evidence/round2b1/kernel/public-corpus)

The private observer required explicit names for two overlapping GMP bindings. Its guard-page programs deliberately fault in their final negative control. The replay checks their preceding no-fault and value tests, then verifies that the expected final fault occurred. GuardMalloc loaded for the allocation checks and reported that the sandbox blocked a system setting that disables address reuse. [Guard-page output](evidence/round2b1/kernel/private-release-guard_pages2.log) · [GuardMalloc output](evidence/round2b1/kernel/review-checked-guard-malloc-small.log)

The independent verifier checked all **127 records**, with 1,005 certificates rechecked by integer arithmetic, three library proofs on factors, and zero failures. This establishes the labels used by the vector campaign. [Verifier output](bench/results-2b1/correctness/certificates.log) · [Verifier hashes](bench/results-2b1/correctness/certificates-manifest.json) · [Local input index](bench/results-2b1/correctness/vector-index.csv)

The vector driver crosses both kernels and both requested laws with (1, gated), (3, gated), and (3, eager). It passes even the ignored selectors to the baseline entry points. The target per prime configuration is 20 production decisions through 4096 bits and three at 8192 and 16384 bits. Composite cells record each actual rejection branch and round count. The runner checkpoints each deterministic prime decision individually. [Runner](bench/results-2b1/correctness/decision_campaign.rs) · [Configuration generator](bench/results-2b1/correctness/campaign.py) · [Coverage](bench/results-2b1/correctness/coverage.json)

All 63 certified composites were rejected in each of seven methods and twelve configurations, for 5,292 rejections in 5,292 decisions. Each row identifies the actual rejection screen or branch and its range of explicit rounds. [Rejections by branch](bench/results-2b1/correctness/vector-summary.json) · [Serial composite records](bench/results-2b1/correctness/composites-k1.tsv) · [Remaining vector records](bench/results-2b1/correctness/vectors-matrix.tsv)

Each of the six methods `ours`, `mr7`, `mr7-neon`, `gmp24`, `gmp31` and `flint` accepted all 10,464 requested prime decisions. Together they accepted 62,784 of 62,784 decisions over the 64 certified primes, including 3 calls per configuration at 16,384 bits. Every call used the production decision entry point. [Method counts and disagreements](bench/results-2b1/correctness/coverage.json) · [Configuration coordinator](bench/results-2b1/correctness/vector_pool.py)

All seven methods accepted the 2,924-bit regression prime P = 653·M·2¹⁵³⁶ + 1. Each of the six other methods accepted P on all 240 requested calls. The serial Miller proof returned `prime` after testing all 290,269 prime bases through cutoff 4,107,545. It took 1,275.890 CPU seconds. The three-worker reference-kernel scan of P also returned `prime` after 290,269 bases, in 1,218.038 CPU seconds. The launch manifest records the suspension during the timing campaigns. [Initial regression records](bench/results-2b1/correctness/vectors-regression-k1.tsv) · [Three-worker proof records](bench/results-2b1/correctness/vectors-selected-proofs.tsv) · [Independent cutoff and base count](bench/results-2b1/correctness/proof-counts.csv) · [Proof run metadata](bench/results-2b1/correctness/vectors-regression-k1-manifest.json)

For the nine extremal composites, the stage-j denominator is the number that reached j. A rejected serial decision passes exactly `rounds_run−1` stages, and an accepted decision passes all of them. The exact uniform-unit rates are 1/4 in S7, 1/4 then 1/16 in Phi4, and 1/4 then 1/64 in Phi8. The implemented wide law has a small finite-input correction. Its S7 probability is (φ/4−2)/(N−3). In an anchored round the probability equals the unit rate times (φ/2)/(φ/2+N−1−φ), since symbol zero rejects and symbol +1 resamples. The short law has a proven bias bound, so a comparison to the uniform-unit rates is an empirical check. Intervals are conditional, two-sided, pointwise 99% exact binomial intervals. [Stage reconstruction](bench/results-2b1/correctness/reduce.py)

The default configuration agreed with `mpz_probab_prime_p(N,31)` on all 300,000 seeded random odd inputs. GMP returned positive on 382 of the 768-bit inputs, 294 of the 1024-bit inputs and 147 of the 2048-bit inputs. Each stratum contained exactly 100,000 inputs. The verdict counters and the number reaching each of the three branches are in the run log. [GMP regression](bench/results-2b1/correctness/random-run.log) · [Input generator and independent GMP view](bench/results-2b1/correctness/random-harness.rs)

The extremal campaign completed 36,000,000 serial decisions, exactly two million per input and law. Its first 17 million decisions and its remaining 19 million used the same pinned pre-correction executable so that the checkpoint series retained one binary identity. Only pass and rejection counts from this series enter the analysis. The random GMP comparison and the first 1,764 serial composite decisions also retain their original profiles. [Extremal build and sessions](bench/results-2b1/correctness/extremal-manifest.json) · [Random regression profile](bench/results-2b1/correctness/random-manifest.json) All 84 conditional stage intervals include the uniform-unit rate. All 42 wide-base intervals also include the finite-input wide-law rate. Stage 6 on S7 short at N = 18544244232165345091 passed 516 of 1,872 trials. Its two-sided 99% interval is [0.249374, 0.303063] and the one-sided exact p-value for an excess over ¼ is 0.005994. This was the smallest of 84 one-sided p-values. Multiplying the smallest p-value by 84 gives its family-wise adjusted value of 0.50347. [Exact counts and intervals](bench/results-2b1/correctness/stage-table.md) · [Finite-input comparisons and one-sided p-values](bench/results-2b1/correctness/stages.csv)

A separate corrected-build replication fixed this input, stage, direction, sample size and 1% significance level before drawing two million new decisions. Stage 6 passed 503 of 1,949 trials (25.81%, two-sided 99% interval [0.232913, 0.284445], one-sided p = 0.21205). The original excess did not replicate. [Fixed design, counts and result](bench/results-2b1/correctness/stage6-replication/manifest.json)

| Procedure | Short accepted / decisions | Wide accepted / decisions |
|---|---:|---:|
| S7 | 371 / 6,000,000 | 383 / 6,000,000 |
| Phi4 | 356 / 6,000,000 | 352 / 6,000,000 |
| Phi8 | 318 / 6,000,000 | 388 / 6,000,000 |

**D1 remains open for 10,436 Miller prime decisions.** The 28 completed scans cover both kernels on all twelve 1024-bit primes, one 2048-bit prime and the 2924-bit regression prime. An independent calculation reproduced the base counts for all 28. Of the outstanding calls, 3,463 are serial and 6,973 use three workers. All vector workers exited after writing their checkpoints. [Coverage by method and size](bench/results-2b1/correctness/vector-table.md) · [Verified counts for each proof](bench/results-2b1/correctness/proof-counts.csv)

The 16,384-bit stratum alone requires at least 3,161,954,016 modular powers across 432 scans, half on each kernel. The bit length of each odd exponent in these twelve vectors is within three bits of the modulus width. At the corrected 16,384-bit short-unit timings of 304.74 ms (Neon) and 307.95 ms (reference), those powers alone project to roughly **31 CPU-years**, or 7.7 years at perfect four-core utilization. This is a runtime extrapolation. The workload lower bound uses (bit length − 1) × 693/1000 as a lower bound for ln N. [Work by size](bench/results-2b1/correctness/deterministic-work.csv) · [Derivation](bench/results-2b1/correctness/estimate_proofs.py) · [Corrected arithmetic units](bench/results-2b1/single/class_means.csv)

The final project-activity inventory closes after the last vector checkpoint. It contains 62 sibling job intervals and 353 timestamped output observations. The correctness and kernel manifests incorporate overlapping jobs for their recorded run windows, including suspensions. Two sibling jobs were active when the inventory closed. [Final activity inventory](evidence/round2b1/kernel/sibling-activity/later/intervals.json) · [Inventory reconstruction](bench/results-2b1/annotate_correctness_jobs.py) · [As-recorded manifests](bench/results-2b1/as-recorded/correctness-and-kernel)

## Single-thread measurements

The corrected campaign finished in 43 minutes across all 96 certified primes and 18 certified composites. Its 36,672 raw observations cover 1,460 input–method pairs. All nine size manifests use the same executable digest. This runner stopped its other workloads throughout the scalar measurements. Sibling teams ran independent arithmetic and decision-validation jobs on the host during this interval. Sibling queue logs identify 18 intersecting arithmetic-review intervals. There were also 31 timestamped outputs from sibling checks and paper compilation. An output timestamp establishes activity at that time only. Original inventories and corrected inventories are retained. [Frozen activity sources](evidence/round2b1/kernel/sibling-activity/intervals.json) · [Timing inventory reconstruction](bench/results-2b1/annotate_timing_inventory.py) One-minute loads at size boundaries ranged from 9.03 to 31.16. The suspended vector proof and stopped kernel differential are identified in the manifests. [Independent trace of 568 class/sign rows and 27 dividends](bench/results-2b1/verify-single.log) · [Verification script](bench/results-2b1/verify_single.py) · [Campaign manifest](bench/results-2b1/single/manifest.json) · [Class and sign tables](bench/results-2b1/single/tables.md) · [Per-input minima and medians of offset minima](bench/results-2b1/single/summary.csv)

At 1024 bits the mean minimum cycles over 18 certified primes were 765,940 for GMP wide, 703,031 for Neon wide (0.9179 GMP units) and 615,559 for Neon short (0.8037 GMP units). At 16,384 bits the two wide units were within 0.02% of each other while the decision-level short-base advantage was 1.1195×. The following ratios divide arithmetic means of per-prime minimum cycles. The short decisions have the GRH bounds in the constants table and the wide decisions have the unconditional 1/16384 bound. [Raw ratios](bench/results-2b1/single/dividends.csv)

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 512 | 6 | 1.2937 | 1.0863 | 1.0478 |
| 768 | 6 | 1.2565 | 1.0817 | 1.0800 |
| 1024 | 18 | 1.0895 | 1.1421 | 1.1375 |
| 1536 | 6 | 1.0813 | 1.1177 | 1.1210 |
| 2048 | 18 | 0.9995 | 1.1484 | 1.1523 |
| 3072 | 6 | 1.0719 | 1.1450 | 1.1466 |
| 4096 | 18 | 0.9989 | 1.1368 | 1.1373 |
| 8192 | 12 | 1.0024 | 1.1310 | 1.1325 |
| 16384 | 6 | 0.9998 | 1.1208 | 1.1195 |

The protocol visits each applicable input/method combination once per shuffled block, at 16 stack offsets. Each input contributes one minimum to its class mean. Ratios divide mean minimum cycles by the mean minimum wide GMP unit cycles on the same inputs. The reference decision column ends at 4096 bits. The reference power unit continues through 16384 bits. Each unit uses exponent (N−1)/2. [Driver](bench/campaign_2b1.py) · [Reducer](bench/archive_v2.py)

## Thread preparation

All 405 decisions on 27 primes passed. For gated S7 with four workers, the median ideal-parallel latency and total process CPU were 0.555 and 1.401 ms at 1024 bits, 3.741 and 9.519 ms at 2048 bits, and 27.975 and 68.463 ms at 4096 bits. The one-minute load ranged from 31.75 to 32.86. [All classes, worker counts and schedules](bench/results-2b1/threads/tables.md) · [Active worker intervals, serial CPU and wall readings](bench/results-2b1/threads/decisions.csv) · [Manifest](bench/results-2b1/threads/manifest.json)

The driver records a wall interval, process CPU time, each active worker’s CPU interval and the calling thread’s serial CPU time. The ideal-parallel latency is the serial interval plus the longest worker interval. With multiple workers the gated schedule charges its first round to the serial interval. With one worker its measured interval includes every round. Each size and class uses three certified primes. These measurements run under load. [Worker accounting](src/lib.rs) · [Thread driver](src/thread_bench.rs)

## Sampling cost

Each of the 54 size, class and base-law cells has 10,000 retained bases. Rejection attempts are included. The symbol measurement uses preselected operands and includes a second run that amortizes the clock interval across 10,000 evaluations. At 1024 bits on the Phi8 input, short sampling took 5.1851 µs mean and 3.6670 µs median. The wide figures were 9.0891 and 8.4160 µs. One symbol in the batched measurement took 0.1231 µs for short operands and 4.6559 µs for wide operands. [All 54 cells](bench/results-2b1/sampling/tables.md) · [Timing histograms](bench/results-2b1/sampling/histograms.csv) · [Manifest and archived scripts](bench/results-2b1/sampling/manifest.json)

## Reproduction

For a fresh build and repeat of the C, F and E timing campaigns, run it with the other workloads you control stopped and supply the actual inventories of independent and suspended project jobs. The replay script copies the archived implementation, drivers, verified corpus and required test fixtures to a fresh directory below `target/`. It runs the offline locked build and tests, reruns both native comparators and the three prime-base proofs, runs every thread configuration and scalar size, and independently verifies the scalar rows. The replay wrapper was checked in staging mode against the source hashes and corpus. The output quoted here comes from the recorded corrected run. Set `GRH_INDEPENDENT_JOBS` to the JSON list of known sibling workloads and `GRH_SUSPENDED_JOBS` to any suspended project workloads. [Fresh-copy replay](bench/results-2b1/replay.sh)

```sh
GRH_CONCURRENT_JOBS='[]' sh bench/results-2b1/replay.sh
```

The historical build, proof and thread sequence, and isolated scalar launch are archived as executed. Recorded proof invocations include their original project-job inventories. The timing order seed is 20261127. Witnesses come from the OS. [Build and routine tests](bench/results-2b1/build/run.sh) · [Proof and thread commands](bench/results-2b1/proof/run-resumed.sh) · [Scalar command](bench/results-2b1/single/run.sh) · [Independent scalar verification](bench/results-2b1/verify_single.py)

The retained sampler ran with `python3 -B bench/campaign_2b1.py sampling`. Each correctness manifest records its invocation, binary, inputs and concurrent jobs. The kernel page includes the release and overflow-checked commands for the vendored, integrated and independent suites. [Sampler command and archived scripts](bench/results-2b1/sampling/manifest.json) · [Correctness campaigns](bench/results-2b1/correctness) · [Kernel commands](evidence/round2b1/kernel/README.md)

The two commands below resume the outstanding serial and three-worker Miller decisions from disjoint checkpoint keys. Set `GRH_CONCURRENT_JOBS` in each environment to the JSON array of other project jobs present at launch, including the other lane if both run together. The runner checks the corrected executable digest. To validate the recorded rows, independently count the proof bases and rebuild the tables, run `python3 -B bench/results-2b1/correctness/publish_vectors.py`. [Resume script](bench/results-2b1/correctness/resume-proofs.sh) · [Table and raw-record digests at handoff](bench/results-2b1/correctness/vector-tables-manifest.json)

```sh
sh bench/results-2b1/correctness/resume-proofs.sh 1
sh bench/results-2b1/correctness/resume-proofs.sh 3
```

## Detailed tables

<details>
<summary>Mean minimum single-thread CPU time by class (ms)</summary>

Short `ours` decisions have GRH false-pass bounds of 6.10749012242e−5 (S7), 6.12169926379e−5 (Phi4) and 6.15243506890e−5 (Phi8). Wide `ours`, `mr7` and `mr7-neon` have the unconditional bound 1/16384. GMP and FLINT probable-prime decisions have no proved numerical bound. The unit columns measure one modular power.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.0294 | 0.0311 | 0.0406 | 0.0349 | 0.0281 | 0.0310 | 0.0310 | 0.0341 | 0.0340 | 0.0300 | 0.0264 | 0.0237 | 0.0426 |
| 512 | phi4 | 2 | 0.1157 | 0.1211 | 0.1582 | 0.2450 | 0.1910 | 0.1669 | 0.4088 | 0.0957 | 0.0346 | 0.0298 | 0.0267 | 0.0244 | 0.0359 |
| 512 | phi8 | 2 | 0.0866 | 0.0923 | 0.1197 | 0.2437 | 0.1910 | 0.1660 | 0.4070 | 0.0983 | 0.0342 | 0.0301 | 0.0264 | 0.0242 | 0.0355 |
| 512 | s7 | 2 | 0.1882 | 0.1882 | 0.2681 | 0.2386 | 0.1836 | 0.1652 | 0.4001 | 0.0983 | 0.0338 | 0.0300 | 0.0256 | 0.0242 | 0.0356 |
| 768 | composite | 2 | 0.0769 | 0.0833 | 0.1004 | 0.0989 | 0.0800 | 0.0866 | 0.0866 | 0.0941 | 0.0981 | 0.0858 | 0.0784 | 0.0712 | 0.0945 |
| 768 | phi4 | 2 | 0.3148 | 0.3437 | 0.4078 | 0.7003 | 0.5599 | 0.4256 | 1.1180 | 0.2892 | 0.0996 | 0.0864 | 0.0795 | 0.0731 | 0.0976 |
| 768 | phi8 | 2 | 0.2365 | 0.2603 | 0.3137 | 0.7040 | 0.5641 | 0.4256 | 1.1201 | 0.2884 | 0.0999 | 0.0868 | 0.0793 | 0.0748 | 0.1002 |
| 768 | s7 | 2 | 0.5210 | 0.5593 | 0.6791 | 0.6952 | 0.5563 | 0.4231 | 1.1105 | 0.2858 | 0.0987 | 0.0849 | 0.0788 | 0.0718 | 0.0944 |
| 1024 | composite | 2 | 0.1648 | 0.1862 | 0.1866 | 0.1968 | 0.1819 | 0.1713 | 0.1707 | 0.1820 | 0.1972 | 0.1658 | 0.1802 | 0.1582 | 0.1787 |
| 1024 | phi4 | 6 | 0.6551 | 0.7520 | 0.7398 | 1.3844 | 1.2694 | 0.8405 | 2.2306 | 0.5751 | 0.1972 | 0.1679 | 0.1804 | 0.1585 | 0.1799 |
| 1024 | phi8 | 6 | 0.4905 | 0.5661 | 0.5529 | 1.3774 | 1.2652 | 0.8393 | 2.2226 | 0.5743 | 0.1956 | 0.1672 | 0.1797 | 0.1574 | 0.1801 |
| 1024 | s7 | 6 | 1.1253 | 1.2683 | 1.2831 | 1.3779 | 1.2628 | 0.8442 | 2.2190 | 0.5760 | 0.1962 | 0.1677 | 0.1804 | 0.1580 | 0.1796 |
| 1536 | composite | 2 | 0.4835 | 0.5391 | 0.5315 | 0.5772 | 0.5365 | 0.5030 | 0.4999 | 0.5358 | 0.5822 | 0.4973 | 0.5308 | 0.4753 | 0.5162 |
| 1536 | phi4 | 2 | 1.9295 | 2.1429 | 2.1076 | 3.9838 | 3.6809 | 2.3750 | 6.3854 | 1.7317 | 0.5632 | 0.4953 | 0.5217 | 0.4708 | 0.5196 |
| 1536 | phi8 | 2 | 1.4725 | 1.6922 | 1.6370 | 4.1250 | 3.8459 | 2.4128 | 6.5393 | 1.7381 | 0.5856 | 0.5025 | 0.5412 | 0.4849 | 0.5362 |
| 1536 | s7 | 2 | 3.3813 | 3.7533 | 3.6888 | 4.0475 | 3.7855 | 2.4028 | 6.4832 | 1.7360 | 0.5748 | 0.4971 | 0.5365 | 0.4731 | 0.5235 |
| 2048 | composite | 2 | 1.1394 | 1.3114 | 1.1517 | 1.2905 | 1.3014 | 1.1142 | 1.1155 | 1.1749 | 1.3014 | 1.1034 | 1.2951 | 1.1324 | 1.1276 |
| 2048 | phi4 | 6 | 4.5613 | 5.2789 | 4.6090 | 9.1641 | 9.1705 | 4.9851 | 14.2145 | 3.7024 | 1.3046 | 1.1029 | 1.2992 | 1.1306 | 1.1424 |
| 2048 | phi8 | 6 | 3.4031 | 3.9673 | 3.4507 | 9.1736 | 9.1949 | 4.9972 | 14.1980 | 3.7055 | 1.2999 | 1.0989 | 1.3015 | 1.1372 | 1.1586 |
| 2048 | s7 | 6 | 7.9851 | 9.1854 | 8.0266 | 9.1178 | 9.1823 | 4.9884 | 14.1698 | 3.6996 | 1.2916 | 1.1002 | 1.2995 | 1.1300 | 1.1407 |
| 3072 | composite | 2 | 3.8004 | 4.3014 | 3.8713 | 4.6067 | 4.2882 | 4.0612 | 4.0554 | 4.1425 | 4.6051 | 4.0203 | 4.2975 | 3.7472 | 3.8384 |
| 3072 | phi4 | 2 | 15.2723 | 17.4990 | 15.6715 | 32.8776 | 30.4818 | 15.0161 | 48.1689 | 11.1719 | 4.6385 | 4.0050 | 4.3186 | 3.7674 | 3.8978 |
| 3072 | phi8 | 2 | 11.3633 | 13.1866 | 11.7643 | 32.8185 | 30.3600 | 14.9984 | 48.1225 | 11.1099 | 4.6296 | 4.0151 | 4.3250 | 3.7748 | 3.8822 |
| 3072 | s7 | 2 | 26.5697 | 30.6930 | 27.3399 | 32.6830 | 30.5411 | 15.0504 | 47.7610 | 11.2507 | 4.6453 | 4.0276 | 4.3499 | 3.7739 | 3.8983 |
| 4096 | composite | 2 | 8.0739 | 9.2180 | 8.1500 | 9.0364 | 9.1215 | 7.9501 | 7.9053 | 8.1197 | 9.1716 | 7.9511 | 9.1129 | 8.0937 | 8.0825 |
| 4096 | phi4 | 6 | 32.3800 | 36.8780 | 32.5066 | 64.4050 | 64.1978 | 31.2750 | 95.8298 | 23.9674 | 9.1281 | 7.9503 | 9.2099 | 8.0796 | 8.0650 |
| 4096 | phi8 | 6 | 24.1847 | 27.6161 | 24.2611 | 64.3681 | 64.2870 | 31.1956 | 95.8695 | 24.1735 | 9.1505 | 7.9760 | 9.1642 | 8.0830 | 8.0946 |
| 4096 | s7 | 6 | 56.6890 | 64.1923 | 56.6166 | 64.3077 | 64.4271 | 31.1555 | 95.7637 | 24.1371 | 9.1357 | 7.9731 | 9.0959 | 8.0400 | 8.0429 |
| 8192 | composite | 2 | 52.4758 | 59.0331 | — | 59.4618 | 59.2526 | 51.6150 | 52.0931 | 52.2941 | 59.3001 | 52.0578 | 58.9703 | 52.0038 | 52.5497 |
| 8192 | phi4 | 4 | 210.4812 | 237.7264 | — | 417.4972 | 416.6889 | 193.2031 | 609.2541 | 146.9969 | 59.4828 | 52.2500 | 59.4235 | 52.1704 | 52.4815 |
| 8192 | phi8 | 4 | 157.5410 | 178.6496 | — | 416.7645 | 417.0798 | 192.7235 | 610.0199 | 147.1882 | 59.6924 | 52.1196 | 58.9912 | 52.5594 | 52.4550 |
| 8192 | s7 | 4 | 368.4426 | 416.8472 | — | 416.3670 | 416.5828 | 192.9546 | 609.6825 | 146.9414 | 59.4213 | 52.2967 | 59.3578 | 52.0580 | 52.5460 |
| 16384 | composite | 2 | 304.8884 | 343.6971 | — | 343.9360 | 344.0914 | 307.2835 | 307.1290 | 306.7551 | 348.1452 | 304.2871 | 345.6619 | 307.9310 | 308.8609 |
| 16384 | phi4 | 2 | 1236.1643 | 1392.3195 | — | 2428.8328 | 2432.8641 | 1160.6272 | 3566.6657 | 871.0986 | 347.4481 | 305.1375 | 346.0942 | 302.8833 | 307.0331 |
| 16384 | phi8 | 2 | 927.2303 | 1042.3695 | — | 2406.3445 | 2422.9923 | 1162.4134 | 3567.5073 | 878.4724 | 348.7219 | 309.9682 | 346.9880 | 307.5409 | 308.8661 |
| 16384 | s7 | 2 | 2151.8695 | 2428.5143 | — | 2402.4666 | 2427.1739 | 1162.1947 | 3574.1664 | 869.3176 | 345.9904 | 307.3380 | 346.4370 | 303.7900 | 307.9534 |

</details>

<details>
<summary>Mean minimum single-thread cycles by class (millions)</summary>

Short `ours` decisions have GRH false-pass bounds of 6.10749012242e−5 (S7), 6.12169926379e−5 (Phi4) and 6.15243506890e−5 (Phi8). Wide `ours`, `mr7` and `mr7-neon` have the unconditional bound 1/16384. GMP and FLINT probable-prime decisions have no proved numerical bound. The unit columns measure one modular power.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.1147 | 0.1212 | 0.1583 | 0.1374 | 0.1089 | 0.1215 | 0.1219 | 0.1344 | 0.1338 | 0.1187 | 0.1034 | 0.0947 | 0.1672 |
| 512 | phi4 | 2 | 0.4351 | 0.4704 | 0.6083 | 0.9532 | 0.7392 | 0.6486 | 1.5823 | 0.3711 | 0.1357 | 0.1175 | 0.1050 | 0.0965 | 0.1403 |
| 512 | phi8 | 2 | 0.3268 | 0.3546 | 0.4553 | 0.9449 | 0.7350 | 0.6434 | 1.5724 | 0.3814 | 0.1341 | 0.1183 | 0.1041 | 0.0948 | 0.1395 |
| 512 | s7 | 2 | 0.7193 | 0.7270 | 1.0284 | 0.9266 | 0.7137 | 0.6427 | 1.5488 | 0.3818 | 0.1315 | 0.1174 | 0.1011 | 0.0943 | 0.1391 |
| 768 | composite | 2 | 0.2999 | 0.3246 | 0.3887 | 0.3870 | 0.3126 | 0.3379 | 0.3382 | 0.3681 | 0.3837 | 0.3359 | 0.3069 | 0.2781 | 0.3682 |
| 768 | phi4 | 2 | 1.2060 | 1.3155 | 1.5720 | 2.7222 | 2.1780 | 1.6543 | 4.3488 | 1.1194 | 0.3893 | 0.3376 | 0.3098 | 0.2862 | 0.3807 |
| 768 | phi8 | 2 | 0.9177 | 0.9894 | 1.2029 | 2.7377 | 2.1866 | 1.6527 | 4.3523 | 1.1176 | 0.3897 | 0.3398 | 0.3098 | 0.2898 | 0.3899 |
| 768 | s7 | 2 | 2.0241 | 2.1748 | 2.6290 | 2.7041 | 2.1603 | 1.6457 | 4.3133 | 1.1063 | 0.3859 | 0.3325 | 0.3075 | 0.2811 | 0.3681 |
| 1024 | composite | 2 | 0.6412 | 0.7247 | 0.7247 | 0.7702 | 0.7110 | 0.6651 | 0.6642 | 0.7136 | 0.7662 | 0.6542 | 0.7045 | 0.6149 | 0.7015 |
| 1024 | phi4 | 6 | 2.5415 | 2.9187 | 2.8753 | 5.3908 | 4.9505 | 3.2832 | 8.6612 | 2.2351 | 0.7685 | 0.6546 | 0.7057 | 0.6187 | 0.7047 |
| 1024 | phi8 | 6 | 1.9025 | 2.1839 | 2.1527 | 5.3771 | 4.9264 | 3.2759 | 8.6379 | 2.2403 | 0.7652 | 0.6545 | 0.7017 | 0.6144 | 0.7039 |
| 1024 | s7 | 6 | 4.3777 | 4.9324 | 4.9863 | 5.3655 | 4.9174 | 3.2754 | 8.6376 | 2.2451 | 0.7641 | 0.6536 | 0.7017 | 0.6136 | 0.7026 |
| 1536 | composite | 2 | 1.8780 | 2.1007 | 2.0664 | 2.2503 | 2.0886 | 1.9542 | 1.9526 | 2.0902 | 2.2582 | 1.9387 | 2.0823 | 1.8504 | 2.0375 |
| 1536 | phi4 | 2 | 7.4834 | 8.3310 | 8.1913 | 15.4278 | 14.2942 | 9.2867 | 24.7870 | 6.7577 | 2.2068 | 1.9347 | 2.0392 | 1.8456 | 2.0284 |
| 1536 | phi8 | 2 | 5.6960 | 6.4683 | 6.3541 | 16.0004 | 14.8576 | 9.3878 | 25.4290 | 6.7723 | 2.2869 | 1.9577 | 2.1162 | 1.8814 | 2.1011 |
| 1536 | s7 | 2 | 13.0587 | 14.6141 | 14.3816 | 15.7538 | 14.6048 | 9.3223 | 25.1656 | 6.7545 | 2.2533 | 1.9400 | 2.0843 | 1.8558 | 2.0375 |
| 2048 | composite | 2 | 4.4780 | 5.1149 | 4.4987 | 5.1155 | 5.1044 | 4.3742 | 4.3623 | 4.6049 | 5.0911 | 4.3266 | 5.0974 | 4.4381 | 4.4578 |
| 2048 | phi4 | 6 | 17.9198 | 20.7057 | 18.0487 | 35.8905 | 35.8718 | 19.5761 | 55.5442 | 14.5210 | 5.1082 | 4.3257 | 5.1104 | 4.4534 | 4.4876 |
| 2048 | phi8 | 6 | 13.4236 | 15.5184 | 13.5087 | 35.9103 | 35.8351 | 19.5473 | 55.4712 | 14.5463 | 5.1049 | 4.3235 | 5.1104 | 4.4482 | 4.5589 |
| 2048 | s7 | 6 | 31.2106 | 35.8556 | 31.5050 | 35.8632 | 35.8634 | 19.5477 | 55.4490 | 14.5303 | 5.1097 | 4.3220 | 5.1097 | 4.4475 | 4.4799 |
| 3072 | composite | 2 | 14.9908 | 17.1016 | 15.3342 | 18.3950 | 17.0691 | 16.0508 | 16.0530 | 16.3732 | 18.3175 | 15.9345 | 17.0484 | 14.9025 | 15.3304 |
| 3072 | phi4 | 2 | 60.2102 | 69.1462 | 61.8692 | 129.2240 | 120.3296 | 59.4018 | 188.9866 | 44.1698 | 18.4147 | 15.9793 | 17.1622 | 15.0030 | 15.4263 |
| 3072 | phi8 | 2 | 45.1739 | 51.8719 | 46.3439 | 129.2657 | 120.4352 | 59.3212 | 189.0369 | 44.2216 | 18.4077 | 15.9547 | 17.1384 | 14.9815 | 15.4479 |
| 3072 | s7 | 2 | 105.3218 | 120.5840 | 108.0465 | 129.2329 | 120.4881 | 59.3840 | 188.8368 | 44.3417 | 18.3664 | 15.9394 | 17.1853 | 14.9813 | 15.4164 |
| 4096 | composite | 2 | 31.7765 | 36.0366 | 31.8606 | 35.9882 | 36.0056 | 31.4584 | 31.4536 | 32.0021 | 35.9479 | 31.3770 | 35.9788 | 31.7262 | 31.7930 |
| 4096 | phi4 | 6 | 126.9288 | 144.7846 | 127.4885 | 252.1143 | 252.3753 | 123.0911 | 375.6881 | 94.1208 | 36.0064 | 31.3888 | 36.0646 | 31.6997 | 31.8158 |
| 4096 | phi8 | 6 | 95.2898 | 108.5833 | 95.7230 | 252.6619 | 252.5300 | 122.8491 | 375.6098 | 94.5409 | 36.0299 | 31.4148 | 36.0690 | 31.7117 | 31.8747 |
| 4096 | s7 | 6 | 222.2716 | 252.1320 | 223.0801 | 252.1969 | 251.9651 | 122.5208 | 374.9122 | 94.2888 | 35.9845 | 31.3658 | 36.0108 | 31.7203 | 31.8290 |
| 8192 | composite | 2 | 204.6474 | 231.4000 | — | 230.8968 | 231.4879 | 203.2039 | 203.2677 | 204.7244 | 231.6047 | 203.0098 | 231.1842 | 204.2004 | 204.6895 |
| 8192 | phi4 | 4 | 820.9016 | 930.9987 | — | 1627.6691 | 1625.1892 | 753.0270 | 2383.7553 | 574.7910 | 232.3749 | 203.6433 | 232.0726 | 205.2640 | 205.4111 |
| 8192 | phi8 | 4 | 615.8234 | 697.4828 | — | 1625.0708 | 1626.6035 | 752.7641 | 2382.6740 | 574.3051 | 232.7493 | 203.6992 | 231.8758 | 205.1021 | 205.2364 |
| 8192 | s7 | 4 | 1437.2184 | 1626.1751 | — | 1625.8785 | 1627.3131 | 750.9294 | 2380.4399 | 575.0438 | 232.4614 | 203.4842 | 231.9377 | 204.8997 | 205.3381 |
| 16384 | composite | 2 | 1194.3254 | 1335.2271 | — | 1334.5524 | 1335.7507 | 1188.8234 | 1187.4406 | 1191.7209 | 1336.5162 | 1185.4268 | 1335.5254 | 1191.8941 | 1194.6364 |
| 16384 | phi4 | 2 | 4775.1717 | 5348.1003 | — | 9344.3525 | 9354.2798 | 4486.9539 | 13854.5769 | 3367.8900 | 1336.3919 | 1184.7427 | 1337.2392 | 1192.5053 | 1194.3046 |
| 16384 | phi8 | 2 | 3584.7319 | 4015.7163 | — | 9358.7380 | 9362.0562 | 4513.2799 | 13877.6017 | 3367.8349 | 1335.9088 | 1187.0301 | 1337.3989 | 1193.5184 | 1194.0008 |
| 16384 | s7 | 2 | 8354.5516 | 9347.5172 | — | 9347.2910 | 9348.3427 | 4510.1433 | 13881.0101 | 3370.7029 | 1337.0410 | 1185.1719 | 1335.4779 | 1191.8399 | 1192.1334 |

</details>

<details>
<summary>Single-thread cycles divided by wide GMP unit cycles, by class</summary>

Short `ours` decisions have GRH false-pass bounds of 6.10749012242e−5 (S7), 6.12169926379e−5 (Phi4) and 6.15243506890e−5 (Phi8). Wide `ours`, `mr7` and `mr7-neon` have the unconditional bound 1/16384. GMP and FLINT probable-prime decisions have no proved numerical bound. The unit columns measure one modular power.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.8571 | 0.9060 | 1.1832 | 1.0274 | 0.8141 | 0.9083 | 0.9111 | 1.0046 | 1.0000 | 0.8874 | 0.7727 | 0.7078 | 1.2498 |
| 512 | phi4 | 2 | 3.2050 | 3.4649 | 4.4813 | 7.0219 | 5.4451 | 4.7780 | 11.6566 | 2.7336 | 1.0000 | 0.8654 | 0.7734 | 0.7112 | 1.0337 |
| 512 | phi8 | 2 | 2.4378 | 2.6449 | 3.3959 | 7.0477 | 5.4821 | 4.7985 | 11.7278 | 2.8447 | 1.0000 | 0.8820 | 0.7764 | 0.7068 | 1.0402 |
| 512 | s7 | 2 | 5.4693 | 5.5276 | 7.8195 | 7.0454 | 5.4268 | 4.8872 | 11.7771 | 2.9028 | 1.0000 | 0.8926 | 0.7690 | 0.7168 | 1.0579 |
| 768 | composite | 2 | 0.7817 | 0.8460 | 1.0129 | 1.0085 | 0.8147 | 0.8807 | 0.8813 | 0.9593 | 1.0000 | 0.8755 | 0.7997 | 0.7247 | 0.9596 |
| 768 | phi4 | 2 | 3.0978 | 3.3790 | 4.0379 | 6.9922 | 5.5945 | 4.2493 | 11.1705 | 2.8753 | 1.0000 | 0.8671 | 0.7957 | 0.7352 | 0.9778 |
| 768 | phi8 | 2 | 2.3550 | 2.5389 | 3.0870 | 7.0256 | 5.6114 | 4.2412 | 11.1692 | 2.8681 | 1.0000 | 0.8721 | 0.7951 | 0.7438 | 1.0005 |
| 768 | s7 | 2 | 5.2445 | 5.6349 | 6.8117 | 7.0063 | 5.5975 | 4.2640 | 11.1759 | 2.8664 | 1.0000 | 0.8614 | 0.7968 | 0.7283 | 0.9537 |
| 1024 | composite | 2 | 0.8368 | 0.9458 | 0.9457 | 1.0051 | 0.9280 | 0.8681 | 0.8669 | 0.9313 | 1.0000 | 0.8538 | 0.9194 | 0.8025 | 0.9155 |
| 1024 | phi4 | 6 | 3.3072 | 3.7981 | 3.7417 | 7.0151 | 6.4421 | 4.2725 | 11.2708 | 2.9086 | 1.0000 | 0.8518 | 0.9184 | 0.8051 | 0.9171 |
| 1024 | phi8 | 6 | 2.4862 | 2.8540 | 2.8132 | 7.0269 | 6.4379 | 4.2810 | 11.2882 | 2.9276 | 1.0000 | 0.8553 | 0.9170 | 0.8029 | 0.9199 |
| 1024 | s7 | 6 | 5.7288 | 6.4548 | 6.5253 | 7.0216 | 6.4351 | 4.2864 | 11.3036 | 2.9380 | 1.0000 | 0.8553 | 0.9182 | 0.8030 | 0.9195 |
| 1536 | composite | 2 | 0.8316 | 0.9303 | 0.9151 | 0.9965 | 0.9249 | 0.8654 | 0.8647 | 0.9256 | 1.0000 | 0.8585 | 0.9221 | 0.8194 | 0.9023 |
| 1536 | phi4 | 2 | 3.3910 | 3.7751 | 3.7118 | 6.9910 | 6.4773 | 4.2082 | 11.2320 | 3.0622 | 1.0000 | 0.8767 | 0.9241 | 0.8363 | 0.9191 |
| 1536 | phi8 | 2 | 2.4907 | 2.8284 | 2.7785 | 6.9965 | 6.4969 | 4.1050 | 11.1194 | 2.9613 | 1.0000 | 0.8561 | 0.9253 | 0.8227 | 0.9187 |
| 1536 | s7 | 2 | 5.7954 | 6.4857 | 6.3825 | 6.9915 | 6.4816 | 4.1372 | 11.1684 | 2.9976 | 1.0000 | 0.8610 | 0.9250 | 0.8236 | 0.9043 |
| 2048 | composite | 2 | 0.8796 | 1.0047 | 0.8836 | 1.0048 | 1.0026 | 0.8592 | 0.8569 | 0.9045 | 1.0000 | 0.8498 | 1.0013 | 0.8718 | 0.8756 |
| 2048 | phi4 | 6 | 3.5081 | 4.0534 | 3.5333 | 7.0261 | 7.0224 | 3.8323 | 10.8736 | 2.8427 | 1.0000 | 0.8468 | 1.0004 | 0.8718 | 0.8785 |
| 2048 | phi8 | 6 | 2.6295 | 3.0399 | 2.6462 | 7.0344 | 7.0197 | 3.8291 | 10.8662 | 2.8495 | 1.0000 | 0.8469 | 1.0011 | 0.8714 | 0.8930 |
| 2048 | s7 | 6 | 6.1081 | 7.0171 | 6.1657 | 7.0186 | 7.0186 | 3.8256 | 10.8516 | 2.8436 | 1.0000 | 0.8458 | 1.0000 | 0.8704 | 0.8767 |
| 3072 | composite | 2 | 0.8184 | 0.9336 | 0.8371 | 1.0042 | 0.9318 | 0.8763 | 0.8764 | 0.8939 | 1.0000 | 0.8699 | 0.9307 | 0.8136 | 0.8369 |
| 3072 | phi4 | 2 | 3.2697 | 3.7550 | 3.3598 | 7.0174 | 6.5344 | 3.2258 | 10.2628 | 2.3986 | 1.0000 | 0.8677 | 0.9320 | 0.8147 | 0.8377 |
| 3072 | phi8 | 2 | 2.4541 | 2.8179 | 2.5176 | 7.0224 | 6.5426 | 3.2226 | 10.2694 | 2.4023 | 1.0000 | 0.8667 | 0.9310 | 0.8139 | 0.8392 |
| 3072 | s7 | 2 | 5.7345 | 6.5655 | 5.8828 | 7.0364 | 6.5602 | 3.2333 | 10.2816 | 2.4143 | 1.0000 | 0.8679 | 0.9357 | 0.8157 | 0.8394 |
| 4096 | composite | 2 | 0.8840 | 1.0025 | 0.8863 | 1.0011 | 1.0016 | 0.8751 | 0.8750 | 0.8902 | 1.0000 | 0.8728 | 1.0009 | 0.8826 | 0.8844 |
| 4096 | phi4 | 6 | 3.5252 | 4.0211 | 3.5407 | 7.0019 | 7.0092 | 3.4186 | 10.4339 | 2.6140 | 1.0000 | 0.8718 | 1.0016 | 0.8804 | 0.8836 |
| 4096 | phi8 | 6 | 2.6447 | 3.0137 | 2.6568 | 7.0126 | 7.0089 | 3.4096 | 10.4250 | 2.6240 | 1.0000 | 0.8719 | 1.0011 | 0.8802 | 0.8847 |
| 4096 | s7 | 6 | 6.1769 | 7.0067 | 6.1993 | 7.0085 | 7.0020 | 3.4048 | 10.4187 | 2.6203 | 1.0000 | 0.8716 | 1.0007 | 0.8815 | 0.8845 |
| 8192 | composite | 2 | 0.8836 | 0.9991 | — | 0.9969 | 0.9995 | 0.8774 | 0.8776 | 0.8839 | 1.0000 | 0.8765 | 0.9982 | 0.8817 | 0.8838 |
| 8192 | phi4 | 4 | 3.5327 | 4.0065 | — | 7.0045 | 6.9938 | 3.2406 | 10.2582 | 2.4735 | 1.0000 | 0.8764 | 0.9987 | 0.8833 | 0.8840 |
| 8192 | phi8 | 4 | 2.6459 | 2.9967 | — | 6.9821 | 6.9887 | 3.2342 | 10.2371 | 2.4675 | 1.0000 | 0.8752 | 0.9962 | 0.8812 | 0.8818 |
| 8192 | s7 | 4 | 6.1826 | 6.9955 | — | 6.9942 | 7.0004 | 3.2303 | 10.2402 | 2.4737 | 1.0000 | 0.8753 | 0.9977 | 0.8814 | 0.8833 |
| 16384 | composite | 2 | 0.8936 | 0.9990 | — | 0.9985 | 0.9994 | 0.8895 | 0.8885 | 0.8917 | 1.0000 | 0.8870 | 0.9993 | 0.8918 | 0.8938 |
| 16384 | phi4 | 2 | 3.5732 | 4.0019 | — | 6.9922 | 6.9997 | 3.3575 | 10.3672 | 2.5201 | 1.0000 | 0.8865 | 1.0006 | 0.8923 | 0.8937 |
| 16384 | phi8 | 2 | 2.6834 | 3.0060 | — | 7.0055 | 7.0080 | 3.3784 | 10.3881 | 2.5210 | 1.0000 | 0.8886 | 1.0011 | 0.8934 | 0.8938 |
| 16384 | s7 | 2 | 6.2485 | 6.9912 | — | 6.9910 | 6.9918 | 3.3732 | 10.3819 | 2.5210 | 1.0000 | 0.8864 | 0.9988 | 0.8914 | 0.8916 |

</details>

<details>
<summary>GMP results by size, class and sign of (5/N)</summary>

The GMP columns have no proved numerical false-pass bound. Cycles are reported in millions and the normalized ratio uses the wide GMP power unit on the same primes.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 512 | phi4 | -1 | 1 | gmp24 | 0.1541 | 0.6013 | 4.4095 |
| 512 | phi4 | -1 | 1 | gmp31 | 0.3973 | 1.5421 | 11.3081 |
| 512 | phi4 | 1 | 1 | gmp24 | 0.1797 | 0.6959 | 5.1498 |
| 512 | phi4 | 1 | 1 | gmp31 | 0.4202 | 1.6226 | 12.0084 |
| 512 | phi8 | -1 | 1 | gmp24 | 0.1553 | 0.6020 | 4.4883 |
| 512 | phi8 | -1 | 1 | gmp31 | 0.3947 | 1.5323 | 11.4244 |
| 512 | phi8 | 1 | 1 | gmp24 | 0.1767 | 0.6847 | 5.1088 |
| 512 | phi8 | 1 | 1 | gmp31 | 0.4193 | 1.6125 | 12.0313 |
| 512 | s7 | -1 | 1 | gmp24 | 0.1513 | 0.5898 | 4.5984 |
| 512 | s7 | -1 | 1 | gmp31 | 0.3802 | 1.4748 | 11.4987 |
| 512 | s7 | 1 | 1 | gmp24 | 0.1790 | 0.6957 | 5.1620 |
| 512 | s7 | 1 | 1 | gmp31 | 0.4200 | 1.6229 | 12.0420 |
| 768 | phi4 | -1 | 1 | gmp24 | 0.3992 | 1.5532 | 4.0007 |
| 768 | phi4 | -1 | 1 | gmp31 | 1.0898 | 4.2393 | 10.9198 |
| 768 | phi4 | 1 | 1 | gmp24 | 0.4520 | 1.7555 | 4.4965 |
| 768 | phi4 | 1 | 1 | gmp31 | 1.1462 | 4.4584 | 11.4197 |
| 768 | phi8 | -1 | 1 | gmp24 | 0.3999 | 1.5531 | 3.9756 |
| 768 | phi8 | -1 | 1 | gmp31 | 1.0959 | 4.2548 | 10.8916 |
| 768 | phi8 | 1 | 1 | gmp24 | 0.4514 | 1.7523 | 4.5082 |
| 768 | phi8 | 1 | 1 | gmp31 | 1.1442 | 4.4498 | 11.4482 |
| 768 | s7 | -1 | 1 | gmp24 | 0.3950 | 1.5379 | 3.9834 |
| 768 | s7 | -1 | 1 | gmp31 | 1.0837 | 4.2115 | 10.9086 |
| 768 | s7 | 1 | 1 | gmp24 | 0.4513 | 1.7534 | 4.5448 |
| 768 | s7 | 1 | 1 | gmp31 | 1.1373 | 4.4151 | 11.4434 |
| 1024 | phi4 | -1 | 3 | gmp24 | 0.7977 | 3.1168 | 4.0575 |
| 1024 | phi4 | -1 | 3 | gmp31 | 2.1846 | 8.4904 | 11.0530 |
| 1024 | phi4 | 1 | 3 | gmp24 | 0.8833 | 3.4497 | 4.4873 |
| 1024 | phi4 | 1 | 3 | gmp31 | 2.2766 | 8.8320 | 11.4885 |
| 1024 | phi8 | -1 | 3 | gmp24 | 0.7983 | 3.1141 | 4.0493 |
| 1024 | phi8 | -1 | 3 | gmp31 | 2.1835 | 8.4940 | 11.0450 |
| 1024 | phi8 | 1 | 3 | gmp24 | 0.8802 | 3.4376 | 4.5149 |
| 1024 | phi8 | 1 | 3 | gmp31 | 2.2617 | 8.7818 | 11.5338 |
| 1024 | s7 | -1 | 3 | gmp24 | 0.8024 | 3.1100 | 4.0753 |
| 1024 | s7 | -1 | 3 | gmp31 | 2.1741 | 8.4753 | 11.1059 |
| 1024 | s7 | 1 | 3 | gmp24 | 0.8860 | 3.4408 | 4.4969 |
| 1024 | s7 | 1 | 3 | gmp31 | 2.2638 | 8.7998 | 11.5007 |
| 1536 | phi4 | -1 | 1 | gmp24 | 2.2528 | 8.8132 | 3.9953 |
| 1536 | phi4 | -1 | 1 | gmp31 | 6.2565 | 24.3037 | 11.0176 |
| 1536 | phi4 | 1 | 1 | gmp24 | 2.4973 | 9.7602 | 4.4209 |
| 1536 | phi4 | 1 | 1 | gmp31 | 6.5143 | 25.2703 | 11.4463 |
| 1536 | phi8 | -1 | 1 | gmp24 | 2.2656 | 8.8727 | 3.8976 |
| 1536 | phi8 | -1 | 1 | gmp31 | 6.3746 | 24.8612 | 10.9211 |
| 1536 | phi8 | 1 | 1 | gmp24 | 2.5599 | 9.9029 | 4.3106 |
| 1536 | phi8 | 1 | 1 | gmp31 | 6.7039 | 25.9969 | 11.3160 |
| 1536 | s7 | -1 | 1 | gmp24 | 2.2661 | 8.7979 | 3.9013 |
| 1536 | s7 | -1 | 1 | gmp31 | 6.2952 | 24.6254 | 10.9197 |
| 1536 | s7 | 1 | 1 | gmp24 | 2.5395 | 9.8466 | 4.3735 |
| 1536 | s7 | 1 | 1 | gmp31 | 6.6712 | 25.7057 | 11.4175 |
| 2048 | phi4 | -1 | 3 | gmp24 | 4.7246 | 18.5778 | 3.6349 |
| 2048 | phi4 | -1 | 3 | gmp31 | 13.9401 | 54.5262 | 10.6685 |
| 2048 | phi4 | 1 | 3 | gmp24 | 5.2457 | 20.5743 | 4.0299 |
| 2048 | phi4 | 1 | 3 | gmp31 | 14.4890 | 56.5621 | 11.0788 |
| 2048 | phi8 | -1 | 3 | gmp24 | 4.7364 | 18.5949 | 3.6375 |
| 2048 | phi8 | -1 | 3 | gmp31 | 13.9910 | 54.5228 | 10.6657 |
| 2048 | phi8 | 1 | 3 | gmp24 | 5.2579 | 20.4998 | 4.0212 |
| 2048 | phi8 | 1 | 3 | gmp31 | 14.4050 | 56.4195 | 11.0672 |
| 2048 | s7 | -1 | 3 | gmp24 | 4.7406 | 18.5635 | 3.6323 |
| 2048 | s7 | -1 | 3 | gmp31 | 13.9403 | 54.5079 | 10.6654 |
| 2048 | s7 | 1 | 3 | gmp24 | 5.2362 | 20.5319 | 4.0190 |
| 2048 | s7 | 1 | 3 | gmp31 | 14.3994 | 56.3901 | 11.0379 |
| 3072 | phi4 | -1 | 1 | gmp24 | 14.3161 | 56.4340 | 3.0561 |
| 3072 | phi4 | -1 | 1 | gmp31 | 47.4132 | 186.5164 | 10.1004 |
| 3072 | phi4 | 1 | 1 | gmp24 | 15.7161 | 62.3696 | 3.3965 |
| 3072 | phi4 | 1 | 1 | gmp31 | 48.9245 | 191.4569 | 10.4262 |
| 3072 | phi8 | -1 | 1 | gmp24 | 14.2657 | 56.4155 | 3.0676 |
| 3072 | phi8 | -1 | 1 | gmp31 | 47.2724 | 186.0210 | 10.1148 |
| 3072 | phi8 | 1 | 1 | gmp24 | 15.7312 | 62.2269 | 3.3774 |
| 3072 | phi8 | 1 | 1 | gmp31 | 48.9727 | 192.0528 | 10.4237 |
| 3072 | s7 | -1 | 1 | gmp24 | 14.2685 | 56.3510 | 3.0766 |
| 3072 | s7 | -1 | 1 | gmp31 | 46.4627 | 185.4651 | 10.1257 |
| 3072 | s7 | 1 | 1 | gmp24 | 15.8324 | 62.4170 | 3.3892 |
| 3072 | s7 | 1 | 1 | gmp31 | 49.0593 | 192.2085 | 10.4367 |
| 4096 | phi4 | -1 | 3 | gmp24 | 29.7405 | 116.9534 | 3.2420 |
| 4096 | phi4 | -1 | 3 | gmp31 | 94.2387 | 370.0304 | 10.2574 |
| 4096 | phi4 | 1 | 3 | gmp24 | 32.8095 | 129.2288 | 3.5958 |
| 4096 | phi4 | 1 | 3 | gmp31 | 97.4208 | 381.3459 | 10.6111 |
| 4096 | phi8 | -1 | 3 | gmp24 | 29.9698 | 117.3838 | 3.2602 |
| 4096 | phi8 | -1 | 3 | gmp31 | 94.4165 | 369.8942 | 10.2734 |
| 4096 | phi8 | 1 | 3 | gmp24 | 32.4213 | 128.3144 | 3.5589 |
| 4096 | phi8 | 1 | 3 | gmp31 | 97.3226 | 381.3255 | 10.5763 |
| 4096 | s7 | -1 | 3 | gmp24 | 29.6933 | 116.6620 | 3.2436 |
| 4096 | s7 | -1 | 3 | gmp31 | 93.8553 | 368.9706 | 10.2585 |
| 4096 | s7 | 1 | 3 | gmp24 | 32.6176 | 128.3797 | 3.5659 |
| 4096 | s7 | 1 | 3 | gmp31 | 97.6721 | 380.8538 | 10.5787 |
| 8192 | phi4 | -1 | 2 | gmp24 | 185.2449 | 717.4296 | 3.0857 |
| 8192 | phi4 | -1 | 2 | gmp31 | 600.8273 | 2350.7681 | 10.1106 |
| 8192 | phi4 | 1 | 2 | gmp24 | 201.1613 | 788.6244 | 3.3957 |
| 8192 | phi4 | 1 | 2 | gmp31 | 617.6810 | 2416.7425 | 10.4060 |
| 8192 | phi8 | -1 | 2 | gmp24 | 183.9620 | 716.2012 | 3.0761 |
| 8192 | phi8 | -1 | 2 | gmp31 | 601.8890 | 2342.9839 | 10.0632 |
| 8192 | phi8 | 1 | 2 | gmp24 | 201.4851 | 789.3270 | 3.3925 |
| 8192 | phi8 | 1 | 2 | gmp31 | 618.1508 | 2422.3640 | 10.4111 |
| 8192 | s7 | -1 | 2 | gmp24 | 184.9637 | 715.7831 | 3.0747 |
| 8192 | s7 | -1 | 2 | gmp31 | 601.9138 | 2345.3015 | 10.0745 |
| 8192 | s7 | 1 | 2 | gmp24 | 200.9456 | 786.0756 | 3.3864 |
| 8192 | s7 | 1 | 2 | gmp31 | 617.4512 | 2415.5784 | 10.4063 |
| 16384 | phi4 | -1 | 1 | gmp24 | 1108.8247 | 4264.7622 | 3.1935 |
| 16384 | phi4 | -1 | 1 | gmp31 | 3514.7676 | 13630.2060 | 10.2066 |
| 16384 | phi4 | 1 | 1 | gmp24 | 1212.4297 | 4709.1456 | 3.5213 |
| 16384 | phi4 | 1 | 1 | gmp31 | 3618.5637 | 14078.9478 | 10.5275 |
| 16384 | phi8 | -1 | 1 | gmp24 | 1106.4294 | 4301.4232 | 3.2233 |
| 16384 | phi8 | -1 | 1 | gmp31 | 3506.0818 | 13655.0106 | 10.2324 |
| 16384 | phi8 | 1 | 1 | gmp24 | 1218.3973 | 4725.1366 | 3.5333 |
| 16384 | phi8 | 1 | 1 | gmp31 | 3628.9329 | 14100.1927 | 10.5436 |
| 16384 | s7 | -1 | 1 | gmp24 | 1112.9442 | 4294.4917 | 3.2186 |
| 16384 | s7 | -1 | 1 | gmp31 | 3510.1858 | 13651.4694 | 10.2313 |
| 16384 | s7 | 1 | 1 | gmp24 | 1211.4453 | 4725.7948 | 3.5272 |
| 16384 | s7 | 1 | 1 | gmp31 | 3638.1471 | 14110.5509 | 10.5318 |

</details>

<details>
<summary>Thread measurements under load, by class and worker count</summary>

Each cell gives median ideal-parallel latency / total process CPU in ms for three primes. The two short schedules use the class-specific GRH bounds above. The wide seven-round baseline uses 1/16384 unconditionally.

| Bits | Class | k | Short gated | Short eager | mr7-neon |
|---:|---|---:|---:|---:|---:|
| 1024 | phi4 | 1 | 0.7100 / 0.7090 | 0.7218 / 0.7220 | 1.3672 / 1.3670 |
| 1024 | phi4 | 2 | 0.5587 / 0.7540 | 0.3824 / 0.7470 | 0.7959 / 1.3970 |
| 1024 | phi4 | 3 | 0.4232 / 0.8220 | 0.4268 / 0.8760 | 0.6361 / 1.4640 |
| 1024 | phi4 | 4 | 0.3924 / 0.7840 | 0.3205 / 0.9290 | 0.4404 / 1.6470 |
| 1024 | phi4 | 7 | 0.3912 / 0.7750 | 0.3156 / 0.9430 | 0.5189 / 1.9970 |
| 1024 | phi8 | 1 | 0.5463 / 0.5460 | 0.5359 / 0.5360 | 1.3736 / 1.3740 |
| 1024 | phi8 | 2 | 0.3744 / 0.5640 | 0.3711 / 0.5610 | 0.8034 / 1.4090 |
| 1024 | phi8 | 3 | 0.3819 / 0.5740 | 0.2660 / 0.7350 | 0.6329 / 1.4760 |
| 1024 | phi8 | 4 | 0.3785 / 0.5730 | 0.2290 / 0.6250 | 0.4702 / 1.7280 |
| 1024 | phi8 | 7 | 0.3807 / 0.5680 | 0.2085 / 0.5970 | 0.4174 / 2.0150 |
| 1024 | s7 | 1 | 1.1953 / 1.1960 | 1.1832 / 1.1840 | 1.3290 / 1.3290 |
| 1024 | s7 | 2 | 0.7001 / 1.2230 | 0.6919 / 1.2130 | 0.7763 / 1.3620 |
| 1024 | s7 | 3 | 0.5421 / 1.2510 | 0.5795 / 1.3570 | 0.6017 / 1.3960 |
| 1024 | s7 | 4 | 0.5547 / 1.4010 | 0.4217 / 1.5200 | 0.4788 / 1.6800 |
| 1024 | s7 | 7 | 0.5166 / 1.6710 | 0.4030 / 1.7260 | 0.4874 / 2.1350 |
| 2048 | phi4 | 1 | 4.7802 / 4.7810 | 4.8309 / 4.8320 | 9.8175 / 9.8180 |
| 2048 | phi4 | 2 | 3.6613 / 4.9390 | 2.4293 / 4.8390 | 5.7100 / 9.9580 |
| 2048 | phi4 | 3 | 2.5165 / 5.0020 | 2.4645 / 4.9650 | 4.1535 / 9.7170 |
| 2048 | phi4 | 4 | 2.5188 / 5.0300 | 2.0479 / 5.7250 | 3.1381 / 11.5100 |
| 2048 | phi4 | 7 | 2.5079 / 4.9660 | 2.0223 / 5.6820 | 2.9228 / 14.1060 |
| 2048 | phi8 | 1 | 3.6138 / 3.6150 | 3.6019 / 3.6040 | 9.6107 / 9.6110 |
| 2048 | phi8 | 2 | 2.4198 / 3.6240 | 2.4147 / 3.6270 | 5.4946 / 9.6150 |
| 2048 | phi8 | 3 | 2.4244 / 3.6350 | 1.2849 / 3.7700 | 4.1446 / 9.6580 |
| 2048 | phi8 | 4 | 2.4372 / 3.6470 | 1.2403 / 3.6680 | 3.2224 / 11.5480 |
| 2048 | phi8 | 7 | 2.4273 / 3.6400 | 1.2336 / 3.6480 | 2.9870 / 12.9220 |
| 2048 | s7 | 1 | 8.4221 / 8.4230 | 8.3906 / 8.3910 | 9.9086 / 9.9090 |
| 2048 | s7 | 2 | 4.8247 / 8.4290 | 4.8098 / 8.4230 | 5.5760 / 9.7350 |
| 2048 | s7 | 3 | 3.7386 / 8.7070 | 3.7865 / 8.8510 | 4.1517 / 9.6540 |
| 2048 | s7 | 4 | 3.7407 / 9.5190 | 2.8511 / 10.0920 | 2.8993 / 11.4380 |
| 2048 | s7 | 7 | 3.3299 / 11.2670 | 2.5919 / 12.2860 | 2.9777 / 13.8200 |
| 4096 | phi4 | 1 | 34.1868 / 34.1880 | 34.4183 / 34.4190 | 69.0317 / 69.0320 |
| 4096 | phi4 | 2 | 27.8985 / 36.6620 | 19.1663 / 36.6120 | 40.4392 / 70.2720 |
| 4096 | phi4 | 3 | 18.3311 / 35.8680 | 18.8799 / 35.9800 | 30.2908 / 69.8940 |
| 4096 | phi4 | 4 | 17.7723 / 34.6540 | 13.7358 / 39.9830 | 20.2564 / 76.0350 |
| 4096 | phi4 | 7 | 18.3355 / 35.8730 | 13.5745 / 39.7210 | 16.1734 / 88.8320 |
| 4096 | phi8 | 1 | 26.1743 / 26.1750 | 26.1558 / 26.1570 | 68.8772 / 68.8770 |
| 4096 | phi8 | 2 | 17.9882 / 26.5760 | 19.1940 / 27.9340 | 40.8244 / 70.6190 |
| 4096 | phi8 | 3 | 18.3808 / 27.1300 | 9.6816 / 27.3340 | 30.3482 / 70.1540 |
| 4096 | phi8 | 4 | 17.7215 / 26.1840 | 9.3225 / 26.2880 | 22.5046 / 76.0180 |
| 4096 | phi8 | 7 | 17.9167 / 26.6150 | 9.3205 / 26.5730 | 16.1366 / 90.7910 |
| 4096 | s7 | 1 | 59.6869 / 59.6880 | 60.2143 / 60.2150 | 69.8430 / 69.8450 |
| 4096 | s7 | 2 | 37.5489 / 64.0770 | 38.3811 / 64.6000 | 40.4524 / 70.2220 |
| 4096 | s7 | 3 | 27.9385 / 62.9730 | 28.4505 / 62.8140 | 30.4262 / 70.1630 |
| 4096 | s7 | 4 | 27.9749 / 68.4630 | 18.7063 / 65.7190 | 21.9485 / 81.6770 |
| 4096 | s7 | 7 | 23.1923 / 78.2270 | 14.8365 / 81.8200 | 16.1734 / 91.4050 |

</details>

<details>
<summary>Extremal acceptance counts and pointwise 99% intervals</summary>

Trials at each stage are decisions which reached it. The reference rate in this table is the exact uniform-unit rate. Each input and law starts with two million decisions. Finite-input wide-law rates appear in the [stage CSV](bench/results-2b1/correctness/stages.csv).

| N | Branch | Law | Stage | Passes / trials | 99% interval | Unit rate | Comparison |
|---:|---|---|---:|---:|---|---|---|
| 18473200051539750301 | Phi4 | short | 1 | 500,315 / 2,000,000 | 0.249369–0.250947 | 1/4 | inside |
| 18473200051539750301 | Phi4 | short | 2 | 31,255 / 500,315 | 0.061593–0.063357 | 1/16 | inside |
| 18473200051539750301 | Phi4 | short | 3 | 1,962 / 31,255 | 0.059291–0.066391 | 1/16 | inside |
| 18473200051539750301 | Phi4 | short | 4 | 131 / 1,962 | 0.053065–0.082620 | 1/16 | inside |
| 18473200051539750301 | Phi4 | wide | 1 | 500,426 / 2,000,000 | 0.249424–0.251003 | 1/4 | inside |
| 18473200051539750301 | Phi4 | wide | 2 | 31,381 / 500,426 | 0.061829–0.063597 | 1/16 | inside |
| 18473200051539750301 | Phi4 | wide | 3 | 1,926 / 31,381 | 0.057936–0.064948 | 1/16 | inside |
| 18473200051539750301 | Phi4 | wide | 4 | 121 / 1,926 | 0.049420–0.078439 | 1/16 | inside |
| 18489870545298309541 | Phi4 | short | 1 | 499,403 / 2,000,000 | 0.248913–0.250491 | 1/4 | inside |
| 18489870545298309541 | Phi4 | short | 2 | 31,432 / 499,403 | 0.062057–0.063830 | 1/16 | inside |
| 18489870545298309541 | Phi4 | short | 3 | 1,940 / 31,432 | 0.058275–0.065300 | 1/16 | inside |
| 18489870545298309541 | Phi4 | short | 4 | 107 / 1,940 | 0.042653–0.069892 | 1/16 | inside |
| 18489870545298309541 | Phi4 | wide | 1 | 500,210 / 2,000,000 | 0.249317–0.250895 | 1/4 | inside |
| 18489870545298309541 | Phi4 | wide | 2 | 31,106 / 500,210 | 0.061310–0.063071 | 1/16 | inside |
| 18489870545298309541 | Phi4 | wide | 3 | 1,887 / 31,106 | 0.057229–0.064234 | 1/16 | inside |
| 18489870545298309541 | Phi4 | wide | 4 | 108 / 1,887 | 0.044328–0.072427 | 1/16 | inside |
| 18545653312514070157 | Phi4 | short | 1 | 499,819 / 2,000,000 | 0.249121–0.250699 | 1/4 | inside |
| 18545653312514070157 | Phi4 | short | 2 | 31,473 / 499,819 | 0.062087–0.063859 | 1/16 | inside |
| 18545653312514070157 | Phi4 | short | 3 | 1,934 / 31,473 | 0.058013–0.065019 | 1/16 | inside |
| 18545653312514070157 | Phi4 | short | 4 | 118 / 1,934 | 0.047832–0.076406 | 1/16 | inside |
| 18545653312514070157 | Phi4 | wide | 1 | 498,764 / 2,000,000 | 0.248594–0.250171 | 1/4 | inside |
| 18545653312514070157 | Phi4 | wide | 2 | 31,131 / 498,764 | 0.061537–0.063304 | 1/16 | inside |
| 18545653312514070157 | Phi4 | wide | 3 | 1,924 / 31,131 | 0.058339–0.065402 | 1/16 | inside |
| 18545653312514070157 | Phi4 | wide | 4 | 123 / 1,924 | 0.050399–0.079666 | 1/16 | inside |
| 18572076182116041841 | Phi8 | short | 1 | 499,963 / 2,000,000 | 0.249193–0.250771 | 1/4 | inside |
| 18572076182116041841 | Phi8 | short | 2 | 7,786 / 499,963 | 0.015126–0.016030 | 1/64 | inside |
| 18572076182116041841 | Phi8 | short | 3 | 110 / 7,786 | 0.010916–0.017948 | 1/64 | inside |
| 18572076182116041841 | Phi8 | wide | 1 | 499,759 / 2,000,000 | 0.249091–0.250669 | 1/4 | inside |
| 18572076182116041841 | Phi8 | wide | 2 | 7,657 / 499,759 | 0.014877–0.015775 | 1/64 | inside |
| 18572076182116041841 | Phi8 | wide | 3 | 134 / 7,657 | 0.013876–0.021738 | 1/64 | inside |
| 20174599212058811521 | Phi8 | short | 1 | 500,297 / 2,000,000 | 0.249360–0.250938 | 1/4 | inside |
| 20174599212058811521 | Phi8 | short | 2 | 7,780 / 500,297 | 0.015104–0.016007 | 1/64 | inside |
| 20174599212058811521 | Phi8 | short | 3 | 101 / 7,780 | 0.009911–0.016664 | 1/64 | inside |
| 20174599212058811521 | Phi8 | wide | 1 | 499,156 / 2,000,000 | 0.248790–0.250367 | 1/4 | inside |
| 20174599212058811521 | Phi8 | wide | 2 | 7,835 / 499,156 | 0.015247–0.016155 | 1/64 | inside |
| 20174599212058811521 | Phi8 | wide | 3 | 125 / 7,835 | 0.012539–0.019971 | 1/64 | inside |
| 20906854617133152361 | Phi8 | short | 1 | 500,554 / 2,000,000 | 0.249488–0.251067 | 1/4 | inside |
| 20906854617133152361 | Phi8 | short | 2 | 7,935 / 500,554 | 0.015401–0.016313 | 1/64 | inside |
| 20906854617133152361 | Phi8 | short | 3 | 107 / 7,935 | 0.010379–0.017188 | 1/64 | inside |
| 20906854617133152361 | Phi8 | wide | 1 | 498,919 / 2,000,000 | 0.248672–0.250248 | 1/4 | inside |
| 20906854617133152361 | Phi8 | wide | 2 | 7,756 / 498,919 | 0.015098–0.016002 | 1/64 | inside |
| 20906854617133152361 | Phi8 | wide | 3 | 129 / 7,756 | 0.013125–0.020746 | 1/64 | inside |
| 18482222789491348291 | S7 | short | 1 | 500,127 / 2,000,000 | 0.249275–0.250853 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 2 | 124,744 / 500,127 | 0.247850–0.251004 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 3 | 31,316 / 124,744 | 0.247885–0.254218 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 4 | 7,818 / 31,316 | 0.243371–0.256002 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 5 | 1,934 / 7,818 | 0.234901–0.260164 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 6 | 478 / 1,934 | 0.222283–0.273289 | 1/4 | inside |
| 18482222789491348291 | S7 | short | 7 | 120 / 478 | 0.201627–0.305533 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 1 | 500,979 / 2,000,000 | 0.249701–0.251280 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 2 | 125,619 / 500,979 | 0.249171–0.252328 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 3 | 31,459 / 125,619 | 0.247289–0.253594 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 4 | 7,802 / 31,459 | 0.241756–0.254331 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 5 | 1,917 / 7,802 | 0.233247–0.258478 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 6 | 478 / 1,917 | 0.224286–0.275669 | 1/4 | inside |
| 18482222789491348291 | S7 | wide | 7 | 120 / 478 | 0.201627–0.305533 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 1 | 499,437 / 2,000,000 | 0.248930–0.250508 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 2 | 125,020 / 499,437 | 0.248744–0.251904 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 3 | 31,157 / 125,020 | 0.246071–0.252381 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 4 | 7,699 / 31,157 | 0.240832–0.253452 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 5 | 1,872 / 7,699 | 0.230653–0.255964 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 6 | 516 / 1,872 | 0.249374–0.303063 | 1/4 | inside |
| 18544244232165345091 | S7 | short | 7 | 119 / 516 | 0.184575–0.281746 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 1 | 499,703 / 2,000,000 | 0.249063–0.250641 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 2 | 125,451 / 499,703 | 0.249472–0.252635 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 3 | 31,577 / 125,451 | 0.248557–0.254877 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 4 | 7,976 / 31,577 | 0.246313–0.258940 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 5 | 1,978 / 7,976 | 0.235630–0.260661 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 6 | 515 / 1,978 | 0.235300–0.286595 | 1/4 | inside |
| 18544244232165345091 | S7 | wide | 7 | 128 / 515 | 0.201053–0.300783 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 1 | 500,370 / 2,000,000 | 0.249396–0.250975 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 2 | 125,392 / 500,370 | 0.249022–0.252180 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 3 | 31,117 / 125,392 | 0.245021–0.251313 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 4 | 7,806 / 31,117 | 0.244552–0.257244 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 5 | 1,943 / 7,806 | 0.236398–0.261732 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 6 | 513 / 1,943 | 0.238615–0.290604 | 1/4 | inside |
| 18615464349840115759 | S7 | short | 7 | 132 / 513 | 0.209085–0.310135 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 1 | 500,169 / 2,000,000 | 0.249296–0.250874 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 2 | 125,470 / 500,169 | 0.249278–0.252437 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 3 | 31,451 / 125,470 | 0.247519–0.253831 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 4 | 7,881 / 31,451 | 0.244308–0.256928 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 5 | 1,923 / 7,881 | 0.231637–0.256683 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 6 | 497 / 1,923 | 0.233103–0.285008 | 1/4 | inside |
| 18615464349840115759 | S7 | wide | 7 | 135 / 497 | 0.221645–0.326082 | 1/4 | inside |

</details>

<details>
<summary>Sampling and one-symbol CPU cost (µs)</summary>

Each row covers 10,000 retained bases on one certified prime. Sampling includes rejected proposals. One-symbol timings use preselected operands. The batch mean divides a single interval by 10,000 evaluations.

| Bits | Class | Base law | Retained mean | Retained median | Symbol mean | Symbol median | Symbol batch mean | Clock pair mean |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 512 | phi4 | short | 4.6257 | 3.3750 | 0.2104 | 0.2080 | 0.1036 | 0.1048 |
| 512 | phi4 | wide | 4.4157 | 3.8750 | 2.2002 | 2.1250 | 2.2121 | 0.1058 |
| 512 | phi8 | short | 5.2000 | 3.6250 | 0.2311 | 0.2080 | 0.1053 | 0.1156 |
| 512 | phi8 | wide | 5.0911 | 4.1250 | 2.4741 | 2.1670 | 2.0328 | 0.1271 |
| 512 | s7 | short | 2.4411 | 1.7500 | 0.2221 | 0.2080 | 0.1033 | 0.1105 |
| 512 | s7 | wide | 0.2545 | 0.1670 | 2.2483 | 2.1250 | 2.0203 | 0.1101 |
| 768 | phi4 | short | 4.6174 | 3.3750 | 0.2158 | 0.2080 | 0.1128 | 0.1022 |
| 768 | phi4 | wide | 6.7141 | 6.2090 | 3.2908 | 3.2500 | 3.1820 | 0.1003 |
| 768 | phi8 | short | 5.0690 | 3.6250 | 0.2363 | 0.2080 | 0.1141 | 0.1137 |
| 768 | phi8 | wide | 6.6724 | 5.0000 | 3.3117 | 3.2910 | 3.3267 | 0.1011 |
| 768 | s7 | short | 2.3786 | 1.7500 | 0.2339 | 0.2080 | 0.1129 | 0.1079 |
| 768 | s7 | wide | 0.2473 | 0.1670 | 3.7696 | 3.3330 | 3.3147 | 0.1243 |
| 1024 | phi4 | short | 4.9530 | 3.5420 | 0.2405 | 0.2090 | 0.1175 | 0.1111 |
| 1024 | phi4 | wide | 9.5271 | 8.7090 | 4.6519 | 4.4580 | 4.4486 | 0.1076 |
| 1024 | phi8 | short | 5.1851 | 3.6670 | 0.2534 | 0.2090 | 0.1231 | 0.1156 |
| 1024 | phi8 | wide | 9.0891 | 8.4160 | 4.4524 | 4.4170 | 4.6559 | 0.1002 |
| 1024 | s7 | short | 2.2494 | 1.7080 | 0.2277 | 0.2090 | 0.1227 | 0.1024 |
| 1024 | s7 | wide | 0.2709 | 0.1670 | 4.6121 | 4.4170 | 4.7556 | 0.1061 |
| 1536 | phi4 | short | 4.8437 | 3.5000 | 0.2479 | 0.2500 | 0.1515 | 0.1035 |
| 1536 | phi4 | wide | 14.4438 | 13.0000 | 7.1869 | 6.9580 | 7.2326 | 0.1047 |
| 1536 | phi8 | short | 5.3828 | 3.7090 | 0.2794 | 0.2500 | 0.1415 | 0.1232 |
| 1536 | phi8 | wide | 14.5351 | 13.0420 | 7.2100 | 6.9170 | 6.9188 | 0.1061 |
| 1536 | s7 | short | 2.1720 | 1.6670 | 0.2403 | 0.2500 | 0.1410 | 0.0990 |
| 1536 | s7 | wide | 0.2319 | 0.1670 | 6.9000 | 6.9170 | 7.5098 | 0.0998 |
| 2048 | phi4 | short | 4.8835 | 3.5420 | 0.2746 | 0.2500 | 0.2545 | 0.1070 |
| 2048 | phi4 | wide | 19.7596 | 14.7920 | 9.7506 | 9.4170 | 10.0560 | 0.1048 |
| 2048 | phi8 | short | 4.8151 | 3.5205 | 0.2740 | 0.2500 | 0.1606 | 0.1070 |
| 2048 | phi8 | wide | 19.9582 | 17.8330 | 9.7866 | 9.4160 | 9.9505 | 0.1067 |
| 2048 | s7 | short | 2.3157 | 1.7090 | 0.2780 | 0.2500 | 0.1604 | 0.1087 |
| 2048 | s7 | wide | 0.2878 | 0.1670 | 9.7252 | 9.3750 | 10.0259 | 0.1052 |
| 3072 | phi4 | short | 4.8992 | 3.4590 | 0.2538 | 0.2500 | 0.1382 | 0.1085 |
| 3072 | phi4 | wide | 31.2119 | 28.1045 | 15.4758 | 14.7500 | 15.0138 | 0.1061 |
| 3072 | phi8 | short | 4.8715 | 3.5000 | 0.2542 | 0.2500 | 0.1379 | 0.1079 |
| 3072 | phi8 | wide | 31.3019 | 28.2500 | 15.4051 | 14.7500 | 15.6619 | 0.1060 |
| 3072 | s7 | short | 2.4424 | 1.7910 | 0.2655 | 0.2500 | 0.2099 | 0.1107 |
| 3072 | s7 | wide | 0.3797 | 0.2080 | 15.6576 | 14.7910 | 15.2134 | 0.1071 |
| 4096 | phi4 | short | 4.8939 | 3.5840 | 0.2628 | 0.2500 | 0.1487 | 0.1075 |
| 4096 | phi4 | wide | 43.7034 | 37.2705 | 21.6941 | 20.4160 | 21.3714 | 0.1080 |
| 4096 | phi8 | short | 4.8371 | 3.5000 | 0.2648 | 0.2500 | 0.1499 | 0.1054 |
| 4096 | phi8 | wide | 43.0058 | 36.8330 | 21.2849 | 20.3750 | 21.7484 | 0.1060 |
| 4096 | s7 | short | 2.3051 | 1.7500 | 0.2546 | 0.2500 | 0.1504 | 0.1032 |
| 4096 | s7 | wide | 0.4484 | 0.2500 | 21.4074 | 20.3750 | 22.6862 | 0.1075 |
| 8192 | phi4 | short | 4.7646 | 3.5000 | 0.2951 | 0.2500 | 0.1903 | 0.1020 |
| 8192 | phi4 | wide | 99.8598 | 90.0420 | 49.4300 | 46.7910 | 49.7207 | 0.1062 |
| 8192 | phi8 | short | 4.7970 | 3.5420 | 0.2988 | 0.2500 | 0.1901 | 0.1025 |
| 8192 | phi8 | wide | 100.7541 | 92.9580 | 49.6974 | 46.7500 | 50.0734 | 0.1061 |
| 8192 | s7 | short | 2.3432 | 1.7910 | 0.2974 | 0.2500 | 0.1826 | 0.1030 |
| 8192 | s7 | wide | 0.7510 | 0.3330 | 50.8287 | 46.7500 | 49.9157 | 0.1085 |
| 16384 | phi4 | short | 5.2032 | 3.7500 | 0.4052 | 0.3340 | 0.2740 | 0.1081 |
| 16384 | phi4 | wide | 257.2139 | 229.0420 | 127.4545 | 118.5410 | 127.7255 | 0.1070 |
| 16384 | phi8 | short | 5.2543 | 3.7920 | 0.4052 | 0.3330 | 0.2730 | 0.1084 |
| 16384 | phi8 | wide | 256.7817 | 231.2080 | 126.7055 | 118.5840 | 125.9474 | 0.1069 |
| 16384 | s7 | short | 2.5735 | 1.9170 | 0.4123 | 0.3340 | 0.2904 | 0.1096 |
| 16384 | s7 | wide | 1.1698 | 1.3330 | 125.0800 | 118.5420 | 126.8989 | 0.1053 |

</details>
