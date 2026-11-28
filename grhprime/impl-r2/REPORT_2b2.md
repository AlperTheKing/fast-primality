# Round 2b-2

The combined program is the default. Across nine sizes, all 27 calibrated selections were also the fastest bounded independent method on the corresponding prime cohort in the final scalar run. On 16384-bit primes, the combined decision took 2.681 wide-GMP units for N ≡ 1 mod 8, 3.133 for N ≡ 5 mod 8, and 3.114 for N ≡ 3 mod 4. The final executable produced 42,720 scalar observations and 1,080 threaded decisions. The release correctness runs accepted all 38,760 certified-prime decisions and rejected all 2,700 certified-composite decisions in the vector and timing-corpus checks. A separate 18-million-decision study on deliberately extremal composites recorded 738 probable-prime verdicts. [Final verification](bench/results-2b2/build/verification.json) · [Scalar measurements](bench/results-2b2/single/tables.md) · [Extremal counts](bench/results-2b2/correctness/extremal.md)

The independent vector verifier accepted all 127 records and reproduced 1,005 integer certificates and three library proofs, with zero failures. The command was `python3 -B -u ../bench/vectors/verify_vectors.py > bench/results-2b2/correctness/certificates.log`. [Verifier output](bench/results-2b2/correctness/certificates.log)

The deterministic proof requirement from round 2b-1 is closed by the revised scope. All 28 required proof calls accepted, covering the 1024-bit primes, one 2048-bit prime and the regression prime. The remainder of the former matrix is out of scope. The 16384-bit stratum alone was estimated at 31 CPU-years. [Proof counts](bench/results-2b1/correctness/proof-counts.csv) · [Work projection](bench/results-2b1/correctness/deterministic-work.csv)

## Implementations and reference checks

SQFT3 runs the common exact and composite screens, chooses the least eligible parameter and starts MR2 with a one-word power. It draws both coefficients of the ring element independently from the buffered operating-system word source (`arc4random_buf`) using rejection sampling. A zero symbol rejects. The long power uses the vendored quadratic squaring and multiplication with reusable scratch. The cubing chain and cross-multiplied third-root checks need no inversion. At c = −1 the kernel obtains the scalar coefficient as ad−be with signed subtraction in the unreduced layer. This preserves the positive M1 sign in the corrected three-product identity M3 + M1 + (N²−M2). With two workers, the caller draws the ring element and computes the chain while the other lane runs MR2. The final comparisons use the completed anchor. A passing decision reports the unrefereed bound 16/331776. [Implementation](src/sqft3.rs) · [Sampler](src/sampler.rs) · [Quadratic arithmetic](vendor/neon-kernel-r2/src/quad.rs)

The long-power sweep compared widths four through eight, with three interleaved repetitions on a prime from each class at each measured size. The chosen widths, in ascending size order, were 5, 5, 6, 7, 7, 7, 7, 8 and 8. The criterion was the sum of the three per-class minimum CPU times. [All 405 readings](bench/results-2b2/sqft3/windows.log) · [Sweep implementation](src/sqft3/validation.rs)

RQFT applies trial division through 50000 and the square check before it draws a pair. It retains the factor exit on the linear coefficient, checks both symbols, and uses the norm-one ladder on the vendored scalar Montgomery operations. For inputs congruent to one modulo four it checks the first candidate power before squaring. A qualifying pair that passes all three checks, or exhaustion of the allowed pair search, leads to an independent strong round with a uniform base in [1, N−1]. A passing decision reports the refereed bound 1/30840. The zero exponent in the scalar power at N = 2^64 + 1 has its own regression. [Implementation](src/rqft.rs) · [Edge cases](src/rqft/verification.rs)

The SQFT3 replay matched all 264 round vectors and all 100,000 complete reference decisions. Both parameter rules were exercised, and 10,000 inputs used a multi-limb modulus. The RQFT replay matched all 318 vectors, including 924 reported ring coefficients, and all 100,000 complete decisions. It exercised 74,215 multi-limb ladder evaluations. Of the passing quadratic iterations, 4,314 then failed the independent strong round. The supplied references generated the random streams for replay. The public decision path uses the operating system. [SQFT3 vectors](bench/results-2b2/sqft3/vectors.log) · [SQFT3 decisions and draws](bench/results-2b2/sqft3/reference.json) · [SQFT3 replay](bench/results-2b2/sqft3/decisions.log) · [RQFT counts](bench/results-2b2/correctness/rqft/reference.json) · [RQFT replay](bench/results-2b2/correctness/rqft/replay.log)

The extra RQFT per-pair test compared all 573,800 pairs across all 75 odd moduli from 3 through 151. It bypassed trial division to exercise the pair checks and non-field arithmetic, including 226,336 factor exits and 28 rejections at the last ring check. All 327,992 nonnull coefficient observations agreed. [Oracle inputs](bench/results-2b2/correctness/rqft/exhaustive-reference.json) · [Replay](bench/results-2b2/correctness/rqft/exhaustive.log)

For SQFT3 the round count conditions on norm symbol −1 with the initial third root equal to one. The two small cases enumerated both local rings and replayed every eligible element surviving conjugacy. The larger cases counted products of local classes with identical signs, eighth powers and cubic order. Every class used a literal reference representative, and the 143,432 point or weighted replays agreed with the implementation. Two inputs fail MR2, so their nonzero round counts below use a compatible eighth-root anchor supplied to the round in isolation. [Counts and anchors](bench/results-2b2/sqft3/counts.json) · [Enumeration](bench/results-2b2/sqft3/counts.py) · [Kernel replay](bench/results-2b2/sqft3/counts.log)

| N | c | MR2 | Accepted round elements | Elements with norm symbol −1 |
|---:|---:|---|---:|---:|
| 59,291 | −1 | rejects | 4,900 | 1,745,184,000 |
| 104,653 | 2 | passes | 7,220 | 5,452,081,920 |
| 626,459 | −1 | rejects | 550,564 | 196,088,874,240 |
| 1,272,721 | 11 | passes | 968,000 | 809,588,736,000 |

## Combined program

The calibration measured 4,800 full decisions across the 96 benchmark primes. Each class and size chose the smaller mean of the per-input minimum cycle counts for the eligible short procedure and SQFT3. The dispatcher embeds the resulting 27 choices. Exact word decisions and the even screen still run first. For intermediate sizes the implementation uses the nearest measured bit width, with ties assigned to the smaller width. Widths below the measured range use 512, and widths above it use 16384 through the 131072-bit short-bound limit. Beyond that limit the program selects SQFT3. These extensions are routing rules. Only the nine requested sizes were timed. [Calibration measurements](bench/results-2b2/calibration/candidate_means.csv) · [Embedded dispatch table](bench/results-2b2/single/dispatch.csv) · [Routing](src/best.rs)

| Measured bits | N ≡ 1 mod 8 | N ≡ 5 mod 8 | N ≡ 3 mod 4 |
|---|---|---|---|
| 512, 768, 1024 | Phi8 short | Phi4 short | SQFT3 |
| 1536, 2048, 3072, 4096, 8192, 16384 | Phi8 short | SQFT3 | SQFT3 |

The default changed after calibration. The combined program enforces the selected kernel and base law, honors the worker count and schedule, and returns the selected procedure alongside the actual outcome branch. Probable-prime decisions report the selected bound. The short procedures carry the GRH basis, SQFT3 identifies the unrefereed source, and RQFT plus one strong round identifies the refereed basis. The two quadratic procedures also report the exact fraction, with the binary64 number rounded conservatively upwards. [Decision and JSON code](src/lib.rs) · [Bounds](src/constants.rs)

## Single-thread campaign

The independent final measurement reproduced the calibration winner in all 27 prime cells. Phi8 short won nine, Phi4 short won three, and SQFT3 won fifteen. Including RQFT plus a strong round, the wide procedures, and both seven-round baselines in the comparison gave the same winners on these primes. The closest calibration cell, 1536-bit inputs congruent to five modulo eight, again favored SQFT3 in the final campaign. The final mean minima were 7,404,777.5 cycles for SQFT3 and 7,467,864.5 for Phi4 short. On the composite cohort SQFT3 won eight sizes, while the short procedure won at 1536 bits. [Calibration](bench/results-2b2/calibration/candidate_means.csv) · [Final candidates](bench/results-2b2/single/candidate_means.csv) · [Winner ratios](bench/results-2b2/single/winner_ratios.csv)

The one pinned executable ran all 96 certified primes and 18 composites. Each shuffled block interleaved ten complete decision methods with five arithmetic units. There were 32 blocks per size through 2048 bits and 16 above, rotating through 16 stack offsets. Each input contributed its minimum CPU time and minimum cycles separately, then each class averaged those minima with equal input weights. The unit denominator is the class mean of the minimum cycles for one wide-base GMP power with exponent (N−1)/2. The raw runs also retain instructions and the median of per-offset minima. All 42,720 observations and 1,710 per-input minima were verified. The one-minute load was 3.325 at launch and 5.832 at completion. Independent arithmetic work is identified in the launch record. [Timing manifest](bench/results-2b2/single/manifest.json) · [Per-input minima](bench/results-2b2/single/summary.csv) · [All timing tables](bench/results-2b2/single/tables.md)

Each cell below gives the measured cycle ratio for the combined decision. The conditional short bounds are 6.15243506890e−5 for Phi8 and 6.12169926379e−5 for Phi4. SQFT3 carries 16/331776. The sign split for both GMP columns, CPU milliseconds, cycles, other methods, units and pairwise ratios appear in the detailed tables.

| Bits | N ≡ 1 mod 8 | N ≡ 5 mod 8 | N ≡ 3 mod 4 |
|---:|---:|---:|---:|
| 512 | 2.4137 | 3.1891 | 3.2785 |
| 768 | 2.3380 | 3.0873 | 3.0681 |
| 1024 | 2.4836 | 3.2967 | 3.4475 |
| 1536 | 2.4903 | 3.3406 | 3.2386 |
| 2048 | 2.6294 | 3.4378 | 3.3677 |
| 3072 | 2.4570 | 2.9267 | 2.8828 |
| 4096 | 2.6444 | 3.1532 | 3.1174 |
| 8192 | 2.6616 | 3.1588 | 3.1392 |
| 16384 | 2.6809 | 3.1332 | 3.1144 |

## Thread campaign

All 1,080 prime decisions passed. The run covered three primes per class at 1024, 2048, 4096 and 8192 bits, six method/schedule combinations, and requested worker counts 1, 2, 3, 4 and 7. SQFT3 used two lanes whenever two or more were available. The final executable was the same one used in the scalar campaign. The one-minute load at preflight was 3.429, and the observed range bracketing individual visits was 3.253–3.662. The sandbox denied the requested `ps` command. One-second process CPU deltas from the native process interface matched 585 readable processes across both snapshots and found one above 50%, PID 2946 at 100.096%. The fallback cannot account for processes whose counters were unreadable. [Preflight, commands and execution record](bench/results-2b2/threads/manifest.json) · [Snapshot implementation](bench/process_snapshot.py)

The raw data give wall time, total process CPU, each worker's CPU and the serial CPU. The reported critical path is the sum of the serial part and the longest worker. Each table cell summarizes three independent primes. [Individual decisions](bench/results-2b2/threads/decisions.csv) · [Thread tables](bench/results-2b2/threads/tables.md)

## Final-program correctness

The release passed 31 routine tests. Thirteen extended tests have separate entry points. The final test executable reran the SQFT3 vectors, differential decisions and exact counts, plus the RQFT mixed and exhaustive replays. Those five checks passed. The three new methods each agreed with the independent GMP call on 100,000 seeded odd inputs at each of 768, 1024 and 2048 bits. This is 900,000 comparisons on 300,000 distinct inputs. At those widths GMP returned positive on 382, 294 and 147 inputs respectively. [Release tests](bench/results-2b2/build/test.log) · [Random comparisons](bench/results-2b2/correctness/random.log) · [Final replay commands](bench/results-2b2/correctness/run.sh)

The vector campaign made 35,646 decisions on all 127 records. Each new method ran both requested base and kernel selectors with one gated worker, three gated workers and three eager workers. SQFT3 and RQFT use their specified kernel and sampling laws. The combined method enforces its measured route. The additional option combinations exercise the public interface. Each new method accepted 20 times per prime and configuration through 4096 bits. Above that width it accepted 20 times in the single-worker short/Neon configuration and three times in each of the other eleven. The 2924-bit regression prime was accepted on all 240 decisions by each new method. Each of the six established probabilistic or library methods was also called once on every record on this release. Their full prior matrices and the 28 scoped proof scans are archived in round 2b-1. [Vector configuration and rejection records](bench/results-2b2/correctness/vectors.tsv) · [Vector run manifest](bench/results-2b2/correctness/vectors-manifest.json) · [Coverage by size](bench/results-2b2/correctness/coverage.csv) · [Prior matrix](bench/results-2b1/correctness/coverage.json)

On the separate timing corpus, each new method accepted every one of the 96 primes in 20 independent decisions and rejected each of its 18 certified composites. Across both datasets there were zero rejected primes and zero accepted certified composites. The following counts keep the two datasets separate. [Corpus records](bench/results-2b2/correctness/corpus.tsv) · [Final checks](bench/results-2b2/build/verification.json)

| Source | Method | Prime inputs accepted / decisions | Composite inputs rejected / decisions |
|---|---|---:|---:|
| corpus | best | 1,920 / 1,920 | 18 / 18 |
| corpus | rqft | 1,920 / 1,920 | 18 / 18 |
| corpus | sqft3 | 1,920 / 1,920 | 18 / 18 |
| vectors | best | 10,872 / 10,872 | 756 / 756 |
| vectors | flint | 64 / 64 | 63 / 63 |
| vectors | gmp24 | 64 / 64 | 63 / 63 |
| vectors | gmp31 | 64 / 64 | 63 / 63 |
| vectors | mr7 | 64 / 64 | 63 / 63 |
| vectors | mr7-neon | 64 / 64 | 63 / 63 |
| vectors | ours | 64 / 64 | 63 / 63 |
| vectors | rqft | 10,872 / 10,872 | 756 / 756 |
| vectors | sqft3 | 10,872 / 10,872 | 756 / 756 |

The extremal campaign used two million serial combined decisions on each of nine 65-bit composites. Phi4 short accepted 379 of six million and Phi8 short accepted 359 of six million. SQFT3 rejected the other six million at MR2. All 21 conditional stage intervals for the two short procedures included their uniform-unit comparison rate. The smallest one-sided excess p-value was 0.05049. The short sampler has a distinct base law with a bounded bias, so the uniform-unit probabilities in the stage table are comparison values. [Counts and intervals](bench/results-2b2/correctness/stages.csv) · [Raw batches](bench/results-2b2/correctness/extremal.tsv) · [Run manifest](bench/results-2b2/correctness/extremal-manifest.json)

| N | Selected | Accepted / decisions | Acceptance, 99% interval |
|---:|---|---:|---|
| 18473200051539750301 | Phi4 | 133 / 2,000,000 | [5.2586887e-05, 8.2845319e-05] |
| 18489870545298309541 | Phi4 | 116 / 2,000,000 | [4.5068466e-05, 7.3367489e-05] |
| 18545653312514070157 | Phi4 | 130 / 2,000,000 | [5.1255338e-05, 8.1177478e-05] |
| 18572076182116041841 | Phi8 | 121 / 2,000,000 | [4.7272704e-05, 7.6162069e-05] |
| 20174599212058811521 | Phi8 | 125 / 2,000,000 | [4.9040468e-05, 7.839341e-05] |
| 20906854617133152361 | Phi8 | 113 / 2,000,000 | [4.374899e-05, 7.168771e-05] |
| 18482222789491348291 | sqft3 | 0 / 2,000,000 | [0, 2.6491552e-06] |
| 18544244232165345091 | sqft3 | 0 / 2,000,000 | [0, 2.6491552e-06] |
| 18615464349840115759 | sqft3 | 0 / 2,000,000 | [0, 2.6491552e-06] |

## Measurement and validation limits

The process inventory for E used the native fallback described above. The timing claims apply to the measured sizes, residue classes, certified corpus and host. The SQFT3 guarantee follows the supplied specification’s transcription of the unrefereed result. On the two composites for which MR2 fails, the direct SQFT3 round checks use a compatible test anchor. Word-sized public inputs use the exact frontend. Round-level SQFT3 checks on those moduli use a two-limb odd multiple and project back at comparisons, and the RQFT replay includes a word implementation of the same ladder. The matrix, random comparisons and extrema above use the production entry point. [SQFT3 validation](src/sqft3/validation.rs) · [RQFT validation](src/rqft/verification.rs) · [Production runner](examples/decision_campaign.rs)

## Reproduction

Commands below use the crate root as the working directory. The pinned calibration source includes the pre-selection dispatch file. The final source snapshot includes the measured table. Each timing launch records its exact child arguments, environment inventory, input hashes, source snapshot and executable digest. The launchers protect completed results against replacement. [Calibration manifest](bench/results-2b2/calibration/manifest.json) · [Final build](bench/results-2b2/build/final.json) · [Scalar manifest](bench/results-2b2/single/manifest.json) · [Thread manifest](bench/results-2b2/threads/manifest.json)

```sh
export TMPDIR="$PWD/target/local-tmp" PYTHONDONTWRITEBYTECODE=1
export CARGO_BUILD_JOBS=1 LLVM_PARALLEL_LINK_JOBS=1 RAYON_NUM_THREADS=1 RUST_TEST_THREADS=1
python3 -B -u ../bench/vectors/verify_vectors.py > bench/results-2b2/correctness/certificates.log
python3 -B bench/results-2b2/sqft3/reference.py > bench/results-2b2/sqft3/reference.json
python3 -B bench/results-2b2/sqft3/counts.py > bench/results-2b2/sqft3/counts.json
python3 -B bench/results-2b2/correctness/rqft/reference.py > bench/results-2b2/correctness/rqft/reference.json
python3 -B bench/results-2b2/correctness/rqft/exhaustive_reference.py > bench/results-2b2/correctness/rqft/exhaustive-reference.json
cargo test --release --offline --locked -j1 --lib --no-run
libtest=target/release/deps/grhprime-406a18561608f323
for test in vectors reference_decisions counts window_sweep
do
    "$libtest" "sqft3::validation::$test" --exact --ignored --nocapture --test-threads=1
done
for test in replay exhaustive_small_pairs
do
    "$libtest" "rqft::verification::$test" --exact --ignored --nocapture --test-threads=1
done
python3 -B bench/results-2b2/build/pin.py calibration
export GRH_CONCURRENT_JOBS='[]'
export GRH_INDEPENDENT_JOBS='["Independent arithmetic checks observed before launch: diff_large.py, kfuzz and run_oracle. A process snapshot is recorded in host_preflight."]'
python3 -B bench/campaign_2b2.py calibration
# With the measured table embedded and the combined default selected:
python3 -B bench/results-2b2/build/pin.py final
export GRH_INDEPENDENT_JOBS='["Independent arithmetic check diff_large.py observed before launch. Earlier kfuzz and run_oracle were no longer above 50 percent at the last check. The launch process snapshot records concurrent readings."]'
python3 -B bench/campaign_2b2.py threads
python3 -B bench/campaign_2b2.py single
python3 -B bench/campaign_2b2.py verify
sh bench/results-2b2/correctness/run.sh
python3 -B bench/results-2b2/build/recheck.py
```

The pinning script runs `cargo build --release --offline --locked` and verifies the resolved unit graph for both crates. The release profile specifies optimization level 3, thin LTO and one codegen unit. The example used for correctness has its own build invocation and digest in the final manifest. [Build driver](bench/results-2b2/build/pin.py) · [Unit graph](bench/results-2b2/build/final-units.json) · [Release build log](bench/results-2b2/build/final-build.log) · [Locked build and test confirmation](bench/results-2b2/build/locked-confirmation.log)

## Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

### Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.0283 | 0.0299 | 0.0248 | 0.1027 | 0.0248 | 0.0338 | 0.0269 | 0.0297 | 0.0297 | 0.0328 | 0.0327 | 0.0289 | 0.0254 | 0.0229 | 0.0340 |
| 512 | phi4 | 2 | 0.1081 | 0.1177 | 0.1162 | 0.1294 | 0.1073 | 0.2396 | 0.1850 | 0.1614 | 0.3956 | 0.0923 | 0.0333 | 0.0286 | 0.0259 | 0.0235 | 0.0345 |
| 512 | phi8 | 2 | 0.0795 | 0.0886 | 0.1181 | 0.1316 | 0.0798 | 0.2379 | 0.1841 | 0.1602 | 0.3916 | 0.0949 | 0.0328 | 0.0289 | 0.0256 | 0.0232 | 0.0345 |
| 512 | s7 | 2 | 0.1794 | 0.1811 | 0.1069 | 0.1282 | 0.1070 | 0.2328 | 0.1786 | 0.1599 | 0.3868 | 0.0949 | 0.0323 | 0.0288 | 0.0249 | 0.0229 | 0.0343 |
| 768 | composite | 2 | 0.0742 | 0.0808 | 0.0684 | 0.2704 | 0.0683 | 0.0965 | 0.0774 | 0.0844 | 0.0848 | 0.0911 | 0.0952 | 0.0806 | 0.0761 | 0.0690 | 0.0914 |
| 768 | phi4 | 2 | 0.3010 | 0.3274 | 0.3140 | 0.3459 | 0.2992 | 0.6842 | 0.5431 | 0.4140 | 1.0922 | 0.2797 | 0.0967 | 0.0840 | 0.0768 | 0.0709 | 0.0922 |
| 768 | phi8 | 2 | 0.2287 | 0.2468 | 0.3278 | 0.3445 | 0.2270 | 0.6862 | 0.5459 | 0.4138 | 1.0931 | 0.2775 | 0.0968 | 0.0843 | 0.0769 | 0.0720 | 0.0969 |
| 768 | s7 | 2 | 0.5086 | 0.5427 | 0.2952 | 0.3437 | 0.2956 | 0.6785 | 0.5271 | 0.4121 | 1.0841 | 0.2758 | 0.0959 | 0.0827 | 0.0764 | 0.0698 | 0.0915 |
| 1024 | composite | 2 | 0.1590 | 0.1814 | 0.1531 | 0.5852 | 0.1568 | 0.1924 | 0.1776 | 0.1648 | 0.1649 | 0.1786 | 0.1910 | 0.1630 | 0.1756 | 0.1530 | 0.1753 |
| 1024 | phi4 | 6 | 0.6337 | 0.7307 | 0.6980 | 0.7601 | 0.6337 | 1.3493 | 1.2400 | 0.8083 | 2.1656 | 0.5523 | 0.1918 | 0.1625 | 0.1738 | 0.1536 | 0.1752 |
| 1024 | phi8 | 6 | 0.4738 | 0.5450 | 0.7013 | 0.7614 | 0.4751 | 1.3464 | 1.2368 | 0.8161 | 2.1621 | 0.5610 | 0.1907 | 0.1640 | 0.1748 | 0.1527 | 0.1750 |
| 1024 | s7 | 6 | 1.0929 | 1.2338 | 0.6570 | 0.7609 | 0.6585 | 1.3384 | 1.2319 | 0.8194 | 2.1603 | 0.5626 | 0.1903 | 0.1629 | 0.1746 | 0.1523 | 0.1730 |
| 1536 | composite | 2 | 0.4690 | 0.5265 | 0.4937 | 1.5665 | 0.4944 | 0.5664 | 0.5229 | 0.4883 | 0.4882 | 0.5202 | 0.5632 | 0.4845 | 0.5208 | 0.4621 | 0.5098 |
| 1536 | phi4 | 2 | 1.8681 | 2.0813 | 1.8555 | 2.0649 | 1.8478 | 3.8852 | 3.5829 | 2.3237 | 6.1969 | 1.6903 | 0.5510 | 0.4835 | 0.5103 | 0.4622 | 0.5072 |
| 1536 | phi8 | 2 | 1.4246 | 1.6214 | 1.9083 | 2.1073 | 1.4263 | 4.0215 | 3.7169 | 2.3473 | 6.3658 | 1.6931 | 0.5724 | 0.4885 | 0.5291 | 0.4696 | 0.5255 |
| 1536 | s7 | 2 | 3.2720 | 3.6692 | 1.8340 | 2.0923 | 1.8261 | 3.9550 | 3.6581 | 2.3326 | 6.2981 | 1.6901 | 0.5648 | 0.4824 | 0.6822 | 0.4635 | 0.5114 |
| 2048 | composite | 2 | 1.1197 | 1.2878 | 1.1062 | 3.7662 | 1.1073 | 1.2714 | 1.2752 | 1.0871 | 1.0848 | 1.1539 | 1.2715 | 1.0773 | 1.2763 | 1.1090 | 1.1199 |
| 2048 | phi4 | 6 | 4.4965 | 5.1847 | 4.4038 | 5.0741 | 4.3979 | 8.9856 | 8.9877 | 4.8940 | 13.8980 | 3.6216 | 1.2785 | 1.0800 | 1.2793 | 1.1168 | 1.1251 |
| 2048 | phi8 | 6 | 3.3642 | 3.8841 | 4.4379 | 5.0716 | 3.3617 | 8.9934 | 8.9903 | 4.8778 | 13.8825 | 3.6316 | 1.2782 | 1.0808 | 1.2767 | 1.1100 | 1.1169 |
| 2048 | s7 | 6 | 7.8410 | 9.0022 | 4.3051 | 5.0697 | 4.3088 | 8.9849 | 8.9919 | 4.8925 | 13.8943 | 3.6351 | 1.2781 | 1.0822 | 1.2810 | 1.1150 | 1.1222 |
| 3072 | composite | 2 | 3.7458 | 4.2803 | 3.7087 | 12.2276 | 3.7233 | 4.5854 | 4.2720 | 4.0153 | 4.0207 | 4.0997 | 4.5998 | 3.9827 | 4.2817 | 3.7365 | 3.8412 |
| 3072 | phi4 | 2 | 15.0581 | 17.3200 | 13.5041 | 16.5688 | 13.5013 | 32.2947 | 30.1242 | 14.8876 | 47.2382 | 11.0434 | 4.6153 | 4.0103 | 4.3116 | 3.7489 | 3.8523 |
| 3072 | phi8 | 2 | 11.2696 | 12.9588 | 13.5713 | 16.5702 | 11.3092 | 32.2270 | 30.1590 | 14.8448 | 47.1631 | 11.0501 | 4.6003 | 4.0024 | 4.3104 | 3.7429 | 3.8690 |
| 3072 | s7 | 2 | 26.2857 | 30.1384 | 13.2708 | 16.5824 | 13.2962 | 32.2430 | 30.1413 | 14.8724 | 47.2324 | 11.0586 | 4.6147 | 4.0113 | 4.3146 | 3.7380 | 3.8584 |
| 4096 | composite | 2 | 7.9670 | 9.0375 | 7.9139 | 25.9134 | 7.8857 | 9.0066 | 9.0320 | 7.8836 | 7.8822 | 8.0059 | 9.0062 | 7.8511 | 9.0231 | 7.9483 | 7.9674 |
| 4096 | phi4 | 6 | 31.8462 | 36.3070 | 28.6010 | 34.8461 | 28.6712 | 63.2729 | 63.3849 | 30.9065 | 94.1811 | 23.5400 | 9.0212 | 7.8604 | 9.0300 | 7.9539 | 7.9824 |
| 4096 | phi8 | 6 | 23.8964 | 27.2589 | 28.7104 | 34.8611 | 23.8857 | 63.3334 | 63.3084 | 30.8324 | 94.3947 | 23.5861 | 9.0309 | 7.8851 | 9.0484 | 7.9564 | 7.9845 |
| 4096 | s7 | 6 | 55.6416 | 63.1671 | 28.1994 | 34.8171 | 28.3664 | 63.1568 | 63.2276 | 30.7709 | 94.0973 | 23.5647 | 9.0273 | 7.8642 | 9.0250 | 7.9553 | 7.9764 |
| 8192 | composite | 2 | 51.3026 | 57.8440 | 51.0124 | 165.8701 | 50.9670 | 57.9648 | 57.9144 | 51.0163 | 51.0710 | 51.3124 | 58.0178 | 50.9250 | 57.8995 | 51.2109 | 51.2948 |
| 8192 | phi4 | 4 | 205.4757 | 232.7695 | 183.3389 | 225.0139 | 183.3463 | 408.1555 | 406.6186 | 188.5324 | 595.3611 | 144.2606 | 58.0487 | 51.1812 | 58.1394 | 51.4137 | 51.3684 |
| 8192 | phi8 | 4 | 153.9781 | 174.5349 | 183.8352 | 224.8702 | 154.6243 | 408.1770 | 406.9551 | 189.1179 | 595.6860 | 144.0160 | 58.0541 | 51.2125 | 58.2148 | 51.4032 | 51.4507 |
| 8192 | s7 | 4 | 359.3102 | 406.2571 | 182.1960 | 224.6059 | 182.0585 | 407.6050 | 406.6289 | 188.6368 | 596.4449 | 144.1460 | 58.0179 | 51.0854 | 58.1608 | 51.4473 | 51.4418 |
| 16384 | composite | 2 | 299.1895 | 337.1881 | 296.7912 | 961.1844 | 297.8249 | 335.2722 | 336.6001 | 301.1124 | 297.9684 | 300.4724 | 335.0175 | 299.0193 | 334.5002 | 298.1171 | 300.1224 |
| 16384 | phi4 | 2 | 1195.9007 | 1351.4333 | 1051.4784 | 1304.5728 | 1053.2526 | 2347.4804 | 2358.7838 | 1131.8986 | 3489.6532 | 849.3116 | 335.3734 | 297.1257 | 333.7368 | 298.4661 | 298.5551 |
| 16384 | phi8 | 2 | 899.0899 | 1013.0654 | 1056.5561 | 1297.8959 | 897.6933 | 2349.9990 | 2364.1209 | 1135.1338 | 3497.3831 | 847.8789 | 335.7954 | 298.5000 | 335.0611 | 298.6357 | 299.7244 |
| 16384 | s7 | 2 | 2092.6561 | 2359.4016 | 1043.5408 | 1296.6439 | 1048.3183 | 2348.8968 | 2360.3136 | 1135.5425 | 3491.9401 | 850.0131 | 335.3548 | 297.8655 | 333.6352 | 298.4182 | 298.9444 |

### Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.1150 | 0.1219 | 0.1013 | 0.4129 | 0.1012 | 0.1371 | 0.1097 | 0.1212 | 0.1211 | 0.1331 | 0.1330 | 0.1178 | 0.1038 | 0.0935 | 0.1383 |
| 512 | phi4 | 2 | 0.4290 | 0.4724 | 0.4665 | 0.5189 | 0.4309 | 0.9598 | 0.7415 | 0.6471 | 1.5804 | 0.3708 | 0.1351 | 0.1167 | 0.1056 | 0.0962 | 0.1398 |
| 512 | phi8 | 2 | 0.3197 | 0.3561 | 0.4741 | 0.5242 | 0.3211 | 0.9529 | 0.7379 | 0.6426 | 1.5667 | 0.3814 | 0.1330 | 0.1177 | 0.1041 | 0.0949 | 0.1400 |
| 512 | s7 | 2 | 0.7173 | 0.7259 | 0.4289 | 0.5145 | 0.4298 | 0.9302 | 0.7158 | 0.6410 | 1.5476 | 0.3816 | 0.1311 | 0.1172 | 0.1015 | 0.0940 | 0.1391 |
| 768 | composite | 2 | 0.2987 | 0.3250 | 0.2753 | 1.0825 | 0.2751 | 0.3878 | 0.3113 | 0.3399 | 0.3409 | 0.3660 | 0.3829 | 0.3352 | 0.3063 | 0.2781 | 0.3678 |
| 768 | phi4 | 2 | 1.2052 | 1.3103 | 1.2567 | 1.3843 | 1.1985 | 2.7361 | 2.1729 | 1.6564 | 4.3666 | 1.1194 | 0.3882 | 0.3376 | 0.3091 | 0.2853 | 0.3796 |
| 768 | phi8 | 2 | 0.9150 | 0.9868 | 1.3120 | 1.3739 | 0.9093 | 2.7440 | 2.1813 | 1.6558 | 4.3701 | 1.1111 | 0.3889 | 0.3389 | 0.3092 | 0.2900 | 0.3898 |
| 768 | s7 | 2 | 2.0344 | 2.1707 | 1.1817 | 1.3757 | 1.1832 | 2.7128 | 2.1588 | 1.6486 | 4.3327 | 1.1045 | 0.3856 | 0.3325 | 0.3078 | 0.2812 | 0.3678 |
| 1024 | composite | 2 | 0.6377 | 0.7265 | 0.6275 | 2.3409 | 0.6286 | 0.7712 | 0.7117 | 0.6617 | 0.6611 | 0.7159 | 0.7662 | 0.6528 | 0.7045 | 0.6141 | 0.7028 |
| 1024 | phi4 | 6 | 2.5338 | 2.9263 | 2.7927 | 3.0369 | 2.5344 | 5.3952 | 4.9628 | 3.2810 | 8.6651 | 2.2437 | 0.7688 | 0.6517 | 0.7074 | 0.6164 | 0.7042 |
| 1024 | phi8 | 6 | 1.8946 | 2.1854 | 2.8103 | 3.0412 | 1.8991 | 5.3808 | 4.9409 | 3.2718 | 8.6427 | 2.2483 | 0.7647 | 0.6573 | 0.7031 | 0.6121 | 0.7040 |
| 1024 | s7 | 6 | 4.3748 | 4.9432 | 2.6301 | 3.0400 | 2.6300 | 5.3732 | 4.9320 | 3.2759 | 8.6299 | 2.2540 | 0.7629 | 0.6539 | 0.7029 | 0.6106 | 0.7033 |
| 1536 | composite | 2 | 1.8761 | 2.1059 | 1.9739 | 6.2619 | 1.9758 | 2.2656 | 2.0920 | 1.9529 | 1.9531 | 2.0792 | 2.2537 | 1.9389 | 2.0844 | 1.8512 | 2.0415 |
| 1536 | phi4 | 2 | 7.4679 | 8.3063 | 7.4048 | 8.2511 | 7.3787 | 15.5257 | 14.3150 | 9.2815 | 24.7879 | 6.7569 | 2.2088 | 1.9319 | 2.0422 | 1.8494 | 2.0291 |
| 1536 | phi8 | 2 | 5.6935 | 6.4782 | 7.6451 | 8.4199 | 5.7018 | 16.0727 | 14.8475 | 9.3824 | 25.4327 | 6.7681 | 2.2896 | 1.9542 | 2.1171 | 1.8787 | 2.1012 |
| 1536 | s7 | 2 | 13.0703 | 14.6490 | 7.3312 | 8.3525 | 7.2930 | 15.8066 | 14.6144 | 9.3233 | 25.1591 | 6.7559 | 2.2519 | 1.9370 | 2.7310 | 1.8546 | 2.0456 |
| 2048 | composite | 2 | 4.4706 | 5.1485 | 4.4170 | 15.0458 | 4.4271 | 5.1055 | 5.1140 | 4.3458 | 4.3391 | 4.6132 | 5.0849 | 4.3191 | 5.1056 | 4.4512 | 4.4750 |
| 2048 | phi4 | 6 | 17.9237 | 20.7129 | 17.5904 | 20.2506 | 17.5699 | 35.8850 | 35.9304 | 19.5489 | 55.5067 | 14.5159 | 5.1108 | 4.3286 | 5.1134 | 4.4650 | 4.4960 |
| 2048 | phi8 | 6 | 13.4512 | 15.5445 | 17.7181 | 20.2481 | 13.4295 | 35.8981 | 35.8902 | 19.5078 | 55.4207 | 14.5354 | 5.1075 | 4.3212 | 5.1179 | 4.4588 | 4.4743 |
| 2048 | s7 | 6 | 31.2883 | 35.9324 | 17.2258 | 20.2477 | 17.2072 | 35.8745 | 35.9096 | 19.5441 | 55.4515 | 14.5168 | 5.1095 | 4.3271 | 5.1177 | 4.4526 | 4.4884 |
| 3072 | composite | 2 | 14.9649 | 17.0926 | 14.8220 | 48.8032 | 14.8737 | 18.2941 | 17.0734 | 16.0605 | 16.0495 | 16.3848 | 18.3592 | 16.0115 | 17.1110 | 14.9170 | 15.3345 |
| 3072 | phi4 | 2 | 60.1085 | 69.1437 | 53.9417 | 66.1622 | 53.9335 | 128.9759 | 120.2436 | 59.4716 | 188.6029 | 44.1118 | 18.4282 | 16.0190 | 17.2279 | 14.9761 | 15.4320 |
| 3072 | phi8 | 2 | 45.0086 | 51.7507 | 54.2072 | 66.1882 | 45.1721 | 128.6236 | 120.3913 | 59.2720 | 188.1666 | 44.1442 | 18.3851 | 15.9896 | 17.2263 | 14.9529 | 15.4452 |
| 3072 | s7 | 2 | 104.9921 | 120.3391 | 53.0107 | 66.2131 | 53.0763 | 128.7416 | 120.3137 | 59.3973 | 188.4473 | 44.1703 | 18.4113 | 16.0212 | 17.2364 | 14.9321 | 15.4177 |
| 4096 | composite | 2 | 31.7808 | 36.0557 | 31.4452 | 102.7822 | 31.3946 | 35.9077 | 36.0017 | 31.4618 | 31.4404 | 31.9818 | 35.9562 | 31.3520 | 35.9698 | 31.7285 | 31.8369 |
| 4096 | phi4 | 6 | 126.9186 | 144.6558 | 113.6360 | 138.7064 | 113.5406 | 252.0841 | 252.4206 | 123.3201 | 375.4494 | 93.8844 | 36.0083 | 31.3559 | 36.0509 | 31.7202 | 31.8429 |
| 4096 | phi8 | 6 | 95.3644 | 108.4779 | 114.3390 | 138.9406 | 95.2994 | 252.2774 | 252.6004 | 122.9457 | 375.6288 | 94.1028 | 36.0376 | 31.4368 | 36.0685 | 31.7733 | 31.8753 |
| 4096 | s7 | 6 | 221.9721 | 252.1965 | 112.3013 | 138.8296 | 112.3284 | 252.0059 | 252.0987 | 122.6587 | 374.7014 | 94.0498 | 36.0324 | 31.3850 | 36.0129 | 31.7141 | 31.8217 |
| 8192 | composite | 2 | 204.6639 | 230.9019 | 203.7372 | 662.2886 | 203.4599 | 231.4752 | 230.7930 | 203.7276 | 203.5931 | 204.8774 | 231.2990 | 203.3358 | 231.0334 | 204.4813 | 204.7825 |
| 8192 | phi4 | 4 | 819.6073 | 928.1906 | 731.6479 | 896.9313 | 731.7055 | 1627.7298 | 1622.7659 | 752.5225 | 2376.2843 | 575.2507 | 231.6394 | 204.3500 | 232.1268 | 205.2925 | 205.0795 |
| 8192 | phi8 | 4 | 614.6929 | 696.2741 | 733.6731 | 897.6867 | 616.8174 | 1628.9012 | 1623.9638 | 754.1979 | 2378.0611 | 574.8118 | 231.7485 | 204.2782 | 232.4022 | 205.1349 | 205.2885 |
| 8192 | s7 | 4 | 1433.7340 | 1621.7403 | 726.7629 | 896.7330 | 726.8225 | 1626.6029 | 1622.8562 | 752.3043 | 2379.3609 | 575.3477 | 231.5322 | 203.9942 | 232.2574 | 205.3259 | 205.3712 |
| 16384 | composite | 2 | 1192.6863 | 1333.9447 | 1183.8428 | 3831.5226 | 1186.8434 | 1334.1490 | 1334.9107 | 1187.8183 | 1188.3582 | 1192.9134 | 1336.6436 | 1188.9490 | 1331.0040 | 1189.8192 | 1192.3455 |
| 16384 | phi4 | 2 | 4764.1029 | 5343.9456 | 4187.3225 | 5169.4909 | 4179.6986 | 9353.3235 | 9337.8815 | 4475.5958 | 13834.0586 | 3379.0036 | 1334.0164 | 1186.1727 | 1331.0440 | 1190.5628 | 1191.8767 |
| 16384 | phi8 | 2 | 3576.5489 | 4015.8863 | 4204.6514 | 5167.8682 | 3582.6754 | 9359.5156 | 9346.1710 | 4503.2480 | 13873.4144 | 3371.6229 | 1336.3796 | 1190.5019 | 1334.4988 | 1190.5286 | 1192.8784 |
| 16384 | s7 | 2 | 8339.4898 | 9339.0295 | 4159.3084 | 5166.9561 | 4162.4535 | 9351.9659 | 9346.5116 | 4501.6140 | 13859.0091 | 3372.5118 | 1336.5201 | 1186.6037 | 1331.6016 | 1190.8361 | 1191.8985 |

### Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.8649 | 0.9169 | 0.7622 | 3.1056 | 0.7612 | 1.0308 | 0.8250 | 0.9117 | 0.9106 | 1.0008 | 1.0000 | 0.8860 | 0.7805 | 0.7029 | 1.0398 |
| 512 | phi4 | 2 | 3.1750 | 3.4956 | 3.4523 | 3.8401 | 3.1891 | 7.1030 | 5.4873 | 4.7885 | 11.6950 | 2.7438 | 1.0000 | 0.8636 | 0.7814 | 0.7117 | 1.0346 |
| 512 | phi8 | 2 | 2.4031 | 2.6768 | 3.5634 | 3.9402 | 2.4137 | 7.1624 | 5.5464 | 4.8303 | 11.7767 | 2.8670 | 1.0000 | 0.8846 | 0.7824 | 0.7133 | 1.0526 |
| 512 | s7 | 2 | 5.4713 | 5.5369 | 3.2717 | 3.9247 | 3.2785 | 7.0952 | 5.4598 | 4.8893 | 11.8046 | 2.9103 | 1.0000 | 0.8939 | 0.7742 | 0.7169 | 1.0607 |
| 768 | composite | 2 | 0.7801 | 0.8488 | 0.7191 | 2.8273 | 0.7186 | 1.0128 | 0.8131 | 0.8876 | 0.8904 | 0.9560 | 1.0000 | 0.8756 | 0.8000 | 0.7263 | 0.9605 |
| 768 | phi4 | 2 | 3.1046 | 3.3752 | 3.2373 | 3.5659 | 3.0873 | 7.0481 | 5.5972 | 4.2668 | 11.2481 | 2.8835 | 1.0000 | 0.8696 | 0.7962 | 0.7350 | 0.9778 |
| 768 | phi8 | 2 | 2.3529 | 2.5374 | 3.3737 | 3.5328 | 2.3380 | 7.0557 | 5.6087 | 4.2577 | 11.2370 | 2.8570 | 1.0000 | 0.8715 | 0.7951 | 0.7456 | 1.0022 |
| 768 | s7 | 2 | 5.2754 | 5.6288 | 3.0643 | 3.5674 | 3.0681 | 7.0346 | 5.5979 | 4.2751 | 11.2352 | 2.8642 | 1.0000 | 0.8623 | 0.7982 | 0.7293 | 0.9538 |
| 1024 | composite | 2 | 0.8324 | 0.9482 | 0.8189 | 3.0553 | 0.8204 | 1.0066 | 0.9289 | 0.8636 | 0.8629 | 0.9344 | 1.0000 | 0.8520 | 0.9194 | 0.8016 | 0.9173 |
| 1024 | phi4 | 6 | 3.2958 | 3.8064 | 3.6326 | 3.9503 | 3.2967 | 7.0179 | 6.4554 | 4.2678 | 11.2713 | 2.9186 | 1.0000 | 0.8477 | 0.9202 | 0.8018 | 0.9160 |
| 1024 | phi8 | 6 | 2.4776 | 2.8580 | 3.6753 | 3.9772 | 2.4836 | 7.0369 | 6.4616 | 4.2787 | 11.3028 | 2.9402 | 1.0000 | 0.8596 | 0.9195 | 0.8005 | 0.9207 |
| 1024 | s7 | 6 | 5.7348 | 6.4799 | 3.4477 | 3.9851 | 3.4475 | 7.0435 | 6.4652 | 4.2942 | 11.3127 | 2.9547 | 1.0000 | 0.8572 | 0.9214 | 0.8005 | 0.9219 |
| 1536 | composite | 2 | 0.8325 | 0.9344 | 0.8758 | 2.7784 | 0.8767 | 1.0053 | 0.9283 | 0.8665 | 0.8666 | 0.9226 | 1.0000 | 0.8603 | 0.9249 | 0.8214 | 0.9059 |
| 1536 | phi4 | 2 | 3.3810 | 3.7605 | 3.3524 | 3.7355 | 3.3406 | 7.0290 | 6.4809 | 4.2021 | 11.2223 | 3.0591 | 1.0000 | 0.8747 | 0.9246 | 0.8373 | 0.9187 |
| 1536 | phi8 | 2 | 2.4866 | 2.8294 | 3.3391 | 3.6774 | 2.4903 | 7.0198 | 6.4847 | 4.0978 | 11.1079 | 2.9560 | 1.0000 | 0.8535 | 0.9246 | 0.8205 | 0.9177 |
| 1536 | s7 | 2 | 5.8041 | 6.5052 | 3.2555 | 3.7091 | 3.2386 | 7.0192 | 6.4898 | 4.1402 | 11.1724 | 3.0001 | 1.0000 | 0.8602 | 1.2127 | 0.8236 | 0.9084 |
| 2048 | composite | 2 | 0.8792 | 1.0125 | 0.8686 | 2.9589 | 0.8706 | 1.0041 | 1.0057 | 0.8547 | 0.8533 | 0.9072 | 1.0000 | 0.8494 | 1.0041 | 0.8754 | 0.8801 |
| 2048 | phi4 | 6 | 3.5070 | 4.0528 | 3.4418 | 3.9623 | 3.4378 | 7.0214 | 7.0303 | 3.8250 | 10.8606 | 2.8402 | 1.0000 | 0.8469 | 1.0005 | 0.8736 | 0.8797 |
| 2048 | phi8 | 6 | 2.6336 | 3.0435 | 3.4690 | 3.9644 | 2.6294 | 7.0285 | 7.0270 | 3.8194 | 10.8509 | 2.8459 | 1.0000 | 0.8460 | 1.0020 | 0.8730 | 0.8760 |
| 2048 | s7 | 6 | 6.1236 | 7.0325 | 3.3714 | 3.9628 | 3.3677 | 7.0212 | 7.0281 | 3.8251 | 10.8527 | 2.8412 | 1.0000 | 0.8469 | 1.0016 | 0.8714 | 0.8784 |
| 3072 | composite | 2 | 0.8151 | 0.9310 | 0.8073 | 2.6582 | 0.8101 | 0.9965 | 0.9300 | 0.8748 | 0.8742 | 0.8925 | 1.0000 | 0.8721 | 0.9320 | 0.8125 | 0.8352 |
| 3072 | phi4 | 2 | 3.2618 | 3.7521 | 2.9271 | 3.5903 | 2.9267 | 6.9988 | 6.5250 | 3.2272 | 10.2344 | 2.3937 | 1.0000 | 0.8693 | 0.9349 | 0.8127 | 0.8374 |
| 3072 | phi8 | 2 | 2.4481 | 2.8148 | 2.9484 | 3.6001 | 2.4570 | 6.9961 | 6.5483 | 3.2239 | 10.2347 | 2.4011 | 1.0000 | 0.8697 | 0.9370 | 0.8133 | 0.8401 |
| 3072 | s7 | 2 | 5.7026 | 6.5361 | 2.8792 | 3.5963 | 2.8828 | 6.9925 | 6.5348 | 3.2261 | 10.2354 | 2.3991 | 1.0000 | 0.8702 | 0.9362 | 0.8110 | 0.8374 |
| 4096 | composite | 2 | 0.8839 | 1.0028 | 0.8745 | 2.8585 | 0.8731 | 0.9987 | 1.0013 | 0.8750 | 0.8744 | 0.8895 | 1.0000 | 0.8720 | 1.0004 | 0.8824 | 0.8854 |
| 4096 | phi4 | 6 | 3.5247 | 4.0173 | 3.1558 | 3.8521 | 3.1532 | 7.0007 | 7.0101 | 3.4248 | 10.4268 | 2.6073 | 1.0000 | 0.8708 | 1.0012 | 0.8809 | 0.8843 |
| 4096 | phi8 | 6 | 2.6462 | 3.0101 | 3.1728 | 3.8554 | 2.6444 | 7.0004 | 7.0094 | 3.4116 | 10.4233 | 2.6112 | 1.0000 | 0.8723 | 1.0009 | 0.8817 | 0.8845 |
| 4096 | s7 | 6 | 6.1604 | 6.9992 | 3.1167 | 3.8529 | 3.1174 | 6.9939 | 6.9964 | 3.4041 | 10.3990 | 2.6101 | 1.0000 | 0.8710 | 0.9995 | 0.8802 | 0.8831 |
| 8192 | composite | 2 | 0.8848 | 0.9983 | 0.8808 | 2.8633 | 0.8796 | 1.0008 | 0.9978 | 0.8808 | 0.8802 | 0.8858 | 1.0000 | 0.8791 | 0.9989 | 0.8841 | 0.8854 |
| 8192 | phi4 | 4 | 3.5383 | 4.0071 | 3.1586 | 3.8721 | 3.1588 | 7.0270 | 7.0056 | 3.2487 | 10.2586 | 2.4834 | 1.0000 | 0.8822 | 1.0021 | 0.8863 | 0.8853 |
| 8192 | phi8 | 4 | 2.6524 | 3.0044 | 3.1658 | 3.8735 | 2.6616 | 7.0287 | 7.0074 | 3.2544 | 10.2614 | 2.4803 | 1.0000 | 0.8815 | 1.0028 | 0.8852 | 0.8858 |
| 8192 | s7 | 4 | 6.1924 | 7.0044 | 3.1389 | 3.8730 | 3.1392 | 7.0254 | 7.0092 | 3.2492 | 10.2766 | 2.4850 | 1.0000 | 0.8811 | 1.0031 | 0.8868 | 0.8870 |
| 16384 | composite | 2 | 0.8923 | 0.9980 | 0.8857 | 2.8665 | 0.8879 | 0.9981 | 0.9987 | 0.8887 | 0.8891 | 0.8925 | 1.0000 | 0.8895 | 0.9958 | 0.8902 | 0.8920 |
| 16384 | phi4 | 2 | 3.5712 | 4.0059 | 3.1389 | 3.8751 | 3.1332 | 7.0114 | 6.9998 | 3.3550 | 10.3702 | 2.5330 | 1.0000 | 0.8892 | 0.9978 | 0.8925 | 0.8934 |
| 16384 | phi8 | 2 | 2.6763 | 3.0050 | 3.1463 | 3.8671 | 2.6809 | 7.0036 | 6.9936 | 3.3697 | 10.3813 | 2.5230 | 1.0000 | 0.8908 | 0.9986 | 0.8909 | 0.8926 |
| 16384 | s7 | 2 | 6.2397 | 6.9876 | 3.1120 | 3.8660 | 3.1144 | 6.9973 | 6.9932 | 3.3682 | 10.3695 | 2.5234 | 1.0000 | 0.8878 | 0.9963 | 0.8910 | 0.8918 |

### GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 512 | phi4 | -1 | 1 | gmp24 | 0.1497 | 0.6004 | 4.4423 |
| 512 | phi4 | -1 | 1 | gmp31 | 0.3849 | 1.5402 | 11.3968 |
| 512 | phi4 | 1 | 1 | gmp24 | 0.1731 | 0.6938 | 5.1348 |
| 512 | phi4 | 1 | 1 | gmp31 | 0.4063 | 1.6205 | 11.9932 |
| 512 | phi8 | -1 | 1 | gmp24 | 0.1500 | 0.6018 | 4.5270 |
| 512 | phi8 | -1 | 1 | gmp31 | 0.3816 | 1.5270 | 11.4877 |
| 512 | phi8 | 1 | 1 | gmp24 | 0.1704 | 0.6835 | 5.1331 |
| 512 | phi8 | 1 | 1 | gmp31 | 0.4015 | 1.6064 | 12.0652 |
| 512 | s7 | -1 | 1 | gmp24 | 0.1468 | 0.5890 | 4.5883 |
| 512 | s7 | -1 | 1 | gmp31 | 0.3680 | 1.4725 | 11.4720 |
| 512 | s7 | 1 | 1 | gmp24 | 0.1729 | 0.6931 | 5.1780 |
| 512 | s7 | 1 | 1 | gmp31 | 0.4056 | 1.6228 | 12.1235 |
| 768 | phi4 | -1 | 1 | gmp24 | 0.3896 | 1.5589 | 4.0234 |
| 768 | phi4 | -1 | 1 | gmp31 | 1.0657 | 4.2607 | 10.9968 |
| 768 | phi4 | 1 | 1 | gmp24 | 0.4383 | 1.7539 | 4.5092 |
| 768 | phi4 | 1 | 1 | gmp31 | 1.1187 | 4.4725 | 11.4984 |
| 768 | phi8 | -1 | 1 | gmp24 | 0.3894 | 1.5581 | 3.9928 |
| 768 | phi8 | -1 | 1 | gmp31 | 1.0697 | 4.2770 | 10.9603 |
| 768 | phi8 | 1 | 1 | gmp24 | 0.4382 | 1.7536 | 4.5245 |
| 768 | phi8 | 1 | 1 | gmp31 | 1.1165 | 4.4633 | 11.5156 |
| 768 | s7 | -1 | 1 | gmp24 | 0.3856 | 1.5427 | 3.9997 |
| 768 | s7 | -1 | 1 | gmp31 | 1.0577 | 4.2287 | 10.9633 |
| 768 | s7 | 1 | 1 | gmp24 | 0.4386 | 1.7545 | 4.5506 |
| 768 | s7 | 1 | 1 | gmp31 | 1.1105 | 4.4367 | 11.5072 |
| 1024 | phi4 | -1 | 3 | gmp24 | 0.7641 | 3.1141 | 4.0503 |
| 1024 | phi4 | -1 | 3 | gmp31 | 2.1201 | 8.4928 | 11.0461 |
| 1024 | phi4 | 1 | 3 | gmp24 | 0.8525 | 3.4479 | 4.4854 |
| 1024 | phi4 | 1 | 3 | gmp31 | 2.2112 | 8.8374 | 11.4965 |
| 1024 | phi8 | -1 | 3 | gmp24 | 0.7745 | 3.1094 | 4.0479 |
| 1024 | phi8 | -1 | 3 | gmp31 | 2.1237 | 8.4997 | 11.0652 |
| 1024 | phi8 | 1 | 3 | gmp24 | 0.8578 | 3.4342 | 4.5117 |
| 1024 | phi8 | 1 | 3 | gmp31 | 2.2005 | 8.7858 | 11.5425 |
| 1024 | s7 | -1 | 3 | gmp24 | 0.7786 | 3.1134 | 4.0827 |
| 1024 | s7 | -1 | 3 | gmp31 | 2.1195 | 8.4707 | 11.1080 |
| 1024 | s7 | 1 | 3 | gmp24 | 0.8602 | 3.4383 | 4.5056 |
| 1024 | s7 | 1 | 3 | gmp31 | 2.2011 | 8.7890 | 11.5171 |
| 1536 | phi4 | -1 | 1 | gmp24 | 2.2085 | 8.8154 | 3.9892 |
| 1536 | phi4 | -1 | 1 | gmp31 | 6.0614 | 24.3017 | 10.9971 |
| 1536 | phi4 | 1 | 1 | gmp24 | 2.4389 | 9.7476 | 4.4151 |
| 1536 | phi4 | 1 | 1 | gmp31 | 6.3323 | 25.2740 | 11.4477 |
| 1536 | phi8 | -1 | 1 | gmp24 | 2.2233 | 8.8864 | 3.8933 |
| 1536 | phi8 | -1 | 1 | gmp31 | 6.2316 | 24.8895 | 10.9045 |
| 1536 | phi8 | 1 | 1 | gmp24 | 2.4714 | 9.8783 | 4.3010 |
| 1536 | phi8 | 1 | 1 | gmp31 | 6.4999 | 25.9759 | 11.3100 |
| 1536 | s7 | -1 | 1 | gmp24 | 2.2071 | 8.8220 | 3.9189 |
| 1536 | s7 | -1 | 1 | gmp31 | 6.1696 | 24.6356 | 10.9437 |
| 1536 | s7 | 1 | 1 | gmp24 | 2.4580 | 9.8245 | 4.3612 |
| 1536 | s7 | 1 | 1 | gmp31 | 6.4265 | 25.6827 | 11.4008 |
| 2048 | phi4 | -1 | 3 | gmp24 | 4.6464 | 18.5596 | 3.6316 |
| 2048 | phi4 | -1 | 3 | gmp31 | 13.6408 | 54.4666 | 10.6576 |
| 2048 | phi4 | 1 | 3 | gmp24 | 5.1415 | 20.5383 | 4.0184 |
| 2048 | phi4 | 1 | 3 | gmp31 | 14.1553 | 56.5468 | 11.0636 |
| 2048 | phi8 | -1 | 3 | gmp24 | 4.6344 | 18.5689 | 3.6256 |
| 2048 | phi8 | -1 | 3 | gmp31 | 13.6466 | 54.5177 | 10.6446 |
| 2048 | phi8 | 1 | 3 | gmp24 | 5.1212 | 20.4466 | 4.0144 |
| 2048 | phi8 | 1 | 3 | gmp31 | 14.1185 | 56.3238 | 11.0583 |
| 2048 | s7 | -1 | 3 | gmp24 | 4.6500 | 18.5728 | 3.6337 |
| 2048 | s7 | -1 | 3 | gmp31 | 13.6438 | 54.4594 | 10.6547 |
| 2048 | s7 | 1 | 3 | gmp24 | 5.1350 | 20.5154 | 4.0166 |
| 2048 | s7 | 1 | 3 | gmp31 | 14.1447 | 56.4436 | 11.0509 |
| 3072 | phi4 | -1 | 1 | gmp24 | 14.1510 | 56.5356 | 3.0578 |
| 3072 | phi4 | -1 | 1 | gmp31 | 46.5517 | 185.8859 | 10.0539 |
| 3072 | phi4 | 1 | 1 | gmp24 | 15.6242 | 62.4077 | 3.3977 |
| 3072 | phi4 | 1 | 1 | gmp31 | 47.9248 | 191.3199 | 10.4162 |
| 3072 | phi8 | -1 | 1 | gmp24 | 14.1340 | 56.4319 | 3.0686 |
| 3072 | phi8 | -1 | 1 | gmp31 | 46.4054 | 185.2772 | 10.0750 |
| 3072 | phi8 | 1 | 1 | gmp24 | 15.5556 | 62.1121 | 3.3793 |
| 3072 | phi8 | 1 | 1 | gmp31 | 47.9207 | 191.0560 | 10.3945 |
| 3072 | s7 | -1 | 1 | gmp24 | 14.1227 | 56.4047 | 3.0651 |
| 3072 | s7 | -1 | 1 | gmp31 | 46.4233 | 185.2811 | 10.0685 |
| 3072 | s7 | 1 | 1 | gmp24 | 15.6221 | 62.3899 | 3.3870 |
| 3072 | s7 | 1 | 1 | gmp31 | 48.0414 | 191.6135 | 10.4022 |
| 4096 | phi4 | -1 | 3 | gmp24 | 29.3876 | 117.1748 | 3.2492 |
| 4096 | phi4 | -1 | 3 | gmp31 | 92.7857 | 369.8939 | 10.2571 |
| 4096 | phi4 | 1 | 3 | gmp24 | 32.4255 | 129.4653 | 3.6008 |
| 4096 | phi4 | 1 | 3 | gmp31 | 95.5765 | 381.0048 | 10.5969 |
| 4096 | phi8 | -1 | 3 | gmp24 | 29.4759 | 117.5681 | 3.2659 |
| 4096 | phi8 | -1 | 3 | gmp31 | 92.9101 | 369.7987 | 10.2725 |
| 4096 | phi8 | 1 | 3 | gmp24 | 32.1889 | 128.3233 | 3.5570 |
| 4096 | phi8 | 1 | 3 | gmp31 | 95.8792 | 381.4589 | 10.5737 |
| 4096 | s7 | -1 | 3 | gmp24 | 29.2759 | 116.7119 | 3.2421 |
| 4096 | s7 | -1 | 3 | gmp31 | 92.5748 | 368.5553 | 10.2381 |
| 4096 | s7 | 1 | 3 | gmp24 | 32.2659 | 128.6056 | 3.5658 |
| 4096 | s7 | 1 | 3 | gmp31 | 95.6197 | 380.8476 | 10.5596 |
| 8192 | phi4 | -1 | 2 | gmp24 | 179.4885 | 716.4208 | 3.0915 |
| 8192 | phi4 | -1 | 2 | gmp31 | 586.7521 | 2341.8198 | 10.1055 |
| 8192 | phi4 | 1 | 2 | gmp24 | 197.5764 | 788.6242 | 3.4060 |
| 8192 | phi4 | 1 | 2 | gmp31 | 603.9701 | 2410.7487 | 10.4117 |
| 8192 | phi8 | -1 | 2 | gmp24 | 180.2686 | 718.4562 | 3.0977 |
| 8192 | phi8 | -1 | 2 | gmp31 | 586.8705 | 2342.8850 | 10.1015 |
| 8192 | phi8 | 1 | 2 | gmp24 | 197.9672 | 789.9396 | 3.4113 |
| 8192 | phi8 | 1 | 2 | gmp31 | 604.5014 | 2413.2373 | 10.4215 |
| 8192 | s7 | -1 | 2 | gmp24 | 180.0576 | 717.8471 | 3.0993 |
| 8192 | s7 | -1 | 2 | gmp31 | 588.5860 | 2347.5724 | 10.1355 |
| 8192 | s7 | 1 | 2 | gmp24 | 197.2160 | 786.7615 | 3.3993 |
| 8192 | s7 | 1 | 2 | gmp31 | 604.3038 | 2411.1495 | 10.4178 |
| 16384 | phi4 | -1 | 1 | gmp24 | 1080.0213 | 4259.7607 | 3.1983 |
| 16384 | phi4 | -1 | 1 | gmp31 | 3427.1903 | 13611.2404 | 10.2196 |
| 16384 | phi4 | 1 | 1 | gmp24 | 1183.7760 | 4691.4309 | 3.5111 |
| 16384 | phi4 | 1 | 1 | gmp31 | 3552.1162 | 14056.8768 | 10.5204 |
| 16384 | phi8 | -1 | 1 | gmp24 | 1089.9115 | 4299.8344 | 3.2252 |
| 16384 | phi8 | -1 | 1 | gmp31 | 3436.9111 | 13655.9215 | 10.2430 |
| 16384 | phi8 | 1 | 1 | gmp24 | 1180.3562 | 4706.6616 | 3.5136 |
| 16384 | phi8 | 1 | 1 | gmp31 | 3557.8552 | 14090.9072 | 10.5190 |
| 16384 | s7 | -1 | 1 | gmp24 | 1088.1947 | 4292.7205 | 3.2185 |
| 16384 | s7 | -1 | 1 | gmp31 | 3432.0578 | 13632.5397 | 10.2211 |
| 16384 | s7 | 1 | 1 | gmp24 | 1182.8903 | 4710.5075 | 3.5172 |
| 16384 | s7 | 1 | 1 | gmp31 | 3551.8223 | 14085.4784 | 10.5173 |

Per-input minima, medians and counts appear in [summary.csv](bench/results-2b2/single/summary.csv).
The bits-* directories hold raw observations and offset summaries for each size.

### Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 512 | 6 | 1.2831 | 1.0916 | 1.0603 |
| 768 | 6 | 1.2555 | 1.0812 | 1.0754 |
| 1024 | 18 | 1.0865 | 1.1491 | 1.1422 |
| 1536 | 6 | 0.9797 | 1.2342 | 1.1221 |
| 2048 | 18 | 0.9986 | 1.1475 | 1.1520 |
| 3072 | 6 | 1.0684 | 1.1522 | 1.1481 |
| 4096 | 18 | 0.9995 | 1.1358 | 1.1375 |
| 8192 | 12 | 0.9973 | 1.1316 | 1.1319 |
| 16384 | 6 | 1.0024 | 1.1190 | 1.1210 |

### Fastest bounded decision in each class

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

Each ratio is the column’s mean minimum cycles divided by the winner’s. Values above one indicate a slower column. The winner search includes every independent bounded decision column. The deployed procedure was chosen among the allowed candidates in a separate calibration on certified primes.

Both certified composites at each size belong to the S7 residue class.

| Bits | Class | Deployed | Winner | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | sqft3 | sqft3 | 1.1347 | 1.2029 | 1.0000 | 4.0744 | 0.9987 | 1.3524 | 1.0824 | 1.1961 | 1.1947 | 1.3131 | 1.3120 | 1.1624 | 1.0240 | 0.9222 | 1.3642 |
| 512 | phi4 | ours-short | ours-short | 1.0000 | 1.1010 | 1.0873 | 1.2095 | 1.0044 | 2.2371 | 1.7283 | 1.5082 | 3.6834 | 0.8642 | 0.3150 | 0.2720 | 0.2461 | 0.2242 | 0.3258 |
| 512 | phi8 | ours-short | ours-short | 1.0000 | 1.1139 | 1.4828 | 1.6396 | 1.0044 | 2.9804 | 2.3080 | 2.0100 | 4.9005 | 1.1930 | 0.4161 | 0.3681 | 0.3256 | 0.2968 | 0.4380 |
| 512 | s7 | sqft3 | sqft3 | 1.6723 | 1.6924 | 1.0000 | 1.1996 | 1.0021 | 2.1687 | 1.6688 | 1.4944 | 3.6081 | 0.8895 | 0.3057 | 0.2732 | 0.2366 | 0.2191 | 0.3242 |
| 768 | composite | sqft3 | sqft3 | 1.0848 | 1.1804 | 1.0000 | 3.9318 | 0.9993 | 1.4084 | 1.1307 | 1.2344 | 1.2382 | 1.3294 | 1.3906 | 1.2176 | 1.1125 | 1.0100 | 1.3357 |
| 768 | phi4 | ours-short | ours-short | 1.0000 | 1.0872 | 1.0428 | 1.1486 | 0.9944 | 2.2702 | 1.8029 | 1.3744 | 3.6231 | 0.9288 | 0.3221 | 0.2801 | 0.2565 | 0.2367 | 0.3149 |
| 768 | phi8 | ours-short | ours-short | 1.0000 | 1.0784 | 1.4338 | 1.5015 | 0.9937 | 2.9988 | 2.3838 | 1.8096 | 4.7759 | 1.2143 | 0.4250 | 0.3704 | 0.3379 | 0.3169 | 0.4259 |
| 768 | s7 | sqft3 | sqft3 | 1.7216 | 1.8369 | 1.0000 | 1.1642 | 1.0012 | 2.2957 | 1.8268 | 1.3951 | 3.6665 | 0.9347 | 0.3263 | 0.2814 | 0.2605 | 0.2380 | 0.3112 |
| 1024 | composite | sqft3 | sqft3 | 1.0164 | 1.1579 | 1.0000 | 3.7307 | 1.0018 | 1.2292 | 1.1343 | 1.0546 | 1.0537 | 1.1410 | 1.2211 | 1.0404 | 1.1227 | 0.9788 | 1.1201 |
| 1024 | phi4 | ours-short | ours-short | 1.0000 | 1.1549 | 1.1022 | 1.1986 | 1.0002 | 2.1293 | 1.9586 | 1.2949 | 3.4198 | 0.8855 | 0.3034 | 0.2572 | 0.2792 | 0.2433 | 0.2779 |
| 1024 | phi8 | ours-short | ours-short | 1.0000 | 1.1535 | 1.4834 | 1.6052 | 1.0024 | 2.8401 | 2.6080 | 1.7269 | 4.5619 | 1.1867 | 0.4036 | 0.3469 | 0.3711 | 0.3231 | 0.3716 |
| 1024 | s7 | sqft3 | sqft3 | 1.6634 | 1.8795 | 1.0000 | 1.1559 | 1.0000 | 2.0430 | 1.8752 | 1.2455 | 3.2812 | 0.8570 | 0.2901 | 0.2486 | 0.2673 | 0.2322 | 0.2674 |
| 1536 | composite | sqft3 | ours-short | 1.0000 | 1.1225 | 1.0521 | 3.3376 | 1.0531 | 1.2076 | 1.1151 | 1.0409 | 1.0410 | 1.1082 | 1.2013 | 1.0335 | 1.1110 | 0.9867 | 1.0882 |
| 1536 | phi4 | sqft3 | sqft3 | 1.0085 | 1.1217 | 1.0000 | 1.1143 | 0.9965 | 2.0967 | 1.9332 | 1.2535 | 3.3476 | 0.9125 | 0.2983 | 0.2609 | 0.2758 | 0.2498 | 0.2740 |
| 1536 | phi8 | ours-short | ours-short | 1.0000 | 1.1378 | 1.3428 | 1.4789 | 1.0015 | 2.8230 | 2.6078 | 1.6479 | 4.4670 | 1.1888 | 0.4021 | 0.3432 | 0.3718 | 0.3300 | 0.3691 |
| 1536 | s7 | sqft3 | sqft3 | 1.7828 | 1.9982 | 1.0000 | 1.1393 | 0.9948 | 2.1561 | 1.9935 | 1.2717 | 3.4318 | 0.9215 | 0.3072 | 0.2642 | 0.3725 | 0.2530 | 0.2790 |
| 2048 | composite | sqft3 | sqft3 | 1.0121 | 1.1656 | 1.0000 | 3.4064 | 1.0023 | 1.1559 | 1.1578 | 0.9839 | 0.9824 | 1.0444 | 1.1512 | 0.9778 | 1.1559 | 1.0078 | 1.0131 |
| 2048 | phi4 | sqft3 | sqft3 | 1.0189 | 1.1775 | 1.0000 | 1.1512 | 0.9988 | 2.0400 | 2.0426 | 1.1113 | 3.1555 | 0.8252 | 0.2905 | 0.2461 | 0.2907 | 0.2538 | 0.2556 |
| 2048 | phi8 | ours-short | ours-short | 1.0000 | 1.1556 | 1.3172 | 1.5053 | 0.9984 | 2.6688 | 2.6682 | 1.4503 | 4.1201 | 1.0806 | 0.3797 | 0.3212 | 0.3805 | 0.3315 | 0.3326 |
| 2048 | s7 | sqft3 | sqft3 | 1.8164 | 2.0860 | 1.0000 | 1.1754 | 0.9989 | 2.0826 | 2.0846 | 1.1346 | 3.2191 | 0.8427 | 0.2966 | 0.2512 | 0.2971 | 0.2585 | 0.2606 |
| 3072 | composite | sqft3 | sqft3 | 1.0096 | 1.1532 | 1.0000 | 3.2926 | 1.0035 | 1.2343 | 1.1519 | 1.0836 | 1.0828 | 1.1054 | 1.2386 | 1.0803 | 1.1544 | 1.0064 | 1.0346 |
| 3072 | phi4 | sqft3 | sqft3 | 1.1143 | 1.2818 | 1.0000 | 1.2265 | 0.9998 | 2.3910 | 2.2291 | 1.1025 | 3.4964 | 0.8178 | 0.3416 | 0.2970 | 0.3194 | 0.2776 | 0.2861 |
| 3072 | phi8 | ours-short | ours-short | 1.0000 | 1.1498 | 1.2044 | 1.4706 | 1.0036 | 2.8578 | 2.6749 | 1.3169 | 4.1807 | 0.9808 | 0.4085 | 0.3553 | 0.3827 | 0.3322 | 0.3432 |
| 3072 | s7 | sqft3 | sqft3 | 1.9806 | 2.2701 | 1.0000 | 1.2491 | 1.0012 | 2.4286 | 2.2696 | 1.1205 | 3.5549 | 0.8332 | 0.3473 | 0.3022 | 0.3252 | 0.2817 | 0.2908 |
| 4096 | composite | sqft3 | sqft3 | 1.0107 | 1.1466 | 1.0000 | 3.2686 | 0.9984 | 1.1419 | 1.1449 | 1.0005 | 0.9998 | 1.0171 | 1.1435 | 0.9970 | 1.1439 | 1.0090 | 1.0125 |
| 4096 | phi4 | sqft3 | sqft3 | 1.1169 | 1.2730 | 1.0000 | 1.2206 | 0.9992 | 2.2183 | 2.2213 | 1.0852 | 3.3040 | 0.8262 | 0.3169 | 0.2759 | 0.3172 | 0.2791 | 0.2802 |
| 4096 | phi8 | ours-short | ours-short | 1.0000 | 1.1375 | 1.1990 | 1.4569 | 0.9993 | 2.6454 | 2.6488 | 1.2892 | 3.9389 | 0.9868 | 0.3779 | 0.3296 | 0.3782 | 0.3332 | 0.3342 |
| 4096 | s7 | sqft3 | sqft3 | 1.9766 | 2.2457 | 1.0000 | 1.2362 | 1.0002 | 2.2440 | 2.2448 | 1.0922 | 3.3366 | 0.8375 | 0.3209 | 0.2795 | 0.3207 | 0.2824 | 0.2834 |
| 8192 | composite | sqft3 | sqft3 | 1.0045 | 1.1333 | 1.0000 | 3.2507 | 0.9986 | 1.1361 | 1.1328 | 1.0000 | 0.9993 | 1.0056 | 1.1353 | 0.9980 | 1.1340 | 1.0037 | 1.0051 |
| 8192 | phi4 | sqft3 | sqft3 | 1.1202 | 1.2686 | 1.0000 | 1.2259 | 1.0001 | 2.2247 | 2.2180 | 1.0285 | 3.2479 | 0.7862 | 0.3166 | 0.2793 | 0.3173 | 0.2806 | 0.2803 |
| 8192 | phi8 | ours-short | ours-short | 1.0000 | 1.1327 | 1.1936 | 1.4604 | 1.0035 | 2.6499 | 2.6419 | 1.2270 | 3.8687 | 0.9351 | 0.3770 | 0.3323 | 0.3781 | 0.3337 | 0.3340 |
| 8192 | s7 | sqft3 | sqft3 | 1.9728 | 2.2315 | 1.0000 | 1.2339 | 1.0001 | 2.2381 | 2.2330 | 1.0351 | 3.2739 | 0.7917 | 0.3186 | 0.2807 | 0.3196 | 0.2825 | 0.2826 |
| 16384 | composite | sqft3 | sqft3 | 1.0075 | 1.1268 | 1.0000 | 3.2365 | 1.0025 | 1.1270 | 1.1276 | 1.0034 | 1.0038 | 1.0077 | 1.1291 | 1.0043 | 1.1243 | 1.0050 | 1.0072 |
| 16384 | phi4 | sqft3 | sqft3 | 1.1377 | 1.2762 | 1.0000 | 1.2346 | 0.9982 | 2.2337 | 2.2300 | 1.0688 | 3.3038 | 0.8070 | 0.3186 | 0.2833 | 0.3179 | 0.2843 | 0.2846 |
| 16384 | phi8 | ours-short | ours-short | 1.0000 | 1.1228 | 1.1756 | 1.4449 | 1.0017 | 2.6169 | 2.6132 | 1.2591 | 3.8790 | 0.9427 | 0.3737 | 0.3329 | 0.3731 | 0.3329 | 0.3335 |
| 16384 | s7 | sqft3 | sqft3 | 2.0050 | 2.2453 | 1.0000 | 1.2423 | 1.0008 | 2.2484 | 2.2471 | 1.0823 | 3.3320 | 0.8108 | 0.3213 | 0.2853 | 0.3201 | 0.2863 | 0.2866 |

## Threaded decisions

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

Each cell gives median wall / total process CPU / critical path in milliseconds over three primes. The critical path adds serial CPU to the longest worker interval. Individual worker CPU intervals appear in decisions.csv.

| Bits | Class | k | ours-gated | ours-eager | mr7-neon | sqft3 | best-gated | best-eager |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1024 | phi4 | 1 | 0.6517 / 0.6500 / 0.6501 | 0.6458 / 0.6460 / 0.6451 | 1.2515 / 1.2510 / 1.2508 | 0.7163 / 0.7150 / 0.7137 | 0.6602 / 0.6600 / 0.6590 | 0.6422 / 0.6420 / 0.6412 |
| 1024 | phi4 | 2 | 0.5055 / 0.6850 / 0.5042 | 0.3535 / 0.6710 / 0.3422 | 0.7412 / 1.2950 / 0.7402 | 0.5634 / 0.7260 / 0.5625 | 0.5002 / 0.6750 / 0.4993 | 0.3528 / 0.6760 / 0.3429 |
| 1024 | phi4 | 3 | 0.3615 / 0.6980 / 0.3547 | 0.3550 / 0.7080 / 0.3535 | 0.5575 / 1.3020 / 0.5564 | 0.5604 / 0.7240 / 0.5595 | 0.3668 / 0.7060 / 0.3594 | 0.3494 / 0.6930 / 0.3485 |
| 1024 | phi4 | 4 | 0.3520 / 0.6870 / 0.3491 | 0.2022 / 0.7200 / 0.1990 | 0.4030 / 1.3610 / 0.3994 | 0.5664 / 0.7460 / 0.5653 | 0.3570 / 0.6970 / 0.3480 | 0.2054 / 0.7370 / 0.2024 |
| 1024 | phi4 | 7 | 0.3615 / 0.7010 / 0.3577 | 0.2131 / 0.7470 / 0.2121 | 0.4915 / 2.0470 / 0.4262 | 0.5881 / 0.7620 / 0.5867 | 0.4110 / 0.7700 / 0.3915 | 0.2114 / 0.7390 / 0.2036 |
| 1024 | phi8 | 1 | 0.4828 / 0.4820 / 0.4821 | 0.4847 / 0.4850 / 0.4840 | 1.2565 / 1.2560 / 1.2557 | 0.7137 / 0.7130 / 0.7127 | 0.4937 / 0.4940 / 0.4929 | 0.4930 / 0.4930 / 0.4923 |
| 1024 | phi8 | 2 | 0.3558 / 0.5200 / 0.3451 | 0.3375 / 0.5090 / 0.3365 | 0.7420 / 1.2980 / 0.7410 | 0.5657 / 0.7340 / 0.5648 | 0.3623 / 0.5380 / 0.3588 | 0.3473 / 0.5250 / 0.3463 |
| 1024 | phi8 | 3 | 0.3540 / 0.5160 / 0.3425 | 0.2075 / 0.5530 / 0.2006 | 0.5679 / 1.3150 / 0.5669 | 0.5693 / 0.7350 / 0.5684 | 0.3699 / 0.5320 / 0.3509 | 0.1970 / 0.5420 / 0.1941 |
| 1024 | phi8 | 4 | 0.3500 / 0.5150 / 0.3416 | 0.1910 / 0.5340 / 0.1867 | 0.4018 / 1.3700 / 0.4008 | 0.5811 / 0.7450 / 0.5801 | 0.3656 / 0.5320 / 0.3555 | 0.2023 / 0.5410 / 0.1910 |
| 1024 | phi8 | 7 | 0.3578 / 0.5180 / 0.3450 | 0.1993 / 0.5420 / 0.1946 | 0.4656 / 2.1930 / 0.4573 | 0.6091 / 0.7760 / 0.6055 | 0.4100 / 0.5820 / 0.3820 | 0.1995 / 0.5400 / 0.1920 |
| 1024 | s7 | 1 | 1.1275 / 1.1270 / 1.1269 | 1.1193 / 1.1180 / 1.1186 | 1.2536 / 1.2530 / 1.2528 | 0.6737 / 0.6710 / 0.6691 | 0.6773 / 0.6770 / 0.6764 | 0.6676 / 0.6670 / 0.6668 |
| 1024 | s7 | 2 | 0.6700 / 1.1530 / 0.6600 | 0.6593 / 1.1550 / 0.6582 | 0.7390 / 1.2960 / 0.7381 | 0.5350 / 0.7010 / 0.5339 | 0.5324 / 0.6980 / 0.5289 | 0.5324 / 0.6900 / 0.5315 |
| 1024 | s7 | 3 | 0.5278 / 1.1980 / 0.5215 | 0.5241 / 1.2360 / 0.5231 | 0.5601 / 1.3140 / 0.5589 | 0.5388 / 0.7060 / 0.5380 | 0.5315 / 0.6960 / 0.5305 | 0.5346 / 0.7020 / 0.5337 |
| 1024 | s7 | 4 | 0.5209 / 1.2150 / 0.5203 | 0.3658 / 1.2200 / 0.3622 | 0.4111 / 1.3780 / 0.4070 | 0.5493 / 0.7070 / 0.5457 | 0.5424 / 0.7120 / 0.5415 | 0.5300 / 0.6880 / 0.5242 |
| 1024 | s7 | 7 | 0.4285 / 1.3720 / 0.4178 | 0.3072 / 1.4240 / 0.2495 | 0.4597 / 2.2140 / 0.4641 | 0.5431 / 0.7050 / 0.5390 | 0.5817 / 0.7500 / 0.5760 | 0.5255 / 0.6890 / 0.5245 |
| 2048 | phi4 | 1 | 4.5424 / 4.5420 / 4.5415 | 4.5390 / 4.5390 / 4.5383 | 9.0936 / 9.0900 / 9.0902 | 4.4484 / 4.4460 / 4.4447 | 4.4633 / 4.4600 / 4.4592 | 4.4623 / 4.4620 / 4.4615 |
| 2048 | phi4 | 2 | 3.4634 / 4.6360 / 3.4623 | 2.3420 / 4.6250 / 2.3410 | 5.2169 / 9.1300 / 5.2161 | 3.3296 / 4.4510 / 3.3260 | 3.3311 / 4.4620 / 3.3275 | 3.3478 / 4.4800 / 3.3468 |
| 2048 | phi4 | 3 | 2.3160 / 4.6250 / 2.3152 | 2.3644 / 4.6910 / 2.3631 | 3.9258 / 9.1570 / 3.9245 | 3.3988 / 4.5270 / 3.3952 | 3.3555 / 4.4860 / 3.3545 | 3.3374 / 4.4600 / 3.3365 |
| 2048 | phi4 | 4 | 2.3225 / 4.6260 / 2.3213 | 1.2319 / 4.7390 / 1.2305 | 2.6808 / 9.3270 / 2.6761 | 3.3751 / 4.5010 / 3.3716 | 3.3633 / 4.5040 / 3.3625 | 3.3618 / 4.4920 / 3.3584 |
| 2048 | phi4 | 7 | 2.3409 / 4.6460 / 2.3396 | 1.2182 / 4.7300 / 1.2125 | 2.3350 / 11.2570 / 2.2571 | 3.3561 / 4.4900 / 3.3548 | 3.3798 / 4.5280 / 3.3750 | 3.3294 / 4.4580 / 3.3285 |
| 2048 | phi8 | 1 | 3.4040 / 3.4020 / 3.4031 | 3.3909 / 3.3900 / 3.3901 | 9.0612 / 9.0600 / 9.0602 | 4.4956 / 4.4950 / 4.4947 | 3.3765 / 3.3760 / 3.3748 | 3.4002 / 3.3990 / 3.3994 |
| 2048 | phi8 | 2 | 2.3132 / 3.4620 / 2.3117 | 2.3399 / 3.4860 / 2.3390 | 5.2544 / 9.2010 / 5.2537 | 3.3878 / 4.5190 / 3.3843 | 2.3054 / 3.4380 / 2.2860 | 2.2934 / 3.4470 / 2.2924 |
| 2048 | phi8 | 3 | 2.3105 / 3.4540 / 2.3090 | 1.1965 / 3.4960 / 1.1939 | 3.9446 / 9.2000 / 3.9433 | 3.4077 / 4.5430 / 3.4045 | 2.3102 / 3.4550 / 2.2948 | 1.1899 / 3.5060 / 1.1850 |
| 2048 | phi8 | 4 | 2.3107 / 3.4510 / 2.3082 | 1.1898 / 3.4920 / 1.1877 | 2.6832 / 9.3390 / 2.6767 | 3.3891 / 4.5280 / 3.3878 | 2.3158 / 3.4550 / 2.3001 | 1.1892 / 3.4890 / 1.1815 |
| 2048 | phi8 | 7 | 2.3055 / 3.4530 / 2.3036 | 1.1934 / 3.5010 / 1.1880 | 1.8093 / 10.2310 / 1.7517 | 3.4365 / 4.5710 / 3.4326 | 2.3982 / 3.5460 / 2.3671 | 1.1819 / 3.4800 / 1.1725 |
| 2048 | s7 | 1 | 7.8863 / 7.8860 / 7.8855 | 7.8786 / 7.8780 / 7.8777 | 9.0784 / 9.0750 / 9.0749 | 4.2975 / 4.2940 / 4.2937 | 4.3537 / 4.3500 / 4.3500 | 4.3394 / 4.3370 / 4.3359 |
| 2048 | s7 | 2 | 4.6370 / 8.0690 / 4.6358 | 4.6470 / 8.0660 / 4.6459 | 5.2443 / 9.1810 / 5.2432 | 3.2484 / 4.3720 / 3.2450 | 3.2357 / 4.3660 / 3.2323 | 3.2842 / 4.4160 / 3.2808 |
| 2048 | s7 | 3 | 3.4568 / 8.0320 / 3.4558 | 3.4974 / 8.1500 / 3.4965 | 3.9605 / 9.2300 / 3.9596 | 3.2405 / 4.3760 / 3.2370 | 3.2664 / 4.3990 / 3.2653 | 3.2673 / 4.3980 / 3.2618 |
| 2048 | s7 | 4 | 3.4946 / 8.1420 / 3.4936 | 2.3861 / 8.1830 / 2.3845 | 2.6838 / 9.3230 / 2.6829 | 3.2641 / 4.3930 / 3.2607 | 3.2988 / 4.4320 / 3.2979 | 3.2628 / 4.3580 / 3.2589 |
| 2048 | s7 | 7 | 2.4028 / 8.3380 / 2.3921 | 2.0463 / 9.8810 / 1.9888 | 2.3392 / 11.2960 / 2.2633 | 3.2468 / 4.3780 / 3.2457 | 3.2846 / 4.4210 / 3.2817 | 3.2528 / 4.3890 / 3.2520 |
| 4096 | phi4 | 1 | 31.8375 / 31.8360 / 31.8367 | 31.8423 / 31.8390 / 31.8390 | 65.7824 / 65.7830 / 65.7815 | 28.5909 / 28.5870 / 28.5872 | 28.5685 / 28.5680 / 28.5674 | 28.6070 / 28.5970 / 28.5970 |
| 4096 | phi4 | 2 | 24.1833 / 32.2430 / 24.1820 | 16.3450 / 32.4400 / 16.3441 | 36.4313 / 63.8770 / 36.4303 | 20.8887 / 28.8320 / 20.8875 | 20.8356 / 28.7920 / 20.8343 | 20.8042 / 28.7560 / 20.8031 |
| 4096 | phi4 | 3 | 16.1767 / 32.2530 / 16.1686 | 16.2834 / 32.4080 / 16.2823 | 27.2934 / 63.8250 / 27.2923 | 20.8062 / 28.7530 / 20.8048 | 20.7790 / 28.7460 / 20.7780 | 20.8057 / 28.7650 / 20.8049 |
| 4096 | phi4 | 4 | 16.2005 / 32.3310 / 16.1927 | 8.3345 / 32.8360 / 8.3331 | 18.4689 / 64.4950 / 18.4662 | 20.7861 / 28.7280 / 20.7827 | 20.8876 / 28.8720 / 20.8863 | 20.7754 / 28.7270 / 20.7725 |
| 4096 | phi4 | 7 | 16.1218 / 32.2040 / 16.1208 | 8.3223 / 32.8050 / 8.3212 | 10.3272 / 66.9110 / 10.2237 | 20.8724 / 28.8300 / 20.8652 | 20.8761 / 28.8580 / 20.8736 | 20.8037 / 28.7570 / 20.7945 |
| 4096 | phi8 | 1 | 23.9480 / 23.9480 / 23.9471 | 23.8768 / 23.8760 / 23.8756 | 66.0005 / 65.9930 / 65.9923 | 28.7054 / 28.7050 / 28.7045 | 23.8443 / 23.8430 / 23.8410 | 23.9387 / 23.9390 / 23.9378 |
| 4096 | phi8 | 2 | 16.2712 / 24.4120 / 16.2695 | 16.3233 / 24.3720 / 16.3218 | 36.5095 / 63.9490 / 36.5082 | 20.8848 / 28.8780 / 20.8839 | 16.0852 / 24.1060 / 16.0839 | 16.2039 / 24.2490 / 16.2026 |
| 4096 | phi8 | 3 | 16.1790 / 24.2070 / 16.1776 | 8.2136 / 24.3420 / 8.2125 | 27.3412 / 64.1060 / 27.3403 | 20.8227 / 28.7940 / 20.8218 | 16.1442 / 24.1940 / 16.1363 | 8.1798 / 24.2670 / 8.1767 |
| 4096 | phi8 | 4 | 16.1285 / 24.1860 / 16.1269 | 8.2045 / 24.2380 / 8.1985 | 18.4263 / 64.4080 / 18.4178 | 20.8618 / 28.8750 / 20.8583 | 16.0664 / 24.1100 / 16.0653 | 8.1735 / 24.3630 / 8.1723 |
| 4096 | phi8 | 7 | 16.1554 / 24.2020 / 16.1542 | 8.2053 / 24.2760 / 8.2022 | 9.4305 / 64.7400 / 9.4366 | 20.9682 / 28.9290 / 20.9645 | 16.1982 / 24.2740 / 16.1743 | 8.1850 / 24.3190 / 8.1838 |
| 4096 | s7 | 1 | 55.7810 / 55.7800 / 55.7798 | 55.7110 / 55.7090 / 55.7098 | 65.9625 / 65.9610 / 65.9609 | 28.1786 / 28.1750 / 28.1745 | 28.2806 / 28.2770 / 28.2765 | 28.2410 / 28.2380 / 28.2375 |
| 4096 | s7 | 2 | 32.5031 / 56.6870 / 32.4966 | 32.7231 / 56.9580 / 32.7193 | 36.4749 / 63.8230 / 36.4682 | 20.4122 / 28.3860 / 20.4110 | 20.4997 / 28.4910 / 20.4985 | 20.5266 / 28.4970 / 20.5255 |
| 4096 | s7 | 3 | 24.4044 / 56.6580 / 24.4026 | 24.5145 / 56.9530 / 24.5134 | 27.3317 / 63.9200 / 27.3307 | 20.4746 / 28.4440 / 20.4710 | 20.4112 / 28.4150 / 20.4075 | 20.3997 / 28.3660 / 20.3961 |
| 4096 | s7 | 4 | 24.4853 / 57.1150 / 24.4833 | 16.5460 / 57.2330 / 16.5446 | 18.5623 / 64.8000 / 18.5607 | 20.5008 / 28.4660 / 20.4970 | 20.4961 / 28.4850 / 20.4951 | 20.4077 / 28.4120 / 20.4066 |
| 4096 | s7 | 7 | 16.5216 / 57.2240 / 16.5201 | 8.4183 / 57.1510 / 8.4115 | 10.3372 / 67.1290 / 10.2415 | 20.4490 / 28.4060 / 20.4373 | 20.5027 / 28.5040 / 20.4999 | 20.4228 / 28.3930 / 20.4187 |
| 8192 | phi4 | 1 | 205.8388 / 205.8330 / 205.8317 | 206.0718 / 206.0500 / 206.0482 | 407.7756 / 407.7620 / 407.7604 | 184.0554 / 184.0480 / 184.0482 | 184.2676 / 184.2620 / 184.2606 | 183.4323 / 183.4260 / 183.4255 |
| 8192 | phi4 | 2 | 158.7407 / 211.8730 / 158.7125 | 107.5542 / 213.1100 / 107.4509 | 234.5428 / 412.2740 / 234.5347 | 133.2655 / 185.8300 / 133.2587 | 133.1832 / 185.9350 / 133.1754 | 132.9510 / 185.4970 / 132.9433 |
| 8192 | phi4 | 3 | 105.1762 / 211.0720 / 105.1749 | 107.1363 / 213.7140 / 107.1341 | 176.6904 / 414.7160 / 176.5725 | 132.8626 / 185.4540 / 132.8542 | 133.8353 / 186.4670 / 133.7140 | 132.7612 / 185.4440 / 132.7516 |
| 8192 | phi4 | 4 | 105.1161 / 210.8990 / 105.0969 | 54.4764 / 215.4640 / 54.4721 | 119.8830 / 418.4070 / 119.8665 | 133.3977 / 186.0930 / 133.3845 | 133.1146 / 185.7260 / 133.1057 | 133.5075 / 185.9310 / 133.5058 |
| 8192 | phi4 | 7 | 105.4090 / 211.3930 / 105.4019 | 54.5150 / 215.8620 / 54.4990 | 60.8618 / 421.4660 / 60.7957 | 132.9926 / 185.6300 / 132.9837 | 133.6129 / 186.1960 / 133.6034 | 132.5835 / 185.3870 / 132.5768 |
| 8192 | phi8 | 1 | 154.9680 / 154.9610 / 154.9603 | 154.8049 / 154.7970 / 154.7963 | 408.0510 / 408.0390 / 408.0385 | 184.2895 / 184.2700 / 184.2684 | 155.5153 / 155.5030 / 155.5011 | 155.5154 / 155.5090 / 155.5077 |
| 8192 | phi8 | 2 | 106.2118 / 159.3940 / 106.0705 | 106.6654 / 159.4980 / 106.6571 | 235.5450 / 413.9390 / 235.3401 | 133.7444 / 186.7110 / 133.7359 | 105.1182 / 157.7060 / 105.0814 | 104.2880 / 157.4990 / 104.2813 |
| 8192 | phi8 | 3 | 105.9802 / 158.8260 / 105.8360 | 53.8288 / 160.0610 / 53.8277 | 176.2227 / 414.0700 / 176.2136 | 133.5123 / 186.2350 / 133.5108 | 105.0899 / 157.7710 / 105.0584 | 53.1578 / 158.6110 / 53.1388 |
| 8192 | phi8 | 4 | 105.3460 / 158.3050 / 105.3389 | 53.6623 / 159.4650 / 53.6608 | 119.8025 / 418.5300 / 119.7822 | 133.8536 / 186.3620 / 133.8453 | 105.2818 / 157.9710 / 105.2801 | 53.2678 / 158.8760 / 53.2588 |
| 8192 | phi8 | 7 | 105.5337 / 158.6370 / 105.5261 | 53.8532 / 159.6250 / 53.8492 | 61.0620 / 419.6000 / 60.5402 | 134.2517 / 187.0070 / 134.2410 | 105.3922 / 157.9270 / 105.3361 | 53.4898 / 159.0570 / 53.4770 |
| 8192 | s7 | 1 | 362.6734 / 362.2700 / 362.2693 | 360.5941 / 360.5800 / 360.5777 | 407.0775 / 407.0620 / 407.0609 | 182.4083 / 182.3980 / 182.3971 | 182.7041 / 182.6950 / 182.6944 | 182.8711 / 182.8570 / 182.8572 |
| 8192 | s7 | 2 | 212.6912 / 371.8360 / 212.6843 | 214.6300 / 373.2710 / 214.5362 | 234.9432 / 413.7430 / 234.9195 | 131.6113 / 184.1130 / 131.6005 | 132.0803 / 184.6000 / 132.0725 | 131.6154 / 184.2620 / 131.6082 |
| 8192 | s7 | 3 | 159.1038 / 371.1550 / 159.0948 | 160.3694 / 373.5220 / 160.3624 | 176.4872 / 414.4890 / 176.4775 | 132.2564 / 184.9100 / 132.2541 | 131.6200 / 184.4870 / 131.6118 | 131.6540 / 184.1700 / 131.6466 |
| 8192 | s7 | 4 | 159.8859 / 373.8880 / 159.8502 | 108.2916 / 375.5510 / 108.2845 | 120.2021 / 419.6470 / 120.1964 | 131.8550 / 184.3500 / 131.8336 | 131.7510 / 184.7150 / 131.7441 | 131.8730 / 184.7220 / 131.8647 |
| 8192 | s7 | 7 | 106.1633 / 373.9920 / 106.1616 | 54.4999 / 375.5630 / 54.4984 | 61.3543 / 421.5590 / 61.2665 | 131.8071 / 184.6900 / 131.8050 | 131.9400 / 184.5530 / 131.9240 | 131.7823 / 184.3150 / 131.7746 |

## Conditional stage counts

Intervals are pointwise, equal-tailed 99% exact binomial intervals. The reference is the uniform-unit rate for the corresponding root or strong test. A dash marks an unreached stage or a stage with a different sampling law.

| N | Selected | Stage | Passed / entered | 99% interval | Uniform-unit reference |
|---:|---|---:|---:|---|---|
| 18473200051539750301 | Phi4 | 1 | 500,255 / 2,000,000 | [0.249339, 0.250917] | 1/4 |
| 18473200051539750301 | Phi4 | 2 | 31,207 / 500,255 | [0.0615046, 0.0632681] | 1/16 |
| 18473200051539750301 | Phi4 | 3 | 1,941 / 31,207 | [0.058727, 0.0658024] | 1/16 |
| 18473200051539750301 | Phi4 | 4 | 133 / 1,941 | [0.054568, 0.084637] | 1/16 |
| 18489870545298309541 | Phi4 | 1 | 500,076 / 2,000,000 | [0.24925, 0.250828] | 1/4 |
| 18489870545298309541 | Phi4 | 2 | 31,505 / 500,076 | [0.0621186, 0.0638906] | 1/16 |
| 18489870545298309541 | Phi4 | 3 | 1,977 / 31,505 | [0.059283, 0.0663538] | 1/16 |
| 18489870545298309541 | Phi4 | 4 | 116 / 1,977 | [0.0458848, 0.0736392] | 1/16 |
| 18545653312514070157 | Phi4 | 1 | 499,847 / 2,000,000 | [0.249135, 0.250713] | 1/4 |
| 18545653312514070157 | Phi4 | 2 | 31,484 / 499,847 | [0.0621053, 0.0638776] | 1/16 |
| 18545653312514070157 | Phi4 | 3 | 1,913 / 31,484 | [0.0573438, 0.0643118] | 1/16 |
| 18545653312514070157 | Phi4 | 4 | 130 / 1,913 | [0.0539654, 0.084144] | 1/16 |
| 18572076182116041841 | Phi8 | 1 | 499,334 / 2,000,000 | [0.248879, 0.250456] | 1/4 |
| 18572076182116041841 | Phi8 | 2 | 7,867 / 499,334 | [0.0153047, 0.0162145] | 1/64 |
| 18572076182116041841 | Phi8 | 3 | 121 / 7,867 | [0.0120374, 0.0193239] | 1/64 |
| 20174599212058811521 | Phi8 | 1 | 499,664 / 2,000,000 | [0.249044, 0.250621] | 1/4 |
| 20174599212058811521 | Phi8 | 2 | 7,689 / 499,664 | [0.0149434, 0.0158425] | 1/64 |
| 20174599212058811521 | Phi8 | 3 | 125 / 7,689 | [0.0127775, 0.020349] | 1/64 |
| 20906854617133152361 | Phi8 | 1 | 501,005 / 2,000,000 | [0.249714, 0.251293] | 1/4 |
| 20906854617133152361 | Phi8 | 2 | 7,881 / 501,005 | [0.0152812, 0.0161888] | 1/64 |
| 20906854617133152361 | Phi8 | 3 | 113 / 7,881 | [0.0111197, 0.0181575] | 1/64 |
| 18482222789491348291 | sqft3 | 1 | 0 / 2,000,000 | [0, 2.64916e-06] | — |
| 18482222789491348291 | sqft3 | 2 | 0 / 0 | — | — |
| 18544244232165345091 | sqft3 | 1 | 0 / 2,000,000 | [0, 2.64916e-06] | — |
| 18544244232165345091 | sqft3 | 2 | 0 / 0 | — | — |
| 18615464349840115759 | sqft3 | 1 | 0 / 2,000,000 | [0, 2.64916e-06] | — |
| 18615464349840115759 | sqft3 | 2 | 0 / 0 | — | — |
