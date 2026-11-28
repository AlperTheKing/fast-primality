# Round 2a timing results

The 1024- and 2048-bit smoke covered all 40 inputs in those strata, with 18 primes and two composites at each size. All six decisions matched their certificates and all prime unit residues passed. The campaign recorded **9,984 samples** across 312 input/method combinations, 32 samples per combination and two visits per offset. The one-minute load was 143.53 at the start and 169.00 after reduction. [Run manifest](bench/results-2a/single/manifest.json)

## Certified timing corpus

| Bits | Primes 1 mod 8 | Primes 5 mod 8 | Primes 3 mod 4 | (5/N) + / − in each class | Composites |
|---:|---:|---:|---:|---:|---:|
| 512 | 2 | 2 | 2 | 1 / 1 | 2 |
| 768 | 2 | 2 | 2 | 1 / 1 | 2 |
| 1024 | 6 | 6 | 6 | 3 / 3 | 2 |
| 1536 | 2 | 2 | 2 | 1 / 1 | 2 |
| 2048 | 6 | 6 | 6 | 3 / 3 | 2 |
| 3072 | 2 | 2 | 2 | 1 / 1 | 2 |
| 4096 | 6 | 6 | 6 | 3 / 3 | 2 |
| 8192 | 4 | 4 | 4 | 2 / 2 | 2 |
| 16384 | 2 | 2 | 2 | 1 / 1 | 2 |

All 96 primes and 18 composites passed the independent verifier. Seventeen primes reuse round-1 fixtures byte-for-byte, 49 more reuse certified chains from the local vector archive, and 30 were found by seeded progression search. The final 16384-bit 5-mod-8 positive-sign prime was at offset 2045. The complete manifest SHA-256 is `c8f81eb6d952d03ac158a295cb9510a788e198a1c8293152c2feca13d6f651ef`. The verified hashes cover the hexadecimal file bytes, including the final newline. [Manifest](bench/corpus/manifest.csv) · [Proof criteria and construction commands](bench/corpus/README.md) · [Strict verification of all inputs](bench/corpus/verification.json)

Every composite is a product N = pq of distinct certified half-size primes with N ≡ 3 modulo 4 and gcd(p−1,q−1) = 2. Every admissible base fails the first strong round for such N. The verifier also checks all four guarded pre-screens and the failure of the base-2 power. In a separate all-size exercise, all 108 scalar decisions rejected, and every explicit round counter was one. The native calls expose a verdict only. Their one-power interpretation follows from the verified factors, base-2 failure and library paths given in the brief. [All six decisions on all 18 composites](evidence/round2a/composites.csv) · [Composite proof](bench/corpus/README.md)

## Single-thread protocol

The release bench runs six decisions on each certified input and two power units on each prime. A block interleaves all applicable (input, method) pairs at one stack offset. Every 16-block rotation visits 16 different multiples of 64 bytes, including 0 and 16 KiB. The recorded seed determines both block offsets and the order within each block. The randomized decision columns and both units draw from the OS sampler. Each unit times the power after preparing its base, exponent and output storage. The power result must equal the sign predicted by the base's symbol modulo the certified prime.

Explicit per-round timings are retained for 19,200 rounds. Each decision includes the pre-screens, setup, sampling and work of its normal single-thread entry point, as applicable to that method. Rust consumes and checks the returned verdict from every baseline call. The C trampoline takes readings on the offset stack around the callback. The thread CPU interval is nested inside the process counter interval, which also includes the clock reads. The raw readings and their differences are archived for each sample. The complete campaign runs with one thread.

Per-input statistics include minimum and median CPU ns, minimum cycles, median instructions, sample count and median of the 16 per-offset minima. The class estimator first takes the minimum for each prime and then averages those minima with equal weight per prime. A cycle ratio divides class means for the same set of primes. The sign-specific GMP rows use a denominator from the same sign. The unit readings let both time and cycles be expressed per exponentiation at each size. [Raw samples and run manifest](bench/results-2a/single/) · [Tables in ms, cycles and wide units](bench/results-2a/single/tables.md) · [Per-input rows](bench/results-2a/single/summary.csv) · [Per-offset rows](bench/results-2a/single/offsets.csv)

### Decision costs in wide-base exponentiations

| Bits | Class | Primes | ours-short | ours-wide | mr7 | gmp24 | gmp31 | flint | unit-wide | unit-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | phi4 | 6 | 3.7420 | 4.1236 | 7.0072 | 4.2702 | 11.2661 | 2.9116 | 1.0000 | 0.9155 |
| 1024 | phi8 | 6 | 2.8221 | 3.1103 | 7.0417 | 4.2874 | 11.3076 | 2.9273 | 1.0000 | 0.9203 |
| 1024 | s7 | 6 | 6.5090 | 7.0303 | 7.0119 | 4.2829 | 11.2962 | 2.9364 | 1.0000 | 0.9176 |
| 2048 | phi4 | 6 | 3.5449 | 4.0584 | 7.0286 | 3.8394 | 10.9097 | 2.8448 | 1.0000 | 0.8791 |
| 2048 | phi8 | 6 | 2.6553 | 3.0410 | 7.0378 | 3.8352 | 10.9128 | 2.8491 | 1.0000 | 0.8769 |
| 2048 | s7 | 6 | 6.1921 | 7.0325 | 7.0478 | 3.8427 | 10.9307 | 2.8507 | 1.0000 | 0.8784 |

At 1024 bits the mean minimum gmp24 cycle counts in the negative-sign strata were 3.111–3.116 million across the three classes, versus 3.446–3.455 million at positive sign. At 2048 bits the corresponding ranges were 18.611–18.632 and 20.57–20.61 million (rounded). The gmp31 column adds seven bases fixed by the input and carries no proven error bound. The seven OS-random wide rounds in mr7 have the 4⁻⁷ bound under independent uniform draws. The timing tables assign no new bound to the short procedure. [GMP sign strata and both cycle denominators](bench/results-2a/single/class_means.csv)

## Fixed-operand stack probe at 4096 bits

One certified prime, one wide base, exponent (N−1)/2 and one reusable output buffer were held fixed for all 256 calls. Each of 16 visits traversed all offsets in a fresh shuffled order. The minimum at 0 bytes was 40,039,185 cycles, **11.36% above** the minimum of 35,954,224 cycles at 10,880 bytes. Those offsets retained both extrema when the first and last eight visits were reduced independently. Their gaps were 11.06% and 12.15%. Across all offsets the median absolute change in an offset's minimum between halves was 0.43% relative to its second-half minimum. Median instruction counts across offsets spanned 192,299,790.5 to 192,535,415.5, a 0.12% range. This reproduces a placement-dependent spread above the within-offset variation in this run. The cause remains undetermined. [Fixed operands](bench/results-2a/stack-probe/probe_operands.txt) · [All readings](bench/results-2a/stack-probe/probe_samples.csv) · [Lowest three and split-half minima by offset](bench/results-2a/stack-probe/probe_summary.csv)

## Threaded decisions

The caller performs work in one lane and starts at most k−1 additional workers. The gated anchored procedure checks its first result before starting the remaining rounds. The eager procedure can start them together. The mr7 baseline runs up to seven independent wide rounds. A failed round cancels pending work and all in-flight workers finish before the decision returns. Each CSV row includes the monotonic wall interval, whole-process CPU ns, and the one-minute load immediately before and after that decision. The process CPU clock covers the calling thread, workers and thread creation and joining. [Per-decision CSVs and table of medians](bench/results-2a/threads/smoke.md)

The 96 threaded decisions covered one 1-mod-8 prime and one composite at each smoke size. The table gives the per-method median wall / total CPU milliseconds on the primes. Each cell uses three decisions. Counts 1 and 2 shared one run per input, and 3 and 4 shared another. Both load readings were 152.84 throughout the first set and 198.72 throughout the second. The large changes in wall time between cells reflect observations under that load. These runs establish functionality. The quiet-machine speedup campaign is pending.

| Bits | Input | k | Decisions per method | Gated | Eager | mr7 | 1-min load |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1024 | prime | 1 | 3 | 0.708 / 0.707 | 0.979 / 0.979 | 1.749 / 1.748 | 152.84–152.84 |
| 1024 | prime | 2 | 3 | 1.207 / 1.075 | 0.769 / 0.761 | 1.956 / 2.836 | 152.84–152.84 |
| 1024 | prime | 3 | 3 | 1.972 / 1.377 | 0.930 / 0.882 | 1.915 / 2.862 | 198.72–198.72 |
| 1024 | prime | 4 | 3 | 0.885 / 0.780 | 1.449 / 1.291 | 14.641 / 2.713 | 198.72–198.72 |
| 2048 | prime | 1 | 3 | 9.483 / 5.019 | 60.495 / 5.423 | 52.383 / 17.382 | 152.84–152.84 |
| 2048 | prime | 2 | 3 | 4.794 / 5.516 | 17.950 / 6.535 | 36.960 / 14.562 | 152.84–152.84 |
| 2048 | prime | 3 | 3 | 11.759 / 8.657 | 5.674 / 9.744 | 13.000 / 14.197 | 198.72–198.72 |
| 2048 | prime | 4 | 3 | 10.335 / 6.201 | 4.445 / 7.954 | 13.288 / 17.371 | 198.72–198.72 |

Each prime completed three, three and seven rounds in the gated, eager and mr7 columns respectively. The per-decision files also show one composite decision per policy, input and k. The driver accepts k = 7. The session limit was four, so there is no seven-worker measurement.

## Deterministic prime-base proof

The proof mode applies the existing exact small-input handling and pre-screens, then the exact perfect-power test. On a remaining input it tests each prime base through an integer cutoff. A completed pass returns `prime` with `bound_basis="GRH"`. The analytic premise is the GRH assumed by Theorem 1.1(1) of version 3. [Theorem statement, page 2](https://arxiv.org/pdf/1309.3595v3#page=2)

### Cutoff after trial division

Write L = ln N and h = ln L. Every surviving prime factor p is at least 1009. Since the product of the distinct prime factors divides N, ω(N) ≤ L/ln(1009). Also Σ log(p)/(p−1) ≤ Σ log(p)/1008 ≤ L/1008. Substituting the latter upper bound in the theorem's subtracted sum gives the lower bound

```text
A₋ = max(0, 2h − 8/5 − L/1008).
```

In B the coefficient of A is negative. Substituting A₋ and the upper bound on ω in the indicated directions gives

```text
B(N) ≤ B₊ = max(0, 2h + 3 + 2h²/ln(1009) − 2A₋).
```

Thus the least prime outside any proper subgroup of the units and coprime to N is at most (L + B₊)². The implementation evaluates this expression with FLINT real balls and takes the ceiling of the upper endpoint. The odd inputs reaching the bound exceed 2⁶⁴ and therefore satisfy the theorem's N ≥ 3000 condition. [Theorem 1.1(1)](https://arxiv.org/pdf/1309.3595v3#page=2)

### Why a base outside a proper subgroup must fail

Suppose a remaining N is composite. Unique factorization and the exact perfect-power check imply that N has at least two distinct prime divisors. Write N−1 = 2ˢd with d odd and t = min over p dividing N of v₂(p−1). Define H as the preimage of the subgroup {1,−1} of units modulo N under the power map a ↦ a^(2^(t−1)d).

Every passing base belongs to H. If aᵈ = 1 modulo N, the claim follows directly. Otherwise a^(2ʲd) = −1 modulo N for some j. Modulo each prime divisor p, the order of aᵈ is then exactly 2^(j+1), so j ≤ t−1. The defining power for H gives either −1 or 1 modulo N. To see H is proper, choose a prime p attaining t and a residue of order 2ᵗ modulo p. Lift it to a unit modulo the p-power part of N, and prescribe 1 on all the other prime-power components. The simultaneous congruences have a unit solution. Its defining power for H is −1 modulo p and +1 modulo another prime divisor, so it is outside H. The theorem supplies a failing prime base within the cutoff. On a prime, every coprime base passes the strong test.

The perfect-power predicate uses exact integer roots. An integer power with exponent e ≥ 2 has an exact r-th root for some prime r dividing e, which includes all composite prime powers. An independent reason they cannot pass the full scan is the unconditional 1979 squarefreeness theorem, Theorem 2. For N ≠ 4, if every prime a < (ln N)² satisfies a^(N−1) = 1 modulo N, N is squarefree. Every strong pass implies that congruence, and our cutoff includes this range. [GMP exact power test](https://gmplib.org/manual/Perfect-Power-Algorithm.html) · [Squarefreeness theorem, p. 86](https://doi.org/10.1016/0020-0190%2879%2990149-2)

### Measured proof time and estimates

On the certified 1024-bit `s7-minus-0` prime, the cutoff was **512,873**. Both complete scans tested all **42,504 primes** through that cutoff and returned `prime` with the GRH basis. Each entry below is one complete call. The Rust CPU measurement sums the calling thread and worker execution intervals. The single-thread native comparison measures the process CPU clock. Parsing is outside the timers. [One-worker result](bench/results-2a/proof/k1.json) · [Four-worker result](bench/results-2a/proof/k4.json) · [Native proof result](bench/results-2a/proof/flint.csv)

| 1024-bit method | Workers | Wall seconds | CPU seconds |
|---|---:|---:|---:|
| Deterministic base scan | 1 | 77.167 | 10.248 |
| Deterministic base scan | 4 | 17.403 | 10.112 |
| `fmpz_is_prime` | 1 | 10.487 | 1.472 |

**Estimated serial CPU time.** For each size, the helper measured the first 128 prime bases on its own certified 3-mod-4 input. Here the strong-test odd exponent equals (N−1)/2. It checked each half-power against the independent expected sign, then multiplied mean power CPU time by the exact count of primes through the computed cutoff. The estimate treats the sampled costs as representative across the base range. It omits sieve and decision overhead and uses a single stack placement. For scale, this same calculation gives 11.03 CPU seconds at 1024 bits, where the complete serial measurement was 10.25. The 4096-bit placement probe gives an additional reason to avoid interpreting the extrapolation as precise. [Samples, cutoffs and counts](bench/results-2a/proof/estimate-inputs.csv)

| Bits | Inclusive cutoff | Prime bases | Measured mean ms per sampled power | Estimated serial CPU time |
|---:|---:|---:|---:|---:|
| 2048 | 2,042,499 | 151,883 | 1.489 | about 226 s (3.8 min) |
| 4096 | 8,139,737 | 548,515 | 11.385 | about 6,245 s (104 min) |

## Reproduction commands

The runs used arm64 macOS 27.2.1, Rust 1.95.0, GMP 6.3.0 and FLINT 3.5.0. From the crate root, using fresh output directories for the benchmark and probe, run

```sh
mkdir -p target/local-tmp evidence/round2a bench/results-2a/threads
export TMPDIR="$PWD/target/local-tmp"
export CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1
cargo build --release --offline --locked
cargo test --release --offline --locked
python3 -B bench/fixtures.py --bits 4096 --work target/local-tmp
target/release/grhprime bench --probe-stack bench/fixtures/4096-phi8.txt \
  --out bench/results-2a/stack-probe --seed 20261127
target/release/grhprime bench --bits 1024,2048 --out bench/results-2a/single --seed 20261127
python3 -B bench/check_composites.py > evidence/round2a/composites.csv
```

The corpus can be reassembled and independently checked with

```sh
python3 -B bench/corpus/make.py
python3 -B bench/corpus/verify.py
```

The four inputs for the threaded smoke were selected from the corpus manifest. The following commands reproduce the two sets of worker counts.

```sh
run_threads() {
    target/release/grhprime thread-bench --file "bench/corpus/inputs/$1.txt" \
      --expect "$2" --threads "$3" --seed 20261127 --reps "$4" \
      > "bench/results-2a/threads/$1-k$5.csv"
}
run_threads 1024-phi8-plus-0 prime 1,2 3 12
run_threads 2048-phi8-minus-0 prime 1,2 3 12
run_threads 1024-composite-0 composite 1,2 1 12
run_threads 2048-composite-0 composite 1,2 1 12
run_threads 1024-phi8-plus-0 prime 3,4 3 34
run_threads 2048-phi8-minus-0 prime 3,4 3 34
run_threads 1024-composite-0 composite 3,4 1 34
run_threads 2048-composite-0 composite 3,4 1 34
```

The proof comparison used the same 1024-bit input for both implementations. Compile the native baseline against the recorded library versions and run

```sh
mkdir -p bench/results-2a/proof
cc -O3 -Wall -Wextra -Werror bench/proof_baseline.c $(pkg-config --cflags --libs flint gmp) -o target/proof-baseline
target/proof-baseline bench/corpus/inputs/1024-s7-minus-0.txt > bench/results-2a/proof/flint.csv
target/release/grhprime --method miller --threads 1 --file bench/corpus/inputs/1024-s7-minus-0.txt > bench/results-2a/proof/k1.json
target/release/grhprime --method miller --threads 4 --file bench/corpus/inputs/1024-s7-minus-0.txt > bench/results-2a/proof/k4.json
cargo build --release --offline --locked --example base_count
target/release/examples/base_count --sample-powers bench/corpus/inputs/1024-s7-minus-0.txt \
  bench/corpus/inputs/2048-s7-minus-0.txt bench/corpus/inputs/4096-s7-minus-0.txt \
  > bench/results-2a/proof/estimate-inputs.csv
```

## Coverage and limits

- All nine corpus sizes are complete. The six-policy scalar timing campaign covered 1024 and 2048 bits. The only larger-size measurements were the placement probe, the targeted composite decisions, and the short power samples for the proof estimate.
- Above 4096 bits the scalar protocol defaults to 16 repetitions to satisfy both the nine-repetition minimum and the 16-offset coverage requirement. The estimator uses the median of per-offset minima, and also reports the median of all individual CPU observations.
- The scalar and threaded smoke measurements preceded addition of the optional proof method. The run manifest identifies the exact scalar executable and source digests. The original release executable is retained locally at `target/grhprime-timing-v2` with SHA-256 `efae3ad44733a4130203cfe4ea2d0cf0ab0dce5c1728c83ef23f3aab1e19afd3`. The final proof timings use the subsequent build. Different builds, OS-drawn bases, stack layouts and system load can change individual results.
- The threaded smoke exercised one through four workers. Seven-worker measurements and the full quiet-machine comparison are deferred. The 2048- and 4096-bit proof times are extrapolations. The constants, replacement kernel, extension-field baselines and review fixes belong to round 2b.

The final locked, offline release build and test suite passed. Twenty tests ran successfully, including the proof cutoff, prime enumeration, cancellation and existing verdict and kernel checks. The three existing extended census tests retained their ignored status. [Build log](evidence/round2a/build-final.txt) · [Test log](evidence/round2a/test-final.txt)
