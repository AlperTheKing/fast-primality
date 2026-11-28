# Timing protocol v2

Run from the crate checkout on macOS with Python 3, a C compiler, GMP 6.3.0 and FLINT 3.5.0. The timing command creates a new output directory and verifies the selected corpus before measurement. This example selects the two smoke sizes.

```sh
cargo build --release --offline --locked
target/release/grhprime bench --bits 1024,2048 --seed 20261127 --out bench/my-run
```

Omitting `--bits` selects all nine corpus sizes. For each size, every shuffled block includes one call for every input and applicable method. The order seed controls interleaving and stack offsets. The default block count is 32 through 2048 bits and 16 above 2048 bits. A larger `--reps` increases the count. Sixteen visits at the largest sizes let every method visit every offset. Each group of 16 blocks traverses a shuffled set of distinct offsets from 0 to 16 KiB, all multiples of 64 bytes.

The scalar campaign times eight decision columns. The fast kernel supplies both base laws for ours and the wide powers for mr7-neon. The reference decision runs through 4096 bits. The five units time GMP wide, GMP base 2, fast wide, fast short and reference short on every input and size. Their exponent is (N−1)/2. Prime unit checks use the symbol of the base. Composite unit checks use a second arithmetic implementation. Preparing and checking operands take place outside the timed unit. Decision columns include their own setup and OS sampling. Every verdict is checked against the corpus.

Run the nine-size campaign from the crate root using the following commands. The launcher persists per-size results, reduces completed sizes, and archives exact sources plus commands, digests and load readings. Set the job inventory to the other known project jobs. The scalar run requires exclusive use among this project's jobs.

```sh
CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 cargo build --release --offline --locked --bin grhprime --example sampling_cost
GRH_CONCURRENT_JOBS='[]' python3 -B bench/campaign_2b1.py single
GRH_CONCURRENT_JOBS='[]' python3 -B bench/campaign_2b1.py threads
GRH_CONCURRENT_JOBS='[]' python3 -B bench/campaign_2b1.py sampling
```

Each sampling stratum uses 10,000 retained production bases, individual symbol timings on fresh operands, the CPU cost of 10,000 prepared symbol evaluations in one interval, and a clock-pair timing control. The raw histogram preserves every timing and its multiplicity.

Each raw row has before/after readings of the calling thread's CPU clock and the process's hardware counters. The latter come from `proc_pid_rusage` with `RUSAGE_INFO_V4` in the single-thread process. The archive checks the differences, verdicts, round associations, block membership and offset coverage before reducing the samples.

| File | Contents |
|---|---|
| `samples.csv`, `rounds.csv` | Every observation, identified by input, method, block, position and stack offset, plus timings for explicit rounds |
| `summary.csv` | Per-input sample count, minimum and median CPU ns, minimum cycles, median instructions, and median of the per-offset minima |
| `offsets.csv` | Per-input, per-method statistics at each individual stack offset |
| `class_means.csv`, `tables.md` | Arithmetic means of individual minima for each prime class and the composites, with GMP on primes also split by (5/N) |
| `round_summary.csv` | Minimum and median sampling, power and round CPU times of explicit rounds |
| `manifest.json`, `inputs.tsv`, `verification.txt` | Scheduling and build metadata, digests, selected inputs and verifier output |

A per-input ratio divides minimum cycle counts for that input. Each class ratio divides the two class means for the same primes, including within each GMP sign stratum. The wide GMP unit supplies the common exponentiation denominator for every input. The CSV also provides ratios to mr7, which is present on composites. The seven extra bases in gmp31 are determined by the input. Neither GMP policy nor the FLINT policy has a proven per-input error bound. Seven independent uniform wide draws give mr7 the 4⁻⁷ bound in the random-bit model.

See the [corpus and verifier](corpus/README.md) and [round-2a measurements](../REPORT_2a.md).

## Threaded decisions

The threaded driver takes one input and its expected class. It shuffles the three methods and requested worker counts within each block and checks each verdict. To reproduce the 1024-bit prime smoke run, use

```sh
target/release/grhprime thread-bench --file bench/corpus/inputs/1024-phi8-plus-0.txt --expect prime --threads 1,2 --reps 3 --seed 20261127
```

`--threads` accepts a comma-separated subset of 1, 2, 3, 4 and 7. The default is 1. The caller runs rounds and starts at most k−1 other threads. The gated schedule completes the first check before launching the remaining rounds. At k greater than one, eager can start up to k rounds immediately. The threaded mr7-neon baseline draws independent wide bases and stops starting new rounds after observing a failure. Active powers finish before return.

Each CSV row records monotonic wall time, elapsed process CPU from `CLOCK_PROCESS_CPUTIME_ID`, every participating lane’s measured CPU in nanoseconds (caller first), serial CPU, ideal-parallel latency, and one-minute load before and after the decision. Ideal latency is serial CPU plus the largest participating lane CPU. For k greater than one, the gated first round belongs to the serial part. Both timers include setup, witness sampling and worker startup and join. Parsing, load reads and CSV output are outside the timers. The smoke inputs and measured times appear in the [threaded results](results-2a/threads/smoke.md).

## Stack probe and deterministic proof

The probe holds the 4096-bit modulus, wide base, exponent and output storage fixed. It writes every counter reading and the lowest three cycle counts at each offset.

```sh
target/release/grhprime bench --probe-stack bench/fixtures/4096-phi8.txt --out bench/my-probe
```

The deterministic prime-base proof has a separate CLI entry. It uses the pre-screens, an exact perfect-power test and the one-limb kernel for every prime base through the GRH cutoff. Up to four workers share prime-base segments. A prime proved by the scan reports `prime_base_limit`, the number of tested bases in `rounds_run`, and `bound_basis="GRH"`. The exact word-size path supplies its own verdict for small inputs. [Proof and measured cost](../REPORT_2a.md#deterministic-prime-base-proof)

```sh
target/release/grhprime --method miller --threads 4 --file bench/corpus/inputs/1024-s7-minus-0.txt
```

## Round-1 fixtures and tools

The following instructions describe the original fixture set and its archived results. Protocol v2 uses `bench/corpus/`.

## Certificates

The fixture files are hexadecimal integers with a final newline. To verify every frozen integer before using it, run

```sh
python3 -B bench/fixtures.py
```

The verifier compiles a small helper against GMP. For regeneration in an empty directory, run

```sh
mkdir -p bench/rebuilt
python3 -B bench/fixtures.py --generate --fixtures bench/rebuilt
```

For the certificates using the fixed root exponents, let `q = 2^m − 1`, `F = q^power`, and `N = kF + 1`. The root exponent m is tested by trial division. Primality of q is certified by the standard recurrence starting with 4, iterating `s ← s² − 2 (mod q)` exactly m−2 times and checking a zero residue. The verifier checks `F² > N`, `2^(N−1) = 1 (mod N)`, and `gcd(2^((N−1)/q) − 1, N) = 1`. For every prime divisor r of N the order of 2 modulo r then contains the full q-part of N−1. In particular F divides r−1 and r exceeds √N. This certifies N. Each semiprime's two distinct factors have their own prime certificates and exactly half its bit length.

A seeded SHAKE256 output determines a dense multiplier starting point for every prime except the 16384-bit Phi4 input. The arithmetic progression increments the multiplier by eight. The certificate records the offset of the first verified prime found after sieving. The three prime fixtures have residues 1, 5 and 3 modulo 8. In each size the semiprime is the product of the 1 and 5 modulo 8 half-size primes. The two highest bits of each intended half-size factor are set to give the products the requested exact bit lengths. The corpus contains one integer per class and size. Its distribution differs from sampling all odd integers.

When the five sizes were measured in separate runs, their two manifests retain the periods of observation, hashes, and independent schedule starts. To regenerate the combined table and index in a new directory, run

```sh
python3 -B bench/index.py bench/reproduction-index bench/results-final-1024-8192 bench/results-final-16384
```

The 16384-bit Phi4 input uses the shared vector `prime_16384_m5_0` with generation seed 2772659042. Its frozen raw certificate SHA-256 is `7d6f3bda8387de8f1032a4e1905102ae7414da4afa7c3f410c7b4d0d7c868676`. The source search in the local dense progression had not finished when this certificate became available. The raw file contains the generator arguments, nine linked factor steps, a trial-size leaf and the top-level witness. Starting with exact trial division of the leaf, the verifier checks at each parent n that its certified child q divides n−1, q² > n, a^(n−1) = 1 modulo n and gcd(a^((n−1)/q)−1,n) = 1. It checks the top size and residue as well.

The standard regeneration command above imports that raw proof into the rebuilt directory. To rerun its seeded prime search and compare all ten proof steps and the leaf byte for byte, use

```sh
python3 -B bench/chain/replay.py
```
