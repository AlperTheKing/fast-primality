# A4, version 2

`a4v2` is the anchored probable-prime test of [`../README.md`](../README.md) with the improvements that were found after version 1 was frozen, merged into one program. The guarantee is the same: a prime is never rejected, and a composite is reported "probable prime" with probability at most $2^{-e}$ for the exponent $e\ge k$ that the program prints.

Against version 1, in one process on the same inputs (424 primes of 512 to 8192 bits, 72 products of two primes of equal size, targets $2^{-128}$ and $2^{-256}$):

- a **composite without small factors** is rejected in 63 to 71 percent of the time of version 1. It costs 0.92 to 0.98 Miller–Rabin rounds; version 1 spent a power in $R$ on a quarter to a third of such inputs and averaged 1.3 to 1.5 rounds;
- a **prime** is accepted in 94 percent (512 bits) to 101 percent (4096 bits) of the time of version 1 in the default order of work, and in 96 to 99 percent at every size with the option `-P`.

The mathematics is that of version 1: the same anchors, the same theorem, the same limit (32 bits of anchored order for $2^{-128}$). On the primes SQFT3 takes 3.3 to 5.2 times as long as `a4v2`, and Miller–Rabin with the same proven bound 8 to 17 times as long.

## What changed

| Change | Effect | Origin |
|---|---|---|
| The scalar chain always comes first; its first value is $a^{(n-1)/2}$, which must be $-1$. The torus chain is decided afterwards. `-P` restores the order of version 1. | composites: about one modular power instead of up to 2.6 | this version |
| The fixed chains divide out only the tested power of each listed prime ($q^\kappa\le2^{20}$), not the whole power $q^v$ | no long power per listed prime when $n\mp1$ contains a prime power above $2^{62}$ | this version, after a reviewer's measurement |
| One terminal test per fixed chain; the component of 2 first; no last correction in the membership test | primes: about 1 percent less arithmetic | Codex, `early-components` |
| Anchors of partial order: a fixed element whose $q$-part has order $q^j$, $j<v$, is kept and tested with a lifted condition | these three together: 1 to 2 percent less arithmetic on primes | Codex, `partial` |
| For $n\equiv1\bmod4$ the ring round can be tested against a root of order $2^{s+1}$, the full 2-part of $n^2-1$: one more bit of ring credit | | Codex, `dyadic` |
| The first ring round can supply one more scalar anchor at a small prime where the fixed base gave none: sometimes one scalar round less | | Codex, `partial/learn` |
| The separate torus chain is a ladder on traces: one square and one product per bit instead of two products | when that chain is run: 5 percent on the whole decision at 1024 and 2048 bits, nothing at 4096 | after Codex, `joint-ladder` |
| The table of primes is compiled in (`primes_gap.h`); no sieve per process | 0.02 to 2.4 ms per process | this version |

The studies named in the last column are Codex's experiments on version 1; they are not kept in this repository. They are built by patching `../a4.c`, which is why that file is kept unchanged and this version lives in its own directory. [Statement and proofs of every change](PROOF-v2.md)

Not merged: keeping intermediate residues of an Euler test that runs before the scan of $n\pm1$ (`quotient-prefix`: it saves the scan on composites and costs primes about 3 percent), signed word chains, PRAC traces, and the Gaussian and Eisenstein roots of `canonical-rings` (about 1 percent on primes for a second ring).

## Use

```sh
make
target/a4v2 170141183460469231731687303715884105727
target/a4v2 -k 256 -v < ../data/random_2048.txt
target/a4v2 -P -k 128 N        # N is expected to be prime
```

Output is `prime` (proved by trial division or a conclusive order certificate), `composite`, or `probable-prime error<=2^-E`. With `-v` the line also shows the plan. In the anchor lists, `3^2~1` is an anchor of partial order ($3^2$ tested, one power of 3 missing), `+J2` marks the doubled 2-part and `+L5.1` a learning step at 5 that found a root (`.0`: it did not); `chain=scalar+ladder` means that the torus chain was run after the scalar chain. Building needs a C11 compiler and GMP (`GMP_PREFIX`, default `/opt/homebrew/opt/gmp`). The certified bound assumes the operating system's random generator.

Default order or `-P`? The default rejects a composite after one modular power unless the fixed base passes $a^{(n-1)/2}=-1$, which almost no composite does; use it when the input may be composite, for example in a search for primes. `-P` lets the program start with the ring chain when that is the cheaper way to accept a prime; a composite then costs up to 2.6 powers.

## Measured cost

Apple M5 Max, portable C with GMP, the scalar Montgomery kernel of the reference SQFT3 for every program, no vector kernel, the operating system's random generator. The machine was not idle (load average 2 to 5 on 18 cores); the result files record it.

### One process, in Miller–Rabin rounds

Method of version 1: per input, three repetitions of the whole decision, of 16 Miller–Rabin rounds with uniform bases (time divided by 16) and of SQFT3 at the same target, in rotated order; medians. The primes are the 424 of `../data/holdout_*.txt`, all proved prime by ECPP. `a4v2`, `a4v2 -P` and version 1 ran at the same time on three cores.

Default order of work:

<!-- BENCH-BEGIN -->
| bits | target | primes | A4, MR rounds: mean | median | 90th percentile | max | SQFT3, MR rounds | MR / A4 | SQFT3 / A4 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | $2^{-128}$ | 100 | 7.71 | 6.73 | 11.08 | 19.3 | 25.7 | 8.3 | 3.3 |
| 1024 | $2^{-128}$ | 100 | 6.89 | 5.98 | 9.98 | 22.9 | 23.7 | 9.3 | 3.5 |
| 2048 | $2^{-128}$ | 100 | 5.38 | 4.79 | 7.16 | 12.8 | 21.6 | 11.9 | 4.0 |
| 4096 | $2^{-128}$ | 100 | 5.43 | 5.31 | 7.42 | 14.5 | 19.9 | 11.8 | 3.7 |
| 8192 | $2^{-128}$ | 24 | 5.45 | 4.23 | 7.34 | 16.2 | 19.3 | 11.7 | 3.5 |
| 512 | $2^{-256}$ | 100 | 11.51 | 10.02 | 18.29 | 28.1 | 47.7 | 11.1 | 4.1 |
| 1024 | $2^{-256}$ | 100 | 10.24 | 8.24 | 16.83 | 43.3 | 44.1 | 12.5 | 4.3 |
| 2048 | $2^{-256}$ | 100 | 7.62 | 6.65 | 11.65 | 21.0 | 39.8 | 16.8 | 5.2 |
| 4096 | $2^{-256}$ | 100 | 7.90 | 7.34 | 11.09 | 24.0 | 36.6 | 16.2 | 4.6 |
| 8192 | $2^{-256}$ | 24 | 7.97 | 6.22 | 12.21 | 27.9 | 35.5 | 16.1 | 4.5 |

With `-P`:

| bits | target | primes | A4, MR rounds: mean | median | 90th percentile | max | SQFT3, MR rounds | MR / A4 | SQFT3 / A4 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | $2^{-128}$ | 100 | 7.93 | 7.06 | 11.05 | 19.6 | 25.8 | 8.1 | 3.2 |
| 1024 | $2^{-128}$ | 100 | 6.94 | 6.09 | 10.00 | 21.9 | 23.6 | 9.2 | 3.4 |
| 2048 | $2^{-128}$ | 100 | 5.28 | 4.81 | 6.73 | 10.1 | 21.7 | 12.1 | 4.1 |
| 4096 | $2^{-128}$ | 100 | 5.21 | 4.89 | 6.82 | 13.6 | 19.9 | 12.3 | 3.8 |
| 8192 | $2^{-128}$ | 24 | 5.28 | 4.23 | 7.14 | 15.3 | 19.3 | 12.1 | 3.7 |
| 512 | $2^{-256}$ | 100 | 11.96 | 10.67 | 19.44 | 35.6 | 47.8 | 10.7 | 4.0 |
| 1024 | $2^{-256}$ | 100 | 10.29 | 8.37 | 16.85 | 43.3 | 44.0 | 12.4 | 4.3 |
| 2048 | $2^{-256}$ | 100 | 7.57 | 6.66 | 11.54 | 18.8 | 40.7 | 16.9 | 5.4 |
| 4096 | $2^{-256}$ | 100 | 7.60 | 7.12 | 10.46 | 23.4 | 36.6 | 16.8 | 4.8 |
| 8192 | $2^{-256}$ | 24 | 7.91 | 5.69 | 14.08 | 27.6 | 35.4 | 16.3 | 4.5 |

MR / A4 compares with 64 Miller–Rabin rounds at $2^{-128}$ and 128 rounds at $2^{-256}$; SQFT3 runs 8 and 15 rounds.

Time on the same primes as a fraction of version 1 (totals over each panel, $2^{-128}$ / $2^{-256}$):

| bits | primes | `a4v2` | `a4v2 -P` |
|---:|---:|---:|---:|
| 512 | 100 | 0.94 / 0.94 | 0.97 / 0.98 |
| 1024 | 100 | 0.96 / 0.95 | 0.96 / 0.96 |
| 2048 | 100 | 0.99 / 0.98 | 0.97 / 0.97 |
| 4096 | 100 | 1.01 / 1.01 | 0.97 / 0.97 |
| 8192 | 24 | 1.01 / 0.99 | 0.98 / 0.99 |

The default order wins up to 1024 bits because the torus chain is bought only after the scalar anchors are known; from 4096 bits on, the single chain of `-P` for both sides is worth up to 4 percent.

Rejecting a composite without small factors (24 products of two primes of equal size per width, `data/semiprimes_*.txt`), in Miller–Rabin rounds:

| bits | target | composites | `a4v2` | `a4v2 -P` | version 1 | SQFT3 |
|---:|---|---:|---:|---:|---:|---:|
| 1024 | $2^{-128}$ | 24 | 0.98 | 1.36 | 1.53 | 0.89 |
| 1024 | $2^{-256}$ | 24 | 0.98 | 1.36 | 1.45 | 0.87 |
| 2048 | $2^{-128}$ | 24 | 0.93 | 1.27 | 1.32 | 0.86 |
| 2048 | $2^{-256}$ | 24 | 0.93 | 1.39 | 1.44 | 0.86 |
| 4096 | $2^{-128}$ | 24 | 0.92 | 1.30 | 1.31 | 0.87 |
| 4096 | $2^{-256}$ | 24 | 0.92 | 1.34 | 1.36 | 0.88 |

SQFT3 starts its power before any scan of $n\mp1$; in `a4v2` the scan comes first and costs up to a tenth of the power. That is the difference between the two columns.
<!-- BENCH-END -->

For comparison, on the same 424 primes and machine: FLINT's Baillie–PSW test (`fmpz_is_probabprime_BPSW`, one thread, no proven bound) took 0.11, 0.46, 3.2, 21 and 127 ms at 512 to 8192 bits, that is 3.3, 2.8, 2.7, 2.2 and 1.7 Miller–Rabin rounds, so `a4v2` at $2^{-128}$ takes 2.0 to 3.2 times as long (`results/bpsw_flint_1worker.txt`, `data/bpsw_time.c`). FLINT's elliptic-curve prover (one thread, proof only) took 0.027, 0.25, 3.5 and 56 s on the first ten primes at 512 to 4096 bits, 130 to 1270 times the time of `a4v2` on the same primes (`results/ecpp_flint_1worker.txt`).

Reproduce with `data/run_bench.sh` and `python3 data/table.py primes v2` (or `v2P`, `v1`; `reject semi-v2` prints the composites in Miller–Rabin rounds; on a composite the driver's Miller–Rabin call stops at its first witness, so one round is 16 times its column `mr1_ms`). Raw lines are in `results/`.

### Whole processes, against version 1 and the other builds

One fresh process per decision, on 36 primes and 24 balanced semiprimes at each of 1024, 2048 and 4096 bits, both targets, 11 programs, five repetitions in rotated order; per input the median, minus the launch time of the same program on a trivial input; 19 800 decisions, none disagreeing with the label. The table gives the mean time as a fraction of version 1, for $2^{-128}$ / $2^{-256}$.

| Input | Program | 1024 bits | 2048 bits | 4096 bits |
|---|---|---:|---:|---:|
| prime | `a4v2` | 0.95 / 0.93 | 0.96 / 0.96 | 0.98 / 0.98 |
| prime | `a4v2 -P` | 0.95 / 0.92 | 0.93 / 0.95 | 0.95 / 0.95 |
| prime | Codex, ungated (`early-components`) | 0.99 / 0.98 | 0.97 / 0.96 | 0.97 / 0.96 |
| prime | Codex, Euler first (`joint-ladder/scalar-native`) | 1.00 / 0.98 | 0.97 / 0.97 | 0.99 / 0.98 |
| prime | Codex, extra rings, version 1 order (`canonical-rings`, unsplit) | 0.99 / 0.96 | 0.96 / 0.95 | 0.95 / 0.95 |
| prime | SQFT3 | 3.04 / 3.63 | 3.65 / 4.57 | 3.62 / 4.61 |
| semiprime | `a4v2` | (0.74 / 0.88) | 0.71 / 0.66 | 0.68 / 0.66 |
| semiprime | `a4v2 -P` | (0.99 / 0.98) | 0.90 / 0.93 | 0.94 / 0.95 |
| semiprime | Codex, ungated | (1.29 / 1.35) | 1.01 / 1.04 | 1.00 / 1.01 |
| semiprime | Codex, Euler first | (0.70 / 0.58) | 0.76 / 0.70 | 0.73 / 0.71 |
| semiprime | SQFT3 | (0.47 / 0.46) | 0.61 / 0.59 | 0.64 / 0.62 |

Mean times of `a4v2` on the primes: 1.32 / 1.94 ms, 6.91 / 10.10 ms and 48.5 / 70.1 ms; version 1: 1.38 / 2.10, 7.21 / 10.58 and 49.4 / 71.2 ms. On the semiprimes at 2048 and 4096 bits: 1.24 / 1.25 ms and 8.52 / 8.44 ms. The 1024-bit semiprime figures are in brackets because such a decision takes about 0.2 ms, a tenth of the launch time that is subtracted, and the ratios moved between two runs (`a4v2`: 0.57 to 0.88); the table of the previous section is the measurement to use there. A process of version 1 also sieves its prime table (0.02 to 2.4 ms), which `a4v2` does not.

Limits of these numbers: as for version 1. They are means over random primes and over products of two random primes. Inputs whose $n^2-1$ has few small prime factors cost more and are handed to SQFT3. Inputs with a very smooth $n-1$ or $n+1$ also cost more, because every listed prime needs its component of the fixed chain: the factorial prime $166!-1$ (990 bits) takes 23 Miller–Rabin rounds (version 1: 140), $340!+1$ takes 7 (version 1: 50).

## What is proved and how it was checked

The bound is Theorem′ of [PROOF-v2.md](PROOF-v2.md): the Theorem of `../PROOF.md` with Lemmas 2′ and 3′ for the three refinements that change an acceptance condition. The changes of order and the removed arithmetic do not change the set of accepted inputs.

<!-- CHECKS-BEGIN -->
| Check | Result |
|---|---|
| Exact acceptance counts of the program on small moduli (`ref/check_counts.py`): for 1 419 odd composites below 4000, every admissible base, 17 option sets and two targets, 1 484 distinct plans reach the random rounds; for 987 of them every scalar base and every element of $R$ was put through the acceptance code and the exact probability of "probable prime" compared with $2^{-e}$ | 0 violations; the bound of the ring round is attained |
| the 848 primes of `../data` (proved by ECPP, `../data/ecpp_index.jsonl`), 512 to 8192 bits, ten option sets, two targets (`ref/primes_check.py`) | 16 960 decisions, all accepted with $e\ge k$; with `-P` all 1 696 plans equal those of Codex's build of the same refinements |
| 127 certified vectors, 967 constructed composites, 72 inputs of the validation panel (`ref/composites_check.py`) | 82 610 decisions, no mismatch, no composite accepted |
| Every odd $n<10^5$ without trial division in ten option sets; the ladder against the chain in $R$; the prime table (`a4v2 selftest`) | all primes accepted, no composite accepted; 3 192 powers equal |
| Address and undefined-behaviour sanitizers on the self-test, counts, primes and composites | no report |
| Nine independent reviews: Codex and Neon as referees of the note and of the conformance of the program; seven reviewers with their own enumerations of the lemmas (62 867 cases of anchors of partial order, 371 million ring elements for the doubled 2-part), an independent implementation that reproduces every counted line, a white-box harness (30 million queries), sanitizer instruments, and 6 725 primes of special shapes | no error in the bound or the program; all remarks worked in |
<!-- CHECKS-END -->

`make check` reruns the self-test and the exact counts (about ten minutes on eight cores); `make check-primes` the positive panels and the composites.

## Later experiments (not in this tree)

Commit `537f7fa` contains a longer version of `a4v2.c` with additions by Codex: a cubic condition in the scalar rounds when $3\,\|\,n-1$, fixed roots of order eight and three for $n\equiv59\bmod120$ with a fifth root learnt in the first round, the answer `prime` when the verified orders leave no room for a prime factor below $\sqrt n$, reuse of the scalar chain by the SQFT3 fallback, and shared arithmetic in the kernel. On random primes it was within a few percent of this program; in the class $n\equiv59\bmod120$ it needed about a quarter less arithmetic. Independent reviews of that version found its new branches sound as far as they were tested, but also one defect (when the learning step of `PROOF-v2.md`, Section 7, meets the cubic condition, the printed exponent can exceed the proved one by up to six bits, while the target $k$ is still met), and proofs that are missing or incomplete for some of its credits. It is therefore not part of this tree. Its source and proof notes: `git show 537f7fa:speedup/anchor4/v2/a4v2.c`, `git show 537f7fa:speedup/anchor4/v2/paper-evidence/proof.md`.

## Files

| Path | Contents |
|---|---|
| `a4v2.c` | the test, the Miller–Rabin and SQFT3 baselines, the timing driver, the exact counter |
| `primes_gap.h`, `gen_primes.py` | the compiled table of primes below $2^{20}$ and its generator |
| `PROOF-v2.md` | what changed, with proofs; refers to `../PROOF.md` |
| `ref/` | `check_counts.py` (exact acceptance counts of the program on small moduli), `primes_check.py`, `composites_check.py` |
| `data/`, `results/` | semiprimes of the timing panels (the primes are in `../data`), the constructed composites of the checks, timing lines, `table.py` |
