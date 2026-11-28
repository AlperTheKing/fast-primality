# grhprime: shared specification, v1 (27 Nov 2026)

Three agents work on this project: Claude (lead: mathematics, verification, paper), Codex (implementation), Neon (arithmetic kernel; speed and correctness referee). This file is the single source of truth. v0 is kept in `SPEC_v0.md`. The mathematics behind every number below is in `notes/THEOREMS.md` (status lines there); do not change a constant without changing that file.

## 1. Goal and honest scope

Decide primality of one odd integer N with one-sided error: a prime is never rejected; every fixed composite N is accepted with probability at most 10^-4 over the program's own random choices (worst case for each input, not an average).

The hypothesis used is GRH for Dirichlet L-functions, now a theorem: Lean 4 statement `DirichletLZerosOnLine` in `sources/lean_src/lean/src/Statements.lean`. It enters in exactly one place, the bias lemma (THEOREMS.md, Lemma 1), which lets the bases be 64-bit primes with a proven bound.

What is established (measured or proved), and what must not be claimed:

- The theorem buys cheaper exponentiations, nothing else. Neon round 2 (`neon-kernel-r2/REPORT.md`, cycles, protocol v2): on equal kernels a one-limb base is 1.12x to 1.14x cheaper than a full-width base from 1024 to 16384 bits (1.03x to 1.09x at 256 to 768 bits). Separately, Neon's kernels beat GMP's `mpz_powm` at small sizes (2.17x at 256 bits, 1.09x at 1024, 1.00x from 2048 up); that part is engineering and is available to wide bases too.
- It does not reduce sequential squarings or rounds. For N = 3 (mod 4), seven independent strong tests are necessary (THEOREMS.md, Proposition 6). Anchoring of roots of unity (prior art: Berrizbeitia-Berry 2000, Damgard-Frandsen, Seysen 2005) brings N = 1 (mod 4) down to 4 or 3 exponentiations, unconditionally.
- Published quadratic Frobenius tests reach a proven 1e-4 at about 3 selfridges for every N (Seysen SQFT3, unrefereed) and about 3 for N = 3 (mod 4) (Mueller 2003). They are the competitors to measure, not seven-round Miller-Rabin alone.
- GMP's `mpz_probab_prime_p(N, 24)` costs 3.1 to 4.5 `mpz_powm` units (depends on size and on (5/N)), FLINT's `fmpz_is_probabprime` 2.5 to 3.0; neither has a proven bound, and `mpz_probab_prime_p(N, 31)` has none either (its extra bases are a fixed function of N). GMP special-cases base 2 in `mpz_powm` (0.85 to 0.91 units), no other short base.

## 2. Algorithm (NORMATIVE)

### 2.1 Domain and dispatch

- N <= 2^64 (and N = 2^64): exact deterministic test, verdict `prime` or `composite`. Nonpositive integers and 1: `composite` (CLI convention; mathematically neither).
- 2^64 < N < 2^131072: the procedures of 2.4 with short bases (default from `SHORT_MIN_BITS` = 768 bits; below that wide bases are the default, short bases on request). Bounds of 2.5 apply.
- N >= 2^131072: the same procedures with wide bases only.
- The exact dispatch precedes every screen: the screens of 2.2 run only for N > 2^64.

### 2.2 Exact screens, in this order (only for N > 2^64)

1. N even, or divisible by an odd prime <= 997: `composite` (a cheap filter; no proof needs it).
2. N a perfect square: `composite`.
3. 8N+1 a perfect square: `composite` (N = k(k+1)/2).
4. N = 1 (mod 8) and 16N+9 a perfect square: `composite` (N = j(4j+3) or j(4j-3)).
5. Branch: Phi8 if N = 1 (mod 8); Phi4 if N = 5 (mod 8); S7 if N = 3 (mod 4).

Which screen each proof needs (THEOREMS.md 2.3): S7 none; Phi4 squares and 8N+1; Phi8 squares, 8N+1 and 16N+9.

### 2.3 Base laws

- Short: T = 2^64. Repeat: draw three independent uniform 64-bit words (operating-system randomness, buffered per thread, every word used once), let m be their minimum, accept m if it is an odd prime by an exact 64-bit test. The law is mu(p) proportional to (T-p)^3 - (T-p-1)^3 on odd primes below T. The constants of 2.5 hold for exactly this law: no filtering of small primes, no reuse of words.
- Wide: uniform on [2, N-2] by rejection sampling.
- A base that shares a factor with N returns `composite`. In Phi4 and Phi8 a base with Jacobi symbol 0 returns `composite`; a base with symbol +1 is discarded and a fresh one drawn.

### 2.4 Procedures

N-1 = 2^s d with d odd; arithmetic modulo N. Any failed check returns `composite` (certain). Otherwise `probable_prime`.

- S7: seven bases; each passes the strong test (x = a^d; x = 1 or x = -1 or some x^(2^j) = -1, j < s).
- Phi4: four retained bases (Jacobi -1); z = a^((N-1)/4); first: z^2 = -1, store z1; later: z in {z1, -z1}.
- Phi8: three retained bases; z = a^((N-1)/8); first: z^4 = -1, store z1; later: z in {z1, -z1, z1^3, -z1^3}.

### 2.5 Bounds (proved; THEOREMS.md Theorems 2 to 5)

DELTA_FINAL = 3.1e-5 (Lemma 1: delta(N) <= (1.3023 ln N + 10.9)/2^32 < 2.7551e-5, and <= (1.465 ln N + 8.1)/2^32 <= 3.0992e-5, for 2^64 < N < 2^131072). f(x) = x + 2(1-x) delta/(1-delta).

| procedure | short bases (GRH) | wide bases (unconditional) |
|---|---|---|
| S7 | (1/4 + 3 delta/4)^7 = 6.10749012242e-5 | 4^-7 = 6.10351562500e-5 |
| Phi4 | f(1/4) f(1/16)^3 = 6.12169926379e-5 | 4^-7 |
| Phi8 | f(1/4) f(1/64)^2 = 6.15243506890e-5 | 4^-7 |
| mr7 (baseline) | | 4^-7 |

The reported `false_pass_bound` of a `probable_prime` verdict is the value in this table (rounded up as printed); short-base verdicts carry `bound_basis="GRH"`. A definitive verdict carries 0. The library baselines carry `null`.

### 2.6 Scheduling

`--threads 1`: rounds in sequence, stop at the first failure. With more threads: `gated` (first round alone, then the rest concurrently) or `eager` (all at once). The anchor is always the value of round 1. Scheduling does not change the acceptance event.

### 2.7 Deterministic proof mode (`--method miller`)

After the exact dispatch and the screens: an exact perfect-power test, trial division by all primes up to (ln N)^2, then the strong test to every prime base up to (ln N)^2 (Lamzouri-Li-Soundararajan, arXiv:1309.3595v3, Theorem 1.1(2): under GRH, for q >= 3000 without prime factors below (log q)^2, every proper subgroup of (Z/q)^* misses a prime <= (log q)^2). Verdict `prime` with `bound_basis="GRH"`. The cutoff must be computed with a rigorous upper bound for (ln N)^2. This replaces the round-2a cutoff (L + B+)^2 from Theorem 1.1(1).

## 3. Kernel (NORMATIVE interface)

The kernel is the crate `neon-kernel-r2` (Neon round 2), interface documented in `neon-kernel-r2/API.md`: `Modulus::new`, `limbs`, `pow_limb` (one-limb base), `pow_wide` (full-width base, the control), the Montgomery interface with caller scratch and the lazy double-length layer, and `sqr_quadratic_small_c`, `mul_quadratic_small_c` for Z_N[x]/(x^2 - c). The round-1 one-limb ladder of `impl/src/kernel.rs` stays available as a reference kernel for A/B measurements. Every exponentiation result is a canonical residue in [0, N).

## 4. Program interface

CLI: `grhprime [--threads K] [--schedule gated|eager] [--bases short|wide] [--kernel neon|ref] [--method ours|mr7|mr7-neon|gmp24|gmp31|flint|sqft3|rqft|miller] (N | --file PATH)`; one JSON line with `verdict`, `branch`, `rounds_run`, `bases`, `false_pass_bound`, `elapsed_ns`, `cpu_ns` (and `bound_basis` where applicable). Exit code 0 only if the verdict was written.

Baselines, callable in-process:

- `mr7`: seven strong tests with OS-random uniform wide bases and GMP `mpz_powm` (what a typical implementation does). Bound 4^-7.
- `mr7-neon`: the same on `pow_wide` (best kernel). Bound 4^-7.
- `gmp24`, `gmp31`: `mpz_probab_prime_p(N, 24)` and `(N, 31)`. No proven bound (both).
- `flint`: `fmpz_is_probabprime`. No proven bound.
- `sqft3`, `rqft`: the quadratic Frobenius tests specified in `notes/frobenius/` (round 2b-2), on the kernel's Montgomery interface. Bounds as stated there.

## 5. Evidence required before any claim

1. Kernel: differential agreement with `mpz_powm` for `pow_limb` and `pow_wide` (edge shapes of `neon-kernel-r2/REPORT.md` section 6), and the independent kernel review in `notes/kernel_review/` rerun on the integrated kernel.
2. Sampler: exact 64-bit test against a sieve and pseudoprime lists; min-of-three law exact at scaled-down T.
3. Verdicts: every record of the independent corpus `bench/vectors/` (127 records: certified primes of all classes, the regression prime P = 653*M*2^1536+1, p(2p-1), p(4p-3), k-families, Carmichael numbers including Arnault's, prime powers, psi_1..psi_13) with every method, many repetitions for the primes; agreement with GMP on >= 10^5 random odd inputs per size class.
4. Acceptance statistics on the eligible extremal composites above 2^64 (THEOREMS.md section 4 list), per stage, against the exact values.

## 6. Benchmark protocol (v2, as implemented in round 2a)

- Inputs: the certified corpus `impl-r2/bench/corpus/` (96 primes, 18 composites; classes 1 mod 8, 5 mod 8, 3 mod 4; both signs of (5/N)).
- Single-threaded process; per sample thread CPU time, process cycles and instructions; methods interleaved in shuffled blocks; at least 16 stack offsets (multiples of 64 bytes up to 16 KiB); report minimum over offsets and median of per-offset minima; ratios from cycles; exchange-rate unit columns (`mpz_powm` wide base, `pow_wide`, `pow_limb`, exponent (N-1)/2) in the same campaign.
- Threads: wall time only on a quiet machine, with the load average; under load report per-thread CPU and the critical path (largest per-thread CPU plus the serial part) as the ideal-parallel latency, labelled as such.
- Every table states each column's guarantee (proven worst-case bound, or none). Record concurrent jobs of this project.
- This machine runs unrelated heavy jobs. Never kill a process you did not start.

## 7. Rules for all agents

- Write only inside your own folder (Codex `impl-r2/`, Neon `neon-kernel-r2/` and later `referee/`; Claude everything else). Read anything.
- No claim without a file that shows the evidence. Say what was not measured.
- No priority claims; related work and what may be claimed as new: `notes/literature.md`, THEOREMS.md section 5.3.
- Do not put the name of any person into code or reports; the paper's author block is added last.
- Network only for mathematics, literature and library documentation.
