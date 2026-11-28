# grhprime: shared specification, v0 (27 Nov 2026)

Three agents work on this project: Claude (lead: mathematics, verification, paper), Codex (implementation), Neon (speed and correctness referee). This file is the single source of truth. Numbers marked PENDING are still being verified; code keeps them in one constants module so they can change.

## 1. Goal and honest scope

Decide primality of one odd integer N with one-sided error:

- a prime is never rejected;
- every fixed composite N is accepted with probability at most 10^-4 over the program's own random choices. This is a worst-case bound for each input, not an average over inputs.

The hypothesis used is GRH for Dirichlet L-functions. It is now a theorem: the Lean 4 formalization announced by Alpöge and Claude on 20 Nov 2026, statement `DirichletLZerosOnLine` in `sources/lean_src/lean/src/Statements.lean` (for every modulus and every Dirichlet character, primitive or not, zeros with 0 < Re s < 1 have Re s = 1/2), kernel-checked independently at MIT and Waterloo. It enters in exactly one place: it lets the random bases be 64-bit primes instead of full-width integers while keeping a proven bound.

What has been measured or proved so far, and what must not be claimed:

- The theorem does not reduce the roughly log2(N) sequential modular squarings of one witness, and it does not reduce the number of rounds. For N = 3 (mod 4), Carmichael-type composites reach liar density 1/4 for every integer-base strong test, so 7 rounds stay necessary there.
- Short bases make each exponentiation cheaper, because the window multiplications of a generic `powm` disappear. Measured on this machine (Apple M4 Max, GMP 6.3.0, thread CPU time, minimum over repetitions, machine under heavy unrelated load), reference code `notes/ladder_bench2.c`, which uses the same reduction kernels as GMP's own `mpn_powm`:

  | bits of N | `mpz_powm`, ms | one-limb ladder, ms | ratio |
  |---:|---:|---:|---:|
  | 256 | 0.0094 | 0.0105 | 0.89 |
  | 512 | 0.0358 | 0.0378 | 0.95 |
  | 768 | 0.1050 | 0.0987 | 1.06 |
  | 1024 | 0.2104 | 0.1937 | 1.09 |
  | 1536 | 0.6193 | 0.5519 | 1.12 |
  | 2048 | 1.4112 | 1.2317 | 1.15 |
  | 3072 | 5.0250 | 4.2039 | 1.20 |
  | 4096 | 9.9156 | 8.8299 | 1.12 |
  | 6144 | 29.90 | 25.24 | 1.19 |
  | 8192 | 72.45 | 59.72 | 1.21 |
  | 16384 | 420.1 | 380.1 | 1.11 |

  `mpz_powm` takes the same time for a one-limb base as for a full-width base, so GMP does not exploit short bases.
- For N = 1 (mod 4), the number of long exponentiations drops from 7 to 4 or 3 by "anchoring" roots of unity across bases. This idea is unconditional (Codex's notes: `primality/research/grh/anchor.md` and `primality/research/grh-depth/phi8/README.md`).
- GMP's and FLINT's default probable-prime routines run Baillie-PSW, about 2.6 to 3 `powm` equivalents, with no proven error bound and no known counterexample. We do not expect to beat them single-threaded except marginally for N = 1 (mod 8). With rounds on separate threads the wall-clock comparison is different. Every claim in the paper will be a measured number with its conditions stated.

## 2. Algorithm (NORMATIVE)

### 2.1 Domain

- N <= 2^64: exact deterministic test, verdict `prime` or `composite`.
- 2^64 < N < 2^131072: the short-base procedures below.
- N >= 2^131072: the same procedures with wide bases (uniform on [2, N-2]); their bounds are unconditional.
- A constant `SHORT_MIN_BITS` (default 768, to be set by measurement) may route smaller N to wide bases, since the ladder loses below about 768 bits. The guarantee holds either way.

### 2.2 Exact pre-screens, in this order

1. N even, or divisible by a prime <= 997: `composite`. (The proofs need the bound to be at least 97.)
2. N a perfect square: `composite`.
3. 8N+1 a perfect square: `composite`. (Then N = k(k+1)/2 is triangular.)
4. N = 1 (mod 8) and 16N+9 a perfect square: `composite`. (Then N = j(4j+3) or j(4j-3).)
5. Branch: Phi8 if N = 1 (mod 8); Phi4 if N = 5 (mod 8); S7 if N = 3 (mod 4).

### 2.3 Base law mu (the short witnesses)

Let T = 2^64. Repeat: draw three independent uniform 64-bit words and let m be their minimum; accept m if it is an odd prime. The accepted prime p has law mu(p) proportional to (T-p)^3 - (T-p-1)^3 on odd primes below T. The 64-bit primality test must be exact (a deterministic test proven for all 64-bit integers). If the accepted p divides N, return `composite` (p is a proper factor because N > 2^64).

Randomness model: the words are independent and uniform. Use the operating system's generator (for example `arc4random_buf`), buffered.

### 2.4 Procedures

Write N-1 = 2^s d with d odd. All arithmetic is modulo N. Any failed check returns `composite`, which is then certain. If every check passes the verdict is `probable_prime`.

- **S7.** Seven independent bases p from mu. For each, the strong probable-prime test to base p: x = p^d; pass if x = 1 or x = -1 or one of x^2, x^4, ..., x^(2^(s-1)) is -1.
- **Phi4.** Draw p from mu until the Jacobi symbol (p/N) is -1; such a base is "retained". Four retained bases. For each, z = p^((N-1)/4). First base: require z^2 = -1 and store z1 = z. Later bases: require z = z1 or z = -z1.
- **Phi8.** Same with three retained bases and z = p^((N-1)/8). First base: require z^4 = -1 and store z1. Later bases: require z in {z1, -z1, z1^3, -z1^3}.

### 2.5 Bounds claimed (PENDING, to be fixed in `notes/THEOREMS.md`)

Let delta(N) be the supremum over nonprincipal characters chi modulo N of |E_mu[chi(p) | p does not divide N]|. Target lemma: delta(N) <= 4*10^-4 on the domain 2^64 < N < 2^131072, from GRH.

With f(x) = x + 2(1-x)*delta/(1-delta):

- S7: at most (1/4 + delta)^7.
- Phi4: at most f(1/4) * f(1/16)^3.
- Phi8: at most the maximum of f(A) * f(C)^2 over (A, C) in {(1/25, 1/25), (1/10, 1/40), (1/4, 1/64)}.

All three are below 7*10^-5 if delta <= 4*10^-4. With wide bases, delta = 0 and the bounds are unconditional.

### 2.6 Scheduling

`--threads 1`: rounds in sequence, stop at the first failure. With more threads: `gated` (first round alone, then the remaining rounds concurrently) or `eager` (all rounds at once). Later rounds of Phi4 and Phi8 only need z1 for the final comparison, so all long exponentiations can run concurrently.

## 3. Kernel (NORMATIVE interface, free implementation)

```rust
pub struct Modulus { /* precomputation for one odd modulus */ }   // Send + Sync
impl Modulus {
    /// n: odd, little-endian u64 limbs, n.len() >= 2, top limb nonzero.
    pub fn new(n: &[u64]) -> Modulus;
    pub fn limbs(&self) -> usize;
    /// out = b^e mod n as a canonical residue in [0, n); e > 0, little-endian; out.len() == limbs().
    pub fn pow_limb(&self, b: u64, e: &[u64], out: &mut [u64]);
}
```

Reference: `notes/ladder_bench2.c`. Left-to-right binary ladder in Montgomery form: `mpn_sqr` plus REDC on every bit; on 1-bits an exact multiply by the one-limb base (`mpn_mul_1`, one-limb quotient estimate, `mpn_submul_1`). REDC is `__gmpn_redc_1` below a size threshold and `__gmpn_redc_n` (with `__gmpn_binvert`) above it. These are exported internal symbols of libgmp 6.3.0; using them is allowed and must be documented. The reference assumes the top bit of N is set; the real kernel must handle any odd N.

## 4. Program interface

Rust crate `grhprime` (library and CLI) in `impl/`. No crates from the network: FFI by hand with `build.rs` and pkg-config, as in the earlier projects. GMP 6.3.0 and FLINT 3.5.0 are installed via Homebrew.

CLI: `grhprime [--threads K] [--schedule gated|eager] [--bases short|wide] [--method ours|mr7|gmp24|gmp31|flint] (N | --file PATH)`; one JSON line with `verdict`, `branch`, `rounds_run`, `bases`, `false_pass_bound`, `elapsed_ns`, `cpu_ns`.

Baselines, callable in-process for timing:

- `mr7`: seven strong tests with OS-random uniform wide bases, `mpz_powm`.
- `gmp24`, `gmp31`: `mpz_probab_prime_p(N, 24)` (Baillie-PSW only) and `(N, 31)` (plus seven Miller-Rabin rounds).
- `flint`: `fmpz_is_probabprime`.

## 5. Evidence required before any claim

1. Kernel: random and edge-case agreement with `mpz_powm` (non-normalized top limb, top limb 1, two-limb N, tiny and huge b, short e).
2. Sampler: the 64-bit primality test agrees with a sieve on ranges and with known pseudoprime lists; the min-of-three law checked statistically on a scaled-down T.
3. Verdicts: agreement with an independent exact or library test on at least 10^5 random odd inputs per size class, all three branches; Carmichael numbers; strong pseudoprimes to many bases (for example Arnault's 397-digit number); products p(2p-1) and p(4p-3); prime powers; the certified prime P = 653*M*2^1536 + 1, M the product of the odd primes from 3 to 1004, which an earlier program wrongly rejected.
4. Exhaustive: exact acceptance probabilities of S7, Phi4, Phi8 over all bases for all eligible composites below a stated limit, compared with section 2.5.

## 6. Benchmark protocol

- Inputs: certified primes in each class (1 mod 8, 5 mod 8, 3 mod 4) at 1024, 2048, 4096, 8192 and 16384 bits, with their certificates; one balanced semiprime per size; seeds and SHA-256 of every input recorded.
- Single-thread numbers are thread CPU time: minimum and median over at least 9 interleaved repetitions. Wall-clock numbers only for the multi-thread tables, with the load average recorded next to them.
- Every table states what guarantee each column has: proven worst-case bound, or none.
- This machine runs unrelated heavy jobs. Never kill a process you did not start.

## 7. Rules for all agents

- Write only inside your own folder: Codex `impl/`, Neon `neon-kernel/` (later `referee/`), Claude everything else. Read anything.
- No claim without a file that shows the evidence. Say what was not measured.
- No priority claims. Related work is listed in `notes/literature.md` when ready.
- Do not put the name of any person into code, reports or prompts; the author block of the paper is added last.
- Network only for mathematics, literature and library documentation.

## 8. Existing material (read-only)

- `primality/`: Codex's earlier Rust/GMP program and paper draft; `research/grh/` (128-bit uniform prime bases, bias 0.000807 up to 50 million digits, Phi4), `research/grh-depth/` (Phi8, limits, measurements), `research/parprime-review/` (review of the other program, with a certified prime it rejects).
- `parprime/`: Neon's earlier Rust program (pure-Rust Montgomery in `src/mont.rs`, GMP backend, deterministic Miller with the (log N)^2 bound).
- `zeta3/README.md` section 1: summary of the proof.
