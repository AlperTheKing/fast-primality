# THEOREMS: what the grhprime implementation and paper may rely on

27 Nov 2026. This is the single reference for the constants module of the implementation and for the paper. It states what the notes in this folder prove, with a status line and pointers, and it fixes the constants.

Every number given to 12 significant digits was computed by `notes/theorems_constants.py`. The script uses exact rational arithmetic, with ln 2 and ln 3 enclosed in rational intervals of width below 1e-60. Upper bounds are rounded up and thresholds rounded down. Its full output is in Appendix A; it ran in 3 s on one thread, and nothing was cut short.

## 0. Reading guide

### 0.1 Status lines

- **PROVED AND CONFIRMED BY n REFEREES**: a complete proof is in the cited note, and n independent referees re-derived it and found no error.
- **PROVED, ONE OBJECTION OPEN**: a complete proof exists, in a note or in this file, but one objection is open. The objection is named.
- **NOT ESTABLISHED**: no complete proof.

Some citation checks are still open: statements read only in secondary sources or confirmed by computation. They are listed in section 6. They do not change a status line, because the referees confirmed the content by other means, but they must be closed before publication.

### 0.2 Sources

| note | content | referee report(s) | verdict |
|---|---|---|---|
| `sampler_bound_A.md` (+ `_check.py`) | bias lemma, derivation A (psi_1, two partial summations) | `sampler_bound_review_1.md` (analytic rigour), `sampler_bound_review_2.md` (numbers and attacks) | both: confirmed as stated |
| `sampler_bound_B.md` (+ `_check.py`) | bias lemma, derivation B (Riesz kernel of order 2, Taylor kernel) | the same two | both: confirmed as stated |
| `anchor_audit.md` (+ `anchor_audit/`) | counting for S7, Phi4, Phi8; transfer; limits (an audit that re-proves the earlier notes `primality/research/grh/anchor.md`, `.../grh-depth/phi8/README.md`, `.../grh/character_bound.md`) | `anchor_review.md` (+ `anchor_review/`) | confirmed with corrections (factual slips in tables and counts only) |
| `literature.md` | related work, with verification labels | none | |
| `library_behavior.md` | what GMP, FLINT and OpenSSL do, and what it costs | none | |
| `frobenius/sqft3_reading_A.md`, `frobenius/sqft3_reading_B.md` | two readings of Seysen's SQFT/SQFT3 | none | |

Structured summaries of the first five are in `foundations_results.json`. Where a referee and an author disagree, this file follows the referee. All such disagreements are factual slips, listed in `anchor_review.md` 7.1 to 7.4 and `sampler_bound_review_1.md` 7. I checked each correction and none is demonstrably wrong.

### 0.3 Where GRH is used

GRH is used **only in Lemma 1**. It enters as one statement: every zero of L(s, chi*) with 0 < Re s < 1 has real part 1/2, where chi* is the primitive character, of conductor f, that induces the character chi under consideration. This is the Lean statement `DirichletLZerosOnLine` (`sources/lean_src/lean/src/Statements.lean`, lines 10 to 12), applied with modulus N := f and character chi*. The weaker `PrimitiveDirichletLZerosOnLine` (lines 14 to 16) suffices. Inside the proofs it is used at exactly these places (complete per both bias referees):

- note A: Proposition 7 (kernel comparison at sigma_0 = (1+sqrt3)/2, and |rho(2-rho)| = |rho(rho+1)|, |(1+rho)(2-rho)| >= |rho(rho+1)|); Corollary 8 (|u^(rho+1)| = u^(3/2));
- note B: Corollary 4.2 (|x^(rho+2)| = x^(5/2), |2-rho| = |rho+1|); Corollary 5.3 (Re 1/(sigma-rho) = t/(t^2+gamma^2), t = sigma - 1/2).

Everything else in this file is unconditional:

- the counting (Theorems 2 and 3);
- the transfer (Theorem 4, which takes the bias delta as a hypothesis);
- the screens;
- the limits;
- the wide-base bounds.

The short-base bounds of Theorem 5 depend on GRH only through Lemma 1. This file covers the probabilistic procedures S7, Phi4 and Phi8 only. Any other GRH-dependent code path is outside it and needs its own statement, for example a deterministic proof mode based on Lamzouri-Li-Soundararajan, Theorem 1.1.

### 0.4 Constants for the implementation (normative)

| name | value | where proved |
|---|---|---|
| `T` | 2^64 | SPEC 2.3 |
| `DELTA_FINAL` | 3.1e-5 = 31/1000000, valid for every odd N with 2^64 < N < 2^131072 | Lemma 1 (A alone gives <= 3.0992e-5, B alone < 2.7551e-5) |
| `delta_A(N)` (optional, per N) | (1.465 ln N + 8.1)/2^32, with ln N < bitlen(N) ln 2 and ln 2 < 0.69314718056 | Lemma 1(a) |
| `delta_B(N)` (optional, per N) | (1.3023 ln N + 10.9)/2^32 (needs ln N <= 2^25 ln 2) | Lemma 1(b) |
| `f(x)` | x + 2(1-x) delta/(1-delta) | Theorem 4 |
| `BOUND_S7_SHORT` | (1/4 + 3 delta/4)^7 = **6.10749012242e-5** at DELTA_FINAL | Theorem 5 |
| `BOUND_PHI4_SHORT` | f(1/4) f(1/16)^3 = **6.12169926379e-5** at DELTA_FINAL | Theorem 5 |
| `BOUND_PHI8_SHORT` | f(1/4) f(1/64)^2 = **6.15243506890e-5** at DELTA_FINAL | Theorem 5 |
| `BOUND_WIDE` (S7, Phi4, Phi8, and mr7) | 4^-7 = 1/16384 = 6.10351562500e-5 | Theorems 2, 3, section 2.7 |

All four bounds are below 1e-4. Each stays below 1e-4 as long as delta <= 2.15e-3, which is 69 times DELTA_FINAL (section 2.8).

## 1. Lemma 1: bias of the base law

**Setting.**

- T = 2^64. For integers 0 <= m < T put w(m) = (T-m)^3 - (T-m-1)^3 = 3(T-m)^2 - 3(T-m) + 1.
- The minimum of three independent uniform 64-bit words equals m with probability w(m)/T^3. Accepting it only when it is an odd prime gives the law mu_0 of SPEC 2.3 on the odd primes p < T, with mu_0(p) proportional to w(p).
- For an integer q >= 3 and a nonprincipal Dirichlet character chi modulo q (primitive or not, real or complex, either parity), let chi* be the primitive character of conductor f | q (f >= 3) inducing chi, and put

      b(chi) = | sum_{p odd prime < T, p not dividing q} chi(p) w(p) | / sum_{p odd prime < T, p not dividing q} w(p)
             = | E_{mu_0}[ chi(p) | p does not divide q ] |.

  b(chi) is defined unless q is a multiple of every odd prime below 2^64, which needs ln q > 10^19.
- For odd N > 2^64, SPEC 2.5 defines delta(N) = max over nonprincipal chi modulo N of b(chi).

**Lemma 1.** Assume that every zero of L(s, chi*) with 0 < Re s < 1 has real part 1/2. Then for every q >= 3 and every nonprincipal chi modulo q with b(chi) defined:

- (a) b(chi) <= (1.465 ln q + 8.1)/2^32;
- (b) if ln q <= 2^25 ln 2 (= 2.3258e7), then b(chi) <= (1.3023 ln q + 10.9)/2^32.

No relation between q and T is assumed. q may be even, a prime power, or have prime factors below T.

**Corollary 1 (the program's domain).** By `DirichletLZerosOnLine`, the hypothesis holds for every chi. So for every odd N with 2^64 < N < 2^131072:

    delta(N) <= delta_B(N) := (1.3023 ln N + 10.9)/2^32 < 2.7551e-5,
    delta(N) <= delta_A(N) := (1.465  ln N + 8.1 )/2^32 <= 3.0992e-5,
    hence delta(N) <= DELTA_FINAL = 3.1e-5.

delta_B is the smaller of the two exactly when ln q > 17.21, so on the whole domain. DELTA_FINAL is the round number that each derivation supports on its own (`sampler_bound_review_2.md`, section 0). It survives an error specific to either route, but not an error in an input the two share (section 6, item 1).

**Values per size.** Each value bounds delta(N) for every N < 2^b. "131071 bits" is included as requested. The domain contains N of 131072 bits, so the whole-domain constant is the 131072 row.

| b | delta_B (Lemma 1(b)) | delta_A (Lemma 1(a)) |
|---:|---:|---:|
| 1024 | 2.17754865764e-07 | 2.43990606254e-07 |
| 2048 | 4.32971877513e-07 | 4.86095284293e-07 |
| 4096 | 8.63405901009e-07 | 9.70304640373e-07 |
| 8192 | 1.72427394801e-06 | 1.93872335254e-06 |
| 16384 | 3.44601004199e-06 | 3.87556077685e-06 |
| 131071 | 2.75501051850e-05 | 3.09910482870e-05 |
| 131072 | 2.75503153578e-05 | 3.09912847173e-05 |

**Largest N with delta <= 4e-4 (the SPEC 2.5 target).**

- From (b): every N < 2^1903183 (ln N <= 1319186.06). The linear form exceeds 4e-4 below 2^1903184.
- From (a): every N < 2^1691822 (ln N <= 1172681.78).

These match both referees (1319186.07 and 1172681.79). So the lemma does not limit the short-base domain: its upper end 2^131072 is a design choice. If the end is moved, DELTA_FINAL must be recomputed at the new end.

**General T >= 2^16.** The general lemma is Lemma A of note A, section 2, formulas (2.1) and (2.2), and Lemma B of note B with its Corollary B1, section 1. Both are confirmed by both referees as printed. They are not needed by the program.

**Proofs.**

- (b): note B, sections 2 to 7. (a): note A, sections 4 and 5.
- The final constants were evaluated in interval arithmetic by referee 1: a <= 1.46469380958, c <= 8.08284039608 (A); a0 <= 1.30223721332, c0 <= 10.8308784332 (B).
- Referee 2 recomputed every constant at 50 digits.
- Part [2b] of the script re-checks the last arithmetic step of Corollary B2 from the closed forms J*, PP* of note B, Lemmas 7.1 and 7.2: a0 <= 1.30223721333, c0 <= 10.8308784333, and denominator loss 1.528e-10 < 1.6e-10.
- Tests:
  - end to end: 19.4 million (B), 21.4 million (referee 1) and 675 million (referee 2) character sums, with no violation. The largest ratio of true bias to bound is 0.39 for ordinary moduli and 0.86 for an adversarial family dominated by the exact term 3 omega T^2.
  - single steps, with true zero sums from 13 sets of zeros: up to 0.91 (B, Corollary 4.2) and 0.74 (A, Corollary 8).

**Status: PROVED AND CONFIRMED BY 2 REFEREES**, conditional on GRH as above.

- `sampler_bound_review_1.md` section 0: "Lemma A and Corollary A are correct as stated. Lemma B and Corollaries B1, B2, B3 are correct as stated."
- `sampler_bound_review_2.md` section 0 says the same of both lemmas with their constants.
- Open citation checks: section 6, items 1 and 2.

**External inputs and their citation status.**

| input | used in | status |
|---|---|---|
| GRH for L(s, chi*): `DirichletLZerosOnLine` with N := f | A, B | standing hypothesis. The statement was read (Statements.lean, lines 10 to 12). It is proved as `theorem LFunction_eq_zero_re` (Main.lean, line 10). The Lean proof was not examined by anyone in this project. That Mathlib's `DirichletCharacter.LFunction` is the classical L(s, chi) is taken for granted. |
| (H1) For chi primitive mod f >= 3 of parity a: L'/L(s,chi) = -(1/2) log(f/pi) - (1/2) psi((s+a)/2) + B(chi) + sum_rho (1/(s-rho) + 1/rho) | A (E3a), B (H1) | H. Davenport, *Multiplicative Number Theory*, 3rd ed., GTM 74, Springer 2000, chapter 12, equation (17): **equation number UNVERIFIED**, the book was opened by no one. Content read by both referees in N. D. Elkies, Math 259 notes "The asymptotic formula for primes in arithmetic progressions; the Extended Riemann Hypothesis" (formula (3)), and in Lamzouri-Li-Soundararajan, arXiv:1309.3595v3, (2.3) and (2.4). Confirmed numerically for 13 characters of conductor 3 to 163, to relative 1.5e-6 to 6.9e-5 (referee 2). |
| (H2) Re B(chi) = -sum_rho Re(1/rho) | A (E3b), B (H2) | Davenport chapter 12, equation (18): **UNVERIFIED** as a citation. Re-derived from the functional equation by referee 1 (`sampler_bound_review_1.md` 2.2), so proved. |
| (H3) sum_rho abs(rho)^(-1-eps) < infinity (order 1) | A (E2); B (H3), with eps = 1/2 in Proposition 4.1, step 4 | standard; not checked at a source. |
| J. B. Rosser, L. Schoenfeld, Illinois J. Math. 6 (1962) 64-94, Corollary 1: (3.5) pi(x) > x/log x for x >= 17; (3.6) pi(x) < 1.25506 x/log x for x > 1 | A (denominator, prime powers); B (denominator, PP*) | **primary source not read by the referees.** Note B reports an OCR of page 69 via web.archive.org; note A has a search-engine snippet. Established independently of the 1962 paper by referee 1: computation for every real x < 2^26, plus P. Dusart, arXiv:1002.0442v1, Theorem 6.9 (6.5) (read). That theorem gives x/ln x (1 + 1/ln x) <= pi(x) for x >= 599 and pi(x) <= x/ln x (1 + 1.2762/ln x) for x > 1. Dusart's published version was not consulted. |
| Explicit formula for psi_1: A. W. Dudek, L. Grenie, G. Molteni, arXiv:1606.08616v2, (2.2) and Lemma 2.1 (Int. J. Number Theory 2019, DOI 10.1142/S1793042119500441) | A only (Proposition 4) | read in arXiv v2 by both referees; the journal version was not checked. Referee 1 also proved it identical to B's formula (4.1), which B proves without a contour shift (`sampler_bound_review_1.md` 5). |
| Digamma: DLMF 5.4.12, 5.4.13, 5.5.2, 5.5.4, 5.7.6 | A, B | read by the authors; values recomputed by the referees. |
| Classical facts: functional equation, trivial zeros, L(s,chi) != 0 on Re s = 1 | A, B | standard; not re-read. |

**Scope and remarks.**

1. The lemma concerns the first moment of chi(p) under exactly the law of SPEC 2.3, conditioned on p not dividing q. That law has independent uniform words, rejection unless the minimum is an odd prime, and an exact 64-bit primality test. Any deviation voids it: a biased word source, dropping small primes, or a different rejection rule.
   - The strong test to the 12 prime bases 2 to 37 decides primality below psi_12 = 318665857834031151167461 > 2^64 (J. Sorenson, J. Webster, arXiv:1509.00864v1, Theorem 1.1; VERIFIED in the arXiv PDF by the counting referee).
   - Conditioning on the Jacobi symbol (Phi4, Phi8) is not part of the lemma. Theorem 4(b) handles it using first moments only.
2. Slack. The leading constants have little slack against the zero-density values: 1/5 against 0.176 in B (14%), 1/sqrt3 against 0.5366 in A (8%). Conductors with ln f of order 1e5 cannot be tested. A heuristic extrapolation (`sampler_bound_review_2.md` 7, not a proof) puts the true delta(N) at the top of the domain 45 to 50 times below the bounds.
3. Not used here:
   - the implementer's estimate `impl/REVIEW_bias.md` (delta < 0.000254 via Lamzouri-Li-Soundararajan, Lemmas 2.2 and 2.3), which is weaker and was not seen by the bias referees;
   - referee 1's optional hybrid bound (1.2685 ln q + 10.6)/2^32, which he would not put in the paper without a second check.

## 2. The three procedures

### 2.0 Notation

- N is an odd composite, N = prod_{i=1..r} p_i^(e_i), with r distinct primes.
- G = (Z/N)^*, phi = |G|.
- N - 1 = 2^s d and p_i - 1 = 2^(t_i) u_i, with d and u_i odd; g_i = gcd(d, u_i); t = min t_i.
- J is the Jacobi symbol modulo N, and G^- = {a in G : J(a) = -1}.
- When all t_i >= s: D = prod_i p_i^(e_i - 1) 2^(t_i - s) u_i/g_i, a positive integer.
- A Carmichael number is a squarefree composite with p_i - 1 | N - 1 for all i.

Base laws:

- "Uniform bases": uniform on G for S7, uniform on G^- for Phi4 and Phi8.
- "Wide bases": uniform on [2, N-2] (SPEC 2.1).
- "Short bases": SPEC 2.3.

### 2.1 Theorem 2 (S7 with uniform bases)

Let N = 3 (mod 4) be composite. Then s = t = 1, and the strong liars are exactly the subgroup H = {a : a^((N-1)/2) = +1 or -1}, of index

    [G:H] = 2^(r-1) prod_i 2^(t_i - 1) p_i^(e_i - 1) u_i/g_i  >=  4.

With seven independent bases uniform on G, S7 accepts with probability exactly [G:H]^(-7) <= 4^-7 = 6.103515625e-5. Equality holds iff [G:H] = 4, which happens in exactly two cases:

- N = p(2p-1) with p = 3 (mod 4) and both factors prime; the 8N+1 screen removes this family;
- N is a Carmichael number with exactly three prime factors, all then = 3 (mod 4).

In every other case [G:H] >= 8. After the 8N+1 screen the worst product of two primes is q = 4p - 3, with density 1/8.

For every odd composite N, the number of liars is L = (1 + (2^(rt) - 1)/(2^r - 1)) prod g_i (Monier's formula). For N other than 9, all liars lie in a subgroup of index at least 4.

Attained after all screens (trial division included), each value checked by the counting referee's CRT enumeration and by part [6] of the script:

- 18482222789491348291 = 18671 * 728131 * 1359493391
- 18544244232165345091 = 1073263 * 3219787 * 5366311, the first member above 2^64 of (x+1)(3x+1)(5x+1) in this class, x = 1073262
- 18615464349840115759 = 89119 * 980299 * 213081139

The smallest such N with no prime factor <= 997 is 13946829751 = 1531 * 2551 * 3571. The smallest after the polygonal screens is 1024651 = 19 * 199 * 271; the script confirms it by brute force over every unit. The smallest three-prime Carmichael number with all factors 3 mod 4, 8911 = 7 * 19 * 67, is triangular (8 * 8911 + 1 = 267^2) and is rejected by screen 3. Tests must not use it as the S7 worst case.

**Status: PROVED AND CONFIRMED BY 1 REFEREE.** Pointers:

- `anchor_audit.md`: Theorem 2.1, Corollary 2.2, sections 5 and 7.1;
- `anchor_review.md`: section 1, item 6; sections 3.1 and 3.5.

For the literature: Monier's formula and the equality cases are quoted from Bach-Shallue, arXiv:1308.0880, Proposition 2.1, in an HTML rendering. Damgard-Landrock-Pomerance 1993, Theorem 4 was read in full text (literature.md 5.1).

### 2.2 Theorem 3 (anchored tests with uniform bases)

**The test Phi(k, m).** Let k >= 2, m >= 1, and let N = 1 (mod 2^k) be an odd composite that is not a perfect square. The test takes bases a_1, ..., a_m in G^- and puts z_j = a_j^((N-1)/2^k). It accepts iff z_1^(2^(k-1)) = -1 and z_j is in {z_1^i : i odd} for every j >= 2. Phi4 of SPEC 2.4 is Phi(2, 4), with target set {z_1, -z_1}. Phi8 is Phi(3, 3), with target set {z_1, -z_1, z_1^3, -z_1^3}.

- (a) E_1 = {a in G : a^((N-1)/2) = -1} is nonempty iff t_i >= s for all i. It is then a coset of the kernel of a -> a^((N-1)/2), contained in G^-, of size 2^((s-1)r) prod g_i.
- (b) For a_1 in E_1, the later-round accepting set E(z_1) = {a : a^((N-1)/2^k) in z_1<z_1^2>} is a coset of a subgroup. It lies in E_1, hence in G^-, and has the same size 2^(k-1) 2^((s-k)r) prod g_i for every anchor. These sets partition E_1 into 2^((k-1)(r-1)) anchor classes.
- (c) With independent bases uniform on G^-, Phi(k, m) accepts with probability exactly

      A * C_k^(m-1) = 2^((1-r)(1+k(m-1))) / D^m,   with A = 2^(1-r)/D and C_k = 2^(k(1-r))/D,

  if all t_i >= s, and with probability 0 otherwise. So **Phi4 accepts with probability exactly 2^(7(1-r))/D^4, and Phi8 with 2^(7(1-r))/D^3** (or 0).
- (d) Values of D:
  - r = 1: N = p^e with e odd, e >= 3, and D = p^(e-1).
  - r = 2, squarefree: exactly one prime has t_i = s. Then D = ac is even, where p = 1 + aw, q = 1 + cw, a is odd, c is even and gcd(a,c) = 1. Moreover 4acN + (c-a)^2 = (2acw + a + c)^2. D = 2 iff q = 2p - 1; D = 4 iff q = 4p - 3.
  - r = 2, with a repeated factor: D >= min p_i.
  - r >= 3: D = 1 iff N is a Carmichael number with all t_i = s, which forces r to be odd.

A prime N always passes. For a non-residue a, z = a^((N-1)/2^k) has order 2^k, and the elements of order 2^k are the odd powers of any one of them.

**Corollary 3a (Phi4).** Let N = 1 (mod 4) be a non-square composite such that 8N+1 is not a square. Then the acceptance is at most 2^-14 = 4^-7. Equality holds iff N is a Carmichael number with three prime factors and t_1 = t_2 = t_3 = s; in the SPEC branch N = 5 (mod 8), the three primes are then all 5 (mod 8). Class maxima (A, B) with B = C_2:

| class | (A, B) at most | acceptance at most |
|---|---|---|
| r = 1 | (1/25, 1/25) | 5^-8 = 2.56e-6 |
| r = 2 squarefree (D >= 4) | (1/8, 1/16) | 2^-15 |
| r = 2 with a repeated factor (D >= 5) | (1/10, 1/20) | 1.25e-5 |
| r = 3 | (1/4, 1/16) | 2^-14 |
| r >= 4 | (1/8, 1/64) | 2^-21 |

Without the 8N+1 screen the supremum is 2^-11, attained exactly by N = p(2p-1). After the screen the next value is 2^-15 (q = 4p - 3).

Attained after all screens: 18473200051539750301 = 33301 * 752581 * 737108821; 18489870545298309541 = 1072213 * 3216637 * 5361061 (x = 1072212); 18545653312514070157 = 7573 * 2127733 * 1150951573. The smallest with no factor <= 997 is 23224518901 = 1901 * 3301 * 3701. The smallest overall is 29341 = 13 * 37 * 61; the script confirms it by brute force, with 4 anchor classes.

**Corollary 3b (Phi8).** Let N = 1 (mod 8) be a non-square composite such that neither 8N+1 nor 16N+9 is a square. Then the acceptance is at most 2^-14 = 4^-7 = 6.1035e-5, **not 6.4e-5**. Equality holds iff N is a Carmichael number with three prime factors and t_i = s. The true class maxima are:

| class | (A, C) at most | acceptance at most |
|---|---|---|
| r = 1 (p = 1 mod 8, so p >= 17) | (1/289, 1/289) | 17^-6 = 4.1e-8 |
| r = 2 squarefree (D >= 6) | (1/12, 1/48) | 1/27648 = 3.62e-5 |
| r = 2 with a repeated factor (D >= 17) | (1/34, 1/136) | 1.6e-6 |
| r = 3 | (1/4, 1/64) | 2^-14 |
| r >= 4 | (1/8, 1/512) | 2^-21 |

The pairs (1/25, 1/25) and (1/10, 1/40) of SPEC 2.5 cannot occur when N = 1 (mod 8). They are valid componentwise upper bounds, so the SPEC bound is valid but not sharp. Without screens the supremum is 2^-10, from N = p(2p-1). With the 8N+1 screen alone it is 2^-13 = 1.22e-4, from N = p(4p-3), which exceeds 1e-4.

Attained after all screens: 18572076182116041841 = 53617 * 4664593 * 74258161; 20174599212058811521 = 18049 * 703873 * 1588025473; 20906854617133152361 = 1117033 * 3351097 * 5585161 (x = 1117032). The smallest with no factor <= 997 is 149992092361 = 1657 * 4969 * 18217. The smallest overall is 410041 = 41 * 73 * 137; the script confirms it by brute force, with 16 anchor classes.

**Proposition 3c (the screens are exactly the right ones).** Let N be a non-square composite.

- If N = 1 (mod 4), Phi4 accepts with probability above 2^-14 iff N = p(2p-1) with both factors prime (value 2^-11).
- If N = 1 (mod 8), Phi8 accepts with probability above 2^-14 iff N = p(2p-1) (value 2^-10) or N = p(4p-3) (value 2^-13), with both factors prime.

Here "above 2^-14" is equivalent to "above 1e-4".

**Status of Theorem 3 and Corollaries 3a to 3c: PROVED AND CONFIRMED BY 1 REFEREE.** Pointers:

- `anchor_audit.md`: Theorem 3.1, Proposition 3.2, Corollaries 3.3 and 3.4, Proposition 4.2;
- `anchor_review.md`: section 1, items 1 to 5; sections 3 and 6.

Computational evidence:

- every unit of every odd composite below 790,000 (331,794 composites; review T1) and below 500,000 (audit);
- group-structure counts for all 449,152,466 odd composites below 1e9 (audit);
- CRT enumeration of about 2,770 composites up to 2.5e19, including all nine inputs above 2^64 listed here (review T2);
- zero disagreements with the closed formulas.

The counting referee corrected four factual slips in the audit's tables and counts; no bound is affected.

### 2.3 Which pre-screen each proof needs

| screen (SPEC 2.2) | S7 bound | Phi4 bound | Phi8 bound | Lemma 1 |
|---|---|---|---|---|
| trial division to 997 | not needed | not needed | not needed | not needed (neither bias note uses it) |
| N not a square | vacuous (N = 3 mod 4) | **needed**: otherwise G^- is empty and the draw loop never ends; also makes J nonprincipal (Theorem 4(b)) | **needed** (same reasons) | |
| 8N+1 not a square | not needed (it removes p(2p-1), but three-prime Carmichael numbers keep density 1/4) | **needed** (else 2^-11) | **needed** (else 2^-10) | |
| 16N+9 not a square | not applied | not needed (p(4p-3) gives 2^-15) | **needed** (else 2^-13 > 1e-4) | |
| N > 2^64 (domain) | needed for Lemma 1's domain and so that a base dividing N is a proper factor | same | same | |

Each screen only removes composites, as long as N > 7.

- If 8N+1 = y^2, then N = k(k+1)/2 with k = (y-1)/2, composite for N > 3.
- If 16N+9 = y^2, then y = 8j +- 3 and N = j(4j +- 3), composite for N > 7. No residue condition is needed.

The screens must therefore run only after the exact dispatch for N <= 2^64. Otherwise N = 3 (8N+1 = 25) and every prime up to 997 (trial division) would be rejected.

**Status: PROVED AND CONFIRMED BY 1 REFEREE** (`anchor_audit.md` 4; `anchor_review.md` 6c).

### 2.4 Theorem 4 (transfer)

Let mu be a probability law on G, and delta >= 0, with |E_mu chi| <= delta for every nontrivial character chi of G.

- (a) For a coset gK of a subgroup K of index h: |mu(gK) - 1/h| <= (1 - 1/h) delta.
- (b) Let N be a non-square, delta < 1, and E = gK a coset contained in G^-, with uniform conditional mass x = |E|/|G^-| = 2/h. Then

      mu(E | G^-) <= x + 2(1-x) delta/(1 - E_mu J) <= f(x) := x + 2(1-x) delta/(1 - delta).

- (c) Both bounds are best possible under this hypothesis alone, for delta <= 1/3.
  - Laws with density (1 - delta + delta h 1_H)/|G| and (1 - delta + 2 delta J + delta h 1_E)/|G| attain them.
  - 164 linear programs on 19 moduli reproduce f to 3.9e-8, the slack of the polygon approximation.

f is increasing in x for delta < 1/3, and increasing in delta for delta < 1.

**Status: PROVED AND CONFIRMED BY 1 REFEREE** (`anchor_audit.md` Theorems 6.1, 6.2, Proposition 6.3; `anchor_review.md` 1 item 7, 4.1).

### 2.5 Theorem 5 (the three procedures with short bases)

**Setting.**

- N is an odd composite with 2^64 < N < 2^131072, in the branch of the procedure, that passes the screens section 2.3 marks as needed.
- Bases are drawn as in SPEC 2.3 and 2.4: fresh independent words for every draw. A base that divides N returns `composite`. Phi4 and Phi8 draw until the Jacobi symbol is -1.
- mu is mu_0 conditioned on p not dividing N, regarded as a law on G.
- delta = delta(N) <= DELTA_FINAL <= 1/3 (Lemma 1).

Then:

    S7   accepts with probability <= (1/4 + 3 delta/4)^7;
    Phi4 accepts with probability <= f(A) f(C_2)^3 <= f(1/4) f(1/16)^3;
    Phi8 accepts with probability <= f(A) f(C_3)^2 <= f(1/4) f(1/64)^2,

where A and C_k are N's own values from Theorem 3(c). The implementation does not know them and reports the class maximum on the right.

The rows r = 3 are the largest for every delta in [0, 1/3).

- Phi4: every other row is dominated termwise by (1/4, 1/16).
- Phi8: every other row is dominated termwise by (1/4, 1/64) except (1/12, 1/48). For that row the counting referee gives a polynomial proof (`anchor_review.md` 6a, `anchor_review/class_max.py`).

The script also checks it at every delta used here.

**Proof** (`anchor_audit.md` Theorem 6.4).

1. S7: a round passes only if the base is a unit and lies in H, which has index h >= 4. So a round passes with probability (1 - pi_0) mu(H) <= 1/h + (1 - 1/h) delta <= 1/4 + 3 delta/4, where pi_0 = mu_0(p divides N). Rounds are independent.
2. Phi4 and Phi8:
   - Each draw is, independently, a divisor of N, a discard (J = +1), or retained (J = -1).
   - Retained bases are independent with law nu = mu(. | G^-).
   - Acceptance needs m retained bases before any divisor, with a_1 in E_1 and every later base in E(psi(a_1)).
   - So P(accept) <= nu(E_1) * (max over anchors of nu(E(z_1)))^(m-1) <= f(A) f(C)^(m-1), by Theorem 4(b) applied to the cosets of Theorem 3(a) and (b).
   - The bound on nu(E(z_1)) is uniform in the anchor, which the middle step needs.
3. The schedules of SPEC 2.6 change only the order of evaluation, not the joint law of the bases.

**The sharpness of each bound:**

- For S7, (1/4 + 3 delta/4)^7 is the exact supremum under the hypothesis alone when [G:H] = 4 (`anchor_review.md` 4.2).
- The Phi4 and Phi8 product bounds are valid but not tight (2.6).

**Status: PROVED AND CONFIRMED BY 1 REFEREE** for the counting and the transfer (`anchor_review.md`); the delta input is confirmed by 2 referees (Lemma 1). Conditional on GRH through Lemma 1 only.

**Values** (12 significant digits, rounded up).

| delta | S7 (1/4 + 3 delta/4)^7 | Phi4 f(1/4) f(1/16)^3 | Phi8 f(1/4) f(1/64)^2 |
|---|---:|---:|---:|
| 0 (uniform bases) | 6.10351562500e-05 | 6.10351562500e-05 | 6.10351562500e-05 |
| 2.7551e-5 (Corollary B3) | 6.10704781789e-05 | 6.11967425084e-05 | 6.14698214756e-05 |
| **3.1e-5 (DELTA_FINAL)** | **6.10749012242e-05** | **6.12169926379e-05** | **6.15243506890e-05** |
| 4e-4 (SPEC target, round-1 program) | 6.15497009615e-05 | 6.34116792841e-05 | 6.75068180679e-05 |

For comparison, the SPEC 2.5 forms give these values. They are valid but not sharp.

- S7, (1/4 + delta)^7: 6.10881544778e-05 at DELTA_FINAL; 6.17220400141e-05 at 4e-4.
- Phi8 over the SPEC pairs: 6.42861302098e-05 at DELTA_FINAL; 6.77591642161e-05 at 4e-4. At small delta the impossible pair (1/25, 1/25) dominates.

The script reproduces the round-1 constants of `impl/REPORT.md` (0.000061722041, 0.000063411680, 0.000067759165) from the SPEC forms at delta = 4e-4.

**Per-N values.** Each value bounds the acceptance for every N < 2^b in the branch, with the per-N delta of Lemma 1. The relative excess is over 4^-7, for S7 / Phi4 / Phi8.

With delta_B(N) = (1.3023 ln N + 10.9)/2^32:

| b | S7 | Phi4 | Phi8 | excess S7 / Phi4 / Phi8 |
|---:|---:|---:|---:|---|
| 1024 | 6.10354353553e-05 | 6.10364321671e-05 | 6.10385853023e-05 | 0.00046% / 0.0021% / 0.0056% |
| 2048 | 6.10357112088e-05 | 6.10376932328e-05 | 6.10419744906e-05 | 0.00091% / 0.0042% / 0.011% |
| 4096 | 6.10362629190e-05 | 6.10402154208e-05 | 6.10487531664e-05 | 0.0018% / 0.0083% / 0.022% |
| 8192 | 6.10373663523e-05 | 6.10452600231e-05 | 6.10623117153e-05 | 0.0036% / 0.017% / 0.044% |
| 16384 | 6.10395732700e-05 | 6.10553501332e-05 | 6.10894336025e-05 | 0.0072% / 0.033% / 0.089% |
| 131071 | 6.10704770314e-05 | 6.11967372553e-05 | 6.14698073318e-05 | 0.058% / 0.26% / 0.71% |
| 131072 | 6.10704773009e-05 | 6.11967384892e-05 | 6.14698106538e-05 | 0.058% / 0.26% / 0.71% |

With delta_A(N) = (1.465 ln N + 8.1)/2^32:

| b | S7 | Phi4 | Phi8 | excess S7 / Phi4 / Phi8 |
|---:|---:|---:|---:|---|
| 1024 | 6.10354689828e-05 | 6.10365858946e-05 | 6.10389984514e-05 | 0.00051% / 0.0023% / 0.0063% |
| 2048 | 6.10357792997e-05 | 6.10380045127e-05 | 6.10428110812e-05 | 0.0010% / 0.0047% / 0.013% |
| 4096 | 6.10363999375e-05 | 6.10408418205e-05 | 6.10504367195e-05 | 0.0020% / 0.0093% / 0.025% |
| 8192 | 6.10376412293e-05 | 6.10465167225e-05 | 6.10656895112e-05 | 0.0041% / 0.019% / 0.050% |
| 16384 | 6.10401238779e-05 | 6.10578676724e-05 | 6.10962011555e-05 | 0.0081% / 0.037% / **0.100016%** |
| 131071 | 6.10748897441e-05 | 6.12169400734e-05 | 6.15242091279e-05 | 0.065% / 0.30% / 0.80% |
| 131072 | 6.10748900473e-05 | 6.12169414617e-05 | 6.15242128667e-05 | 0.065% / 0.30% / 0.80% |

The paper draft (`paper/sec_tests.tex`) says that at 1024 to 16384 bits the bounds "exceed 4^-7 by less than 0.1%". This is true with delta_B(N), the paper's own Corollary, whose maximum excess is 0.0889%. It is not true with delta_A(N), which gives 0.100016% for Phi8 at 16384 bits. The sentence should name delta_B, or say "by at most 0.1001%".

### 2.6 Optional sharper bound (not normative)

**Proposition 5'.** By Theorem 3(b), the anchor classes O partition E_1, and acceptance equals sum_O nu(O)^m. Theorem 4(b) gives nu(O) <= f(C) for each class and sum_O nu(O) = nu(E_1) <= f(A). The map y -> y^m is convex, so

    P(accept) <= q f(C)^m + (f(A) - q f(C))^m,   q = floor(f(A)/f(C)).

This is increasing in A and C, so it may be evaluated at the class maxima.

| delta | Phi4 | Phi8 |
|---|---:|---:|
| 2.7551e-5 | 6.10760053840e-05 | 6.10949952352e-05 |
| 3.1e-5 | 6.10811882796e-05 | 6.11065791007e-05 |
| 4e-4 | 6.17239711119e-05 | 6.64050355202e-05 |

At delta = 4e-4 these equal the counting referee's 6.1724e-5 and 6.6405e-5. Explicit feasible laws bracket the true supremum under the hypothesis:

- N = 85: known exactly, 3.1215e-5 against the product bound 3.1807e-5;
- 29341: in [6.1635, 6.1724]e-5;
- 410041: in [6.150, 6.641]e-5 (`anchor_review.md` 4.3).

**Status: PROVED, ONE OBJECTION OPEN.** The bound was introduced in the referee report `anchor_review.md` 4.3 and is re-derived above. No second party has checked it. It must not be used for the reported bound until refereed.

### 2.7 Wide bases (unconditional)

- **S7.** A non-unit never passes, and 1 and N-1 are liars outside [2, N-2]. So one round passes with probability (L - 2)/(N - 3) <= L/phi <= 1/4, and seven rounds with probability at most 4^-7.
  - "delta = 0" (SPEC 2.5) is not literally true here. Conditioned on being a unit, a wide base is uniform on G minus {1, -1}, where even characters have mean -2/(phi - 2). The bound holds directly all the same.
- **Phi4 and Phi8.** J(1) = J(-1) = 1 when N = 1 (mod 4), so a retained wide base is exactly uniform on G^-, and Theorem 3 applies.
  - A wide base with J = 0 shares a factor with N; SPEC 2.4 does not say what happens then.
  - With "return composite" the acceptance is rho^m times the uniform value, rho = (phi/2)/(phi/2 + N - 1 - phi) < 1.
  - With "draw again" it is the uniform value.
  - Either way it is at most 4^-7.
- **4^-7 is never attained under the wide law.** The relative deficits of the extremal inputs above 2^64 are 1.00e-5 (S7, 18544244232165345091), 1.14e-5 (Phi4, 18489870545298309541) and 8.24e-6 (Phi8, 20906854617133152361); see part [6] of the script. Whether the supremum over N of the wide-law acceptance is still 4^-7 is open: it needs extremal three-prime Carmichael numbers with arbitrarily large least prime factor. No bound needs it.
- **The wide-base bound of all three procedures is therefore 1/16384.** The round-1 program reports 1/15625 = 6.4e-5 for wide Phi8, which is valid but not sharp.

**Status: PROVED AND CONFIRMED BY 1 REFEREE** (`anchor_audit.md` 2 and 6, "Wide bases"; `anchor_review.md` 7.8, 7.9).

### 2.8 Robustness: how large delta could be

The largest delta keeping each normative bound at or below a target (exact bisection, rounded down):

| target | S7 | Phi4 | Phi8 |
|---|---:|---:|---:|
| 1e-4 | 2.4359e-02 (786 x DELTA_FINAL) | 5.5067e-03 (178 x) | 2.1524e-03 (69 x) |
| 7e-5 | 6.5902e-03 (213 x) | 1.4548e-03 (47 x) | 5.4863e-04 (18 x) |

So the guarantee "at most 1e-4" would survive an error of a factor 69 in Lemma 1. It is not a substitute for Lemma 1. It shows that the remaining citation risks (section 6) cannot plausibly move the bounds above 1e-4.

## 3. Proposition 6 (limits)

### 3.1 N = 3 (mod 4): seven rounds are necessary

Let N be a Carmichael number with three prime factors, all = 3 (mod 4). The strong liars are the subgroup H of index 4 (Theorem 2). m independent rounds of the strong test accept with probability:

- exactly 4^-m with uniform bases;
- exactly ((phi/4 - 2)/(N - 3))^m with wide bases;
- between ((1 - pi_0)(1/4 - 3 delta/4))^m and (1/4 + 3 delta/4)^m under any base law whose character biases are all at most delta. This is Theorem 4(a) with h = 4; pi_0 = mu_0(p divides N) <= 2.17e-17 for these inputs.

4^-6 = 2.44141e-4 > 1e-4 >= 4^-7. At delta = DELTA_FINAL, six rounds accept such an N with probability at least 2.44004e-4; at delta = 4e-4, at least 2.42388e-4. So **seven independent strong tests are necessary for 1e-4, in all three models**.

Explicit inputs:

- 1024651 = 19 * 199 * 271, the smallest surviving the polygonal screens;
- 13946829751 = 1531 * 2551 * 3571, the smallest also without a prime factor <= 997;
- 18482222789491348291, 18544244232165345091 and 18615464349840115759 in the domain (factorisations in 2.1);
- 8911 is removed by screen 3;
- N_1 = 3035587040062730345446023790720233628588045268459 = 14309780967673979 * 14479966667983283 * 14650152368292587 (162 bits) is eligible with density exactly 1/4. No odd prime q < 1000 dividing N - 1 gives any information through a^((N-1)/(2q^w)) (`anchor_audit.md` 7.1).

Jacobi symbols and anchoring give nothing for this class: for a in H, a^((N-1)/2) = J(a), exactly as for a prime.

This is a statement about tests built from independent strong tests, and about the specific families of extra checks examined. It is not a lower bound for all tests: quadratic Frobenius tests reach a proven 1e-4 for this class at about 3 selfridges (section 5.1).

**Status: PROVED AND CONFIRMED BY 1 REFEREE** (`anchor_audit.md` Proposition 7.1; `anchor_review.md` 5). The numbers at DELTA_FINAL come from the script.

### 3.2 Anchoring at level 2^k

For N = 1 (mod 2^k) with uniform bases, Theorem 3(c) gives exactly 2^((1-r)(1+k(m-1)))/D^m. The class r = 3 with D = 1, of value 2^(-2(1+k(m-1))), cannot be removed by a square test. The squarefree semiprime classes D = ac can: one test 4acN + (c-a)^2 per pair (a, c). With short bases each class contributes f(A) f(C_k)^(m-1) (Theorem 5).

The script lists, for each level k, the least number of rounds with a proven bound of 1e-4 and the even D that must be screened. It assumes, as the worst case, that every even D occurs. The classes r = 1 and r = 2 with a repeated factor use only p_i >= 2^k + 1.

| k | N = 1 mod | uniform bases: m, D screened, bound | delta = 3.1e-5 | delta = 4e-4 |
|---:|---:|---|---|---|
| 2 | 4 | 4, {2}, 6.104e-05 | 4, {2}, 6.122e-05 | 4, {2}, 6.342e-05 |
| 3 | 8 | 3, {2,4}, 6.104e-05 | 3, {2,4}, 6.153e-05 | 3, {2,4}, 6.751e-05 |
| 4 | 16 | 3, {2}, 3.052e-05 | 3, {2}, 3.077e-05 | 3, {2}, 3.387e-05 |
| 5 | 32 | 3, none, 6.104e-05 | 3, none, 6.153e-05 | 3, none, 6.751e-05 |
| 6 | 64 | 2, {2,4,6,8}, 7.813e-05 | **2, {2,4,6,8}, 8.132e-05** | 3, none, 1.857e-05 |
| 7 | 128 | 2, {2,4,6}, 6.104e-05 | **2, {2,4,6}, 6.497e-05** | 3, none, 5.544e-06 |
| 8 | 256 | 2, {2,4}, 5.426e-05 | **2, {2,4}, 5.946e-05** | 3, none, 1.898e-06 |
| 9 | 512 | 2, {2}, 6.104e-05 | **2, {2}, 6.882e-05** | 3, none, 7.906e-07 |
| 10 | 1024 | 2, {2}, 3.052e-05 | **2, {2}, 3.829e-05** | 3, none, 4.159e-07 |
| 11 | 2048 | 2, none, 6.104e-05 | **2, none, 7.655e-05** | 3, none, 2.733e-07 |
| 12 | 4096 | 2, none, 3.052e-05 | **2, none, 4.603e-05** | 3, none, 2.132e-07 |

The uniform and delta = 4e-4 columns reproduce `anchor_audit.md` 7.2 and `anchor_review.md` 5 exactly. One round is never enough, since A = 1/4 occurs.

Status:

- uniform and delta = 4e-4 columns: **PROVED AND CONFIRMED BY 1 REFEREE**;
- delta = 3.1e-5 column: **PROVED, ONE OBJECTION OPEN** (computed here from refereed theorems by the same rule; not refereed).

### 3.3 Two rounds with short bases

With short bases f(C) >= eta := 2 delta/(1 - delta). So the two-round bound of the class r = 3 is at least f(1/4) * eta.

- **At delta = 4e-4 this floor is 2.0057e-4 > 1e-4.** Two rounds can never be certified there by the transfer argument (`anchor_audit.md` 7.2; `anchor_review.md` 5). Status: PROVED AND CONFIRMED BY 1 REFEREE.
- **At the final delta = 3.1e-5 the floor is 1.5504e-5, and two rounds now can be certified** for every N = 1 (mod 2^k) with k >= 6, with exactly the square screens that uniform bases need:

  | k | screens (each "is a perfect square") | bound |
  |---:|---|---:|
  | 6 | 8N+1, 16N+9, 24N+25, 24N+1, 32N+49 | 8.13160e-05 |
  | 7 | 8N+1, 16N+9, 24N+25, 24N+1 | 6.49669e-05 |
  | 8 | 8N+1, 16N+9 | 5.94575e-05 |
  | 9 | 8N+1 | 6.88115e-05 |
  | 10 | 8N+1 | 3.82826e-05 |
  | 11 and above | none | 7.65461e-05 at k = 11 |

  Two rounds at level k are certifiable iff delta <= delta_2(k), with screens chosen as needed: delta_2(6) = 7.784e-5, delta_2(7) = 1.692e-4, delta_2(8) = 1.921e-4, delta_2(12) = 1.996e-4, and the limit as k grows is 1.997e-4. DELTA_FINAL = 3.1e-5 is below all of them. The per-N delta is far below; for example delta_A = 2.44e-7 at 1024 bits.

  A square screen never rejects a prime N > 46. Put e = |c - a| and suppose 4acN + e^2 = y^2 with N prime. Then (y - e)(y + e) = 4acN, and N divides one of the two factors. The other factor is then at most 4ac, which gives N <= 4ac + 2e <= 46 for ac <= 8.

  Status: **PROVED, ONE OBJECTION OPEN.** The objection: this is derived here from Theorems 3 and 4, Proposition 3.2 and Lemma 1, and is not refereed. It is not part of SPEC; using it needs a referee, a SPEC change, and test vectors. It would save one exponentiation for N = 1 (mod 64), at the price of comparing against 32 residues in round 2 and up to five square tests.
- **What GRH does and does not change.** With uniform bases two rounds also need k >= 6, because the r = 3 class gives 4^-(1+k). So GRH does not reduce the number of rounds anywhere. It lets the bases be short at the same round counts. SPEC section 1's sentence stays true.

## 4. Changes required in SPEC.md

Wrong or unsupported statements:

1. **2.2 item 1.** Delete "(The proofs need the bound to be at least 97.)".
   - No proof uses trial division: not Theorems 2 to 5, and not Lemma 1. Neither bias note mentions a bound 97 or 997.
   - Trial division may stay as a cheap reject; it only removes composites.
2. **2.5, S7.** Replace (1/4 + delta)^7 by (1/4 + 3 delta/4)^7. The old form is valid, not sharp; the per-round bound 1/4 + 3 delta/4 is the exact supremum under the hypothesis.
3. **2.5, Phi8.** Replace "the maximum of f(A) f(C)^2 over (A, C) in {(1/25, 1/25), (1/10, 1/40), (1/4, 1/64)}" by f(1/4) f(1/64)^2.
   - The first two pairs cannot occur for N = 1 (mod 8).
   - The true class maxima are (1/289, 1/289), (1/12, 1/48), (1/34, 1/136), (1/4, 1/64) and (1/8, 1/512); the row r = 3 is the largest for every delta < 1/3.
   - The uniform Phi8 bound is 4^-7 = 6.1035e-5, attained, not "0.000064".
4. **2.5, delta.** Replace the PENDING target by Lemma 1:
   - delta(N) <= (1.3023 ln N + 10.9)/2^32 < 2.7551e-5 and delta(N) <= (1.465 ln N + 8.1)/2^32 <= 3.0992e-5 on the domain;
   - normative constant DELTA_FINAL = 3.1e-5;
   - the target 4e-4 holds with a factor 12.9.
5. **2.5, values.** At DELTA_FINAL the bounds are S7 6.10749012242e-5, Phi4 6.12169926379e-5 and Phi8 6.15243506890e-5; with wide bases all three are 4^-7. The sentence "All three are below 7e-5 if delta <= 4e-4" is correct and may stay.
6. **2.5, last sentence ("With wide bases, delta = 0").** Replace by: "With wide bases the bounds hold unconditionally and directly: S7 passes a round with probability (L-2)/(N-3) <= 1/4; for Phi4 and Phi8 a retained wide base is exactly uniform on {J = -1}. The value 4^-7 is not attained under the wide law."
7. **Implementation constants that follow from 2 to 6.**
   - The round-1 values 0.000061722041, 0.000063411680 and 0.000067759165 come from delta = 4e-4 with the SPEC formulas. They are valid, not sharp.
   - The wide Phi8 value 1/15625 is valid, not sharp.
   - Replace them by the values of item 5. If delta = 4e-4 is kept on purpose, use 6.15497009615e-5, 6.34116792841e-5, 6.75068180679e-5, and 1/16384 for wide bases.

Gaps and domain conditions:

8. **2.1 and 2.2.** Say that the screens apply only after the dispatch of 2.1, that is, only for N > 2^64. For smaller N they are wrong: N = 3 has 8N+1 = 25, and every prime up to 997 fails item 1.
9. **2.2 item 4.** "16N+9 a square implies N = j(4j+3) or j(4j-3)" holds for every N, and N is composite once N > 7. Restricting the screen to N = 1 (mod 8) is a design choice, because only Phi8 needs it.
10. **2.4.** Specify that in Phi4 and Phi8 a wide base with Jacobi symbol 0 returns `composite`, since the gcd is a proper factor. Either choice keeps the bound.
11. **2.3.** Add that the constants of Lemma 1 hold only for exactly this law:
    - T = 2^64;
    - three independent uniform words and their minimum;
    - rejection unless the minimum is an odd prime;
    - an exact 64-bit primality test, for example the strong test to the 12 prime bases 2 to 37, which is exact below psi_12 > 2^64 (Sorenson-Webster);
    - no further filtering of small primes.

    Retained-base loops with a variable number of draws keep independence, because every draw uses fresh words.
12. **2.1, upper end.** Note that the lemma does not force 2^131072: delta <= 4e-4 holds for every N < 2^1691822 by (a) and N < 2^1903183 by (b). DELTA_FINAL = 3.1e-5 is valid only below 2^131072 and must be recomputed if the end moves.

Wording in section 1:

13. "`mpz_powm` takes the same time for a one-limb base as for a full-width base, so GMP does not exploit short bases" is false for the base 2. GMP 6.3.0 dispatches to `mpn_2powm`, at 0.85 to 0.91 units. It is true for other one-limb bases (0.99 to 1.03). The base-2 test inside both libraries' Baillie-PSW therefore already has a short-base saving.
14. "about 2.6 to 3 `powm` equivalents" is wrong for GMP: 3.1 to 4.5 units, depending on size and on (5/n). FLINT's 2.5 to 3.0 is right. The expectation "we do not expect to beat them single-threaded except marginally for N = 1 (mod 8)" must be re-derived per library and per (5/n).
15. "7 rounds stay necessary" for N = 3 (mod 4) holds for independent strong tests with integer bases (Proposition 6). Add that quadratic Frobenius tests reach a proven 1e-4 for this class at about 3 selfridges (Mueller 2003; SQFT3), and that the smallest density-1/4 Carmichael number, 8911, is removed by screen 3.
16. The anchoring idea is prior art: Berrizbeitia-Berry 2000, Damgard-Frandsen 2003/2006, Seysen 2005. Cite it; do not imply novelty. Optionally add that two rounds suffice for N = 1 (mod 64) (Proposition 6, 3.3; not refereed).

Baselines and protocol:

17. **Sections 4 and 6, `gmp31`.** Its seven extra bases are a fixed function of n: an unseeded Mersenne Twister created inside every call. Label it "no proven bound", like `gmp24` and `flint`. Only `mr7`, with operating-system randomness, carries 4^-7.
18. **Section 6, protocol.**
    - Record cycles and instructions next to thread CPU time; core frequency levels (3.10, 3.30, 3.47 GHz) move ratios of minima by up to 5%.
    - Vary the stack position at 4096 bits and above: up to 23% on one `mpz_powm`.
    - Balance inputs over (5/n), or report both groups.
    - Put `mr7` on seven threads into every thread table.
    - Re-measure the section 1 ladder table this way at 3072 bits and above.
19. **Section 5, item 3 (test inputs).**
    - Use 1024651, not 8911, as the small S7 worst case.
    - Add the nine eligible extremal inputs above 2^64 of section 2: S7 18482222789491348291, 18544244232165345091, 18615464349840115759; Phi4 18473200051539750301, 18489870545298309541, 18545653312514070157; Phi8 18572076182116041841, 20174599212058811521, 20906854617133152361. Each has uniform acceptance exactly 4^-7.
    - Under the real 64-bit law, 10^7 runs on six of them gave 5.94e-5 to 6.37e-5, all within 2.1 standard errors of 4^-7 (`anchor_review.md` 2.3).

## 5. Comparison facts for the paper

### 5.1 The cheapest published proven 1e-4 test, in Miller-Rabin units

One selfridge, the Miller-Rabin unit, is (1 + o(1)) log2 N multiplications modulo N, with squarings counted as multiplications.

**Any odd N: 3 selfridges, not refereed.**

- M. Seysen, SQFT3, IACR ePrint 2005/462, dated 20 Dec 2005. No refereed version was found; cite it as an ePrint.
- One round after the MR2 start-up. Proposition 20: at most 2^4 * 24^(-4t), so 16/331776 = 4.82e-5 for t = 1.
- Theorem 18: expected (2t + 1) log2 n (1 + o(1)) multiplications, hence 3 selfridges.
- Trial division by the primes below 200. ERH is used for the running time only.
- Read at glyph level from the PostScript file (`frobenius/sqft3_reading_A.md`, all 31 pages). The same constants appear in the patent DE 10 2004 044 453 A1 (`frobenius/sqft3_reading_B.md`). The PDF was not opened.
- In time the count understates the cost. The two products of a ring squaring are general multiplications, so one SQFT3 pass is about (sigma + 2)/sigma Miller-Rabin exponentiations when a squaring costs sigma multiplications: 3.5 at sigma = 0.8, 4 at sigma = 2/3. This was not measured here.

**Refereed:**

- N = 3 (mod 4): about 3 selfridges. Mueller, J. Cryptology 16 (2003) 117-139: below 1/331000 per iteration (abstract only; the figure 1/131040 in secondary sources is preliminary).
- N = 1 (mod 4): 4 selfridges, by any of:
  - Mueller, ASIACRYPT 2001 (abstract only);
  - Grantham's RQFT, J. Number Theory 72 (1998) 32-47 (full text): below 1/7710 per round at up to 3 selfridges, plus one Miller-Rabin round, giving 1/30840 = 3.24e-5;
  - Zhang's OPQBT, Math. Comp. 71 (2002) (abstract only).
- Plain Miller-Rabin needs 7 rounds, from the bound 1/4 per round (Rabin, J. Number Theory 12 (1980), Theorem 1, read in a scan; Monier 1980 UNVERIFIED).

**grhprime:** S7 7, Phi4 4 and Phi8 3 exponentiations, each with a 64-bit base, for a proven 1e-4 (Theorem 5). In selfridges:

- Phi8 ties SQFT3 for N = 1 (mod 8) and beats the best refereed count by one;
- Phi4 ties the refereed count and is one behind SQFT3;
- S7 is four behind;
- the two-round variant for N = 1 (mod 64) (3.3, not refereed) would be one ahead of SQFT3 there.

There is no proven-bound test at fewer than 3 selfridges in the sources read; that is a search result, not a proof. No optimised Frobenius baseline has been measured on this machine.

### 5.2 Measured cost of GMP's and FLINT's default routines

Source: `library_behavior.md`, sections 0 and 5.

- Apple M4 Max, one thread, load average 137 to 190.
- The unit is one `mpz_powm(r, B, (n-1)/2, n)` with B uniform in [2, n-2].
- The estimator is the ratio of minimum cycle counts; each cell is the range over the measured primes.

| bits | `mpz_probab_prime_p(n,24)`, (5/n) = -1 | same, (5/n) = +1 | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `mpz_powm`, base 2 |
|---:|---:|---:|---:|---:|---:|
| 1024 | 4.03 - 4.13 | 4.47 - 4.49 | 11.07 - 11.52 | 2.88 - 2.97 | 0.85 - 0.87 |
| 2048 | 3.64 - 3.66 | 4.05 - 4.06 | 10.77 - 11.38 | 2.85 - 2.87 | 0.85 |
| 4096 | 3.47 - 3.53 | 3.63 - 3.68 | 11.05 - 11.41 | 2.62 - 2.74 | 0.87 - 0.88 |
| 8192 | 3.12 - 3.17 | 3.48 - 3.55 | 10.43 - 11.02 | 2.54 - 2.59 | 0.86 - 0.91 |

- **By residue class.** The class of n modulo 8 has no measurable effect. At 1024 bits, with 20 primes per cell (mean +- sd), GMP gives 4.073 +- 0.026, 4.078 +- 0.027 and 4.071 +- 0.025 for n = 1 mod 8, 5 mod 8 and 3 mod 4 with (5/n) = -1, and 4.497 +- 0.024, 4.482 +- 0.024 and 4.497 +- 0.032 with (5/n) = +1. FLINT gives 2.932 to 2.948 in all six cells.
- **(5/n) matters for GMP only.** (5/n) = -1 takes a Fibonacci code path that is 4 to 10% cheaper. FLINT has one path for every D.
- **Composites.** On balanced semiprimes all three routines stop after the base-2 test, at 0.85 to 0.93 units.
- **Composition.**
  - GMP: trial division, then a base-2 strong test, then a strong Lucas test with Selfridge's method A.
  - FLINT: trial division, a square test, a base-2 strong test, then an ordinary, not strong, Lucas test with method A.
- **Not measured.** 16384 bits was not measured, and the 4096- and 8192-bit ratios carry about 5% uncertainty from stack placement.
- **No proven bound.** None of these routines has a proven per-input bound: they are deterministic, and `gmp31`'s extra bases are computable from n. No composite is known to pass either library's Baillie-PSW, and none exists below 2^64. This is inferred from Baillie-Fiori-Wagstaff, arXiv:2006.14425, for methods A and A*.

The program's own decision times are in `impl/REPORT.md` (round 1) and `impl-r2/REPORT_2a.md`; they are not restated here.

### 5.3 What may and may not be claimed as new

Sources: `literature.md` 8, with the results of this file. Every "may" is "not found in the sources read", not a priority claim.

**May be presented as not found elsewhere:**

1. An explicit numerical worst-case error bound, under GRH for Dirichlet L-functions, for strong-type tests with random 64-bit prime bases, valid for each N in a stated range (Lemma 1 and Theorems 4, 5). This includes the sharp transfer function f.
2. Sampling the prime bases from a smooth law (the minimum of three words) chosen to make the character-sum estimate work.
3. The exact acceptance probabilities of the Jacobi-restricted anchored rules in Z/N, 2^((1-r)(1+k(m-1)))/D^m, with the attained suprema 4^-7, and the 16N+9 screen.
   - Residual risk: the full text of Berrizbeitia-Berry 2000, the closest prior art in Z/N, was not read.
   - Davenport's ISSAC 1992 paper was not read either; it may state the general discriminant screen (r-1)^2 + 4rn.
4. Measurements: a one-limb-base ladder built on GMP's kernels, and end-to-end comparisons. These are data, not mathematics.

**May not be claimed:**

1. Anchoring roots of unity across rounds. Prior art with proven bounds: Berrizbeitia-Berry 2000, Damgard-Frandsen 2003/2006, Seysen 2005. Without bounds: Davenport 1992 and the Prime Pages.
2. A first base of Jacobi symbol -1 that must give -1 at the top level. Prior art: Damgard-Frandsen's auxiliary test, and Seysen's MR2, which computes c^((N-1)/8) and checks that its fourth power is -1; this is exactly the first Phi8 step.
3. Square screens for (m+1)(2m+1) and (m+1)(3m+1): FriCAS code (attributed to Damgard-Landrock) and Narayanan 2014. The classification of composites with liar density above 1/8: Damgard-Landrock-Pomerance 1993, Theorem 4. Monier's formula and the bound 1/4.
4. A proven 1e-4 in about 3 selfridges (SQFT3; Mueller 2003 for N = 3 mod 4). Being faster than every published proven-bound test, which in selfridges is false for N = 3 (mod 4) and 5 (mod 8) and a tie for N = 1 (mod 8). S7 must not be presented as the state of the art.
5. Prime bases suffice for Miller's test under GRH (Lenstra 1979). Explicit GRH bounds for the least prime outside a subgroup (Bach 1990; Lamzouri-Li-Soundararajan 2015). Equidistribution of small primes under GRH (Jao-Miller-Venkatesan 2009).
6. The short-base exponentiation saving: Handbook of Applied Cryptography, Note 14.81; OpenSSL since 0.9.6; GMP 6.3 for base 2; gwnum. Also the claim that GMP does not exploit short bases.
7. That GRH reduces the number of rounds or of sequential squarings. It does neither (3.3).
8. That `gmp31` has a proven bound, or that the Lean proof of GRH was checked in this project.
9. Parallel rounds as an advantage. Seven Miller-Rabin rounds parallelise as well, and the two halves of Baillie-PSW are independent.

## 6. Open objections, in order of seriousness

The standing hypothesis, not an objection by the project's rules: GRH is used as the Lean theorem `DirichletLZerosOnLine`. Its proof was not examined in this project; a text search for `sorry` and `axiom` is not verification. That Mathlib's L-function is the classical one is assumed. The paper must state exactly this.

1. **Common-mode analytic inputs of Lemma 1 were not read at the primary source.**
   - (H1) and (H2): Davenport chapter 12, equations (17) and (18). The equation numbers are UNVERIFIED. The content was read in Elkies' notes and in Lamzouri-Li-Soundararajan v3. (H2) was re-derived. (H1) was confirmed numerically for conductors up to 163.
   - (H3) was not checked at a source.
   - Rosser-Schoenfeld (3.5) and (3.6) were not read by the referees. The replacement chain is Dusart's preprint plus computation below 2^26.
   - Both derivations use all of these, so the "two derivations" margin does not cover them.
   - Before publication: read Davenport chapter 12 and the 1962 paper, or cite what was actually read (Elkies, Lamzouri-Li-Soundararajan, Dusart's published version).
2. **Lemma 1 cannot be tested in its own regime** (ln f about 1e5), and its leading constants have 8% (A) and 14% (B) slack against the zero-density values. The experiments reach 0.39 of the bound end to end and 0.91 for single steps. Mitigation: the 1e-4 guarantee survives delta up to 2.15e-3, a factor 69 (2.8).
3. **The counting theorems (2, 3, 4, 5) were checked by one referee only.** That referee worked against the audit, which had itself re-proved the earlier notes. Three exact calculators agree everywhere. The audit's final statements have not been seen by a second referee: the Phi8 supremum 4^-7, the form (1/4 + 3 delta/4)^7, and the row r = 3 being largest for all delta.
4. **Statements derived in this file are not refereed:**
   - the delta = 3.1e-5 column of 3.2;
   - two rounds for N = 1 (mod 2^k), k >= 6 (3.3);
   - the refinement of 2.6, which only the counting referee has derived.

   None is normative.
5. **Novelty depends on full texts that were not read.** Berrizbeitia-Berry 2000 was read as an abstract only. Davenport, ISSAC 1992, was not read. Seysen's SQFT3 has no refereed version, and its PDF was not opened. Reading B had only the patent, which contains no proofs, and could not reproduce the three-inert-prime case; reading A found it in the paper's Lemma 24. Mueller 2001 and 2003 and Zhang 2002 were read as abstracts only. The negative search results are not proofs.
6. **Other citations to check before publication:**
   - Monier 1980 and Arnault 1997: UNVERIFIED. Rabin 1980 was read in a scan.
   - Journal versions not checked: Lamzouri-Li-Soundararajan (Math. Comp. 84 (2015) 2391-2412, with the 2017 corrigendum for Theorems 1.2 and 1.3); Dudek-Grenie-Molteni (Int. J. Number Theory 2019); Baillie-Fiori-Wagstaff (Math. Comp. 90 (2021) 1931-1955); Sorenson-Webster (Math. Comp. 86 (2017) 985-1003); Bach-Shallue (Math. Comp. 84 (2015)).
   - Dusart: the published version.
   - Pinch's Carmichael counts: UNVERIFIED, but not used.
7. **Measurements.**
   - Library ratios at 4096 and 8192 bits carry about 5% uncertainty from stack placement; 16384 bits was not measured.
   - The section 1 ladder table must be re-measured with the stack position varied.
   - The library benchmark inputs were probable primes; only two were certified.
   - SQFT3's cost in time (sigma) was not measured, and no optimised Frobenius baseline exists.
8. **Implementation conformity.**
   - Lemma 1 assumes ideal, independent, uniform words and an exact 64-bit test; the operating-system generator is modelled as ideal.
   - The round-1 program uses delta = 4e-4 and the SPEC 2.5 formulas, and 1/15625 for wide Phi8. All are valid, none sharp (section 4, item 7).
9. **Wide law.** Whether the supremum over N of the wide-law acceptance equals 4^-7 is open; it depends on Dickson-type conjectures. Only "not attained, and within a relative 1.2e-5 above 2^64" is proved. No bound needs it.
10. **Text slips found while writing this file:**
    - `paper/sec_tests.tex`: "exceed 4^-7 by less than 0.1%" holds with delta_B(N) but not with delta_A(N) at 16384 bits (0.100016% for Phi8).
    - `paper/numbers.tex` still says "PENDING the counting referee"; the referee has returned "confirmed with corrections", and the three numbers there agree with section 2.5.
    - `literature.md` 5.2 compares Phi8's per-base factors "1/64, 1/40, 1/25" with Berrizbeitia-Berry's 1/16. The last two belong to classes that cannot occur; the possible values are at most 1/48 for r = 2 and 1/64 for r = 3. The conclusion is unchanged.

    Earlier cosmetic slips are already listed by the referees: in B, "q < 2^23789930" should be "q <= 2^23789928"; in A 4.3, "6.953" should be "6.954"; in the audit, the four table and count slips of `anchor_review.md` 7.1 to 7.4.

## 7. Files

- `notes/THEOREMS.md`: this file.
- `notes/theorems_constants.py`: every 12-digit number above. It is exact rational arithmetic and needs no packages beyond the Python 3 standard library. Run `python3 -B theorems_constants.py`.
  - Parts [1] and [2]: Lemma 1 values and thresholds.
  - Part [2b]: re-check of Corollary B2.
  - Part [3]: bounds at fixed and per-N delta.
  - Part [4]: robustness thresholds.
  - Part [5]: limits.
  - Part [6]: factorisation of the extremal inputs by trial division (which certifies the factors), screens, Carmichael property, closed formulas, wide-law deficits, and brute force over every unit for 1024651, 29341 and 410041.

## Appendix A. Output of `theorems_constants.py`

```
theorems_constants.py
[1] enclosures: ln2 in [6.9314718055994530941e-01, 6.9314718055994530942e-01], ln3 in [1.0986122886681096913e+00, 1.0986122886681096914e+00]

[2] Lemma 1 at T = 2^64: per-N linear forms evaluated at ln N = b ln 2 (bound for every N < 2^b)
    b        delta_B = (1.3023 lnN + 10.9)/2^32    delta_A = (1.465 lnN + 8.1)/2^32
    1024     2.17754865764e-07                     2.43990606254e-07
    2048     4.32971877513e-07                     4.86095284293e-07
    4096     8.63405901009e-07                     9.70304640373e-07
    8192     1.72427394801e-06                     1.93872335254e-06
    16384    3.44601004199e-06                     3.87556077685e-06
    131071   2.75501051850e-05                     3.09910482870e-05
    131072   2.75503153578e-05                     3.09912847173e-05
    domain constants: delta_B(2^131072) <= 2.75504e-05 <= 2.7551e-5;  delta_A(2^131072) <= 3.09913e-05 <= 3.1e-5
    largest N with delta_B <= 4e-4: every N < 2^1903183 (ln N <= 1.31918606e+06); fails beyond b = 1903184
    largest N with delta_A <= 4e-4: every N < 2^1691822 (ln N <= 1.17268178e+06); fails beyond b = 1691823

[2b] re-check of the last step of Corollary B2 (closed forms J*, PP* of note B, Lemmas 7.1, 7.2):
    J*/(T^2.5/lam) <= 1.085197471e+00, PP*/(T^2.5/lam) <= 1.266228489e+00, a0 <= 1.30223721333e+00 (<= 1.3023), c0 <= 1.08308784333e+01 (<= 10.9)
    denominator loss 3(1 + 2^25 ln2/ln3) lam/T + 4/T <= 1.528e-10 < 1.6e-10

[3] short-base bounds (normative: S7, Phi4, Phi8 = product bounds of Theorem 5; *_ref = optional refinement)
    delta = 0 (uniform)
      S7   (1/4+3d/4)^7       6.10351562500e-05   [SPEC form (1/4+d)^7: 6.10351562500e-05]
      Phi4 f(1/4)f(1/16)^3    6.10351562500e-05   [refinement: 6.10351562500e-05]
      Phi8 f(1/4)f(1/64)^2    6.10351562500e-05   [refinement: 6.10351562500e-05; SPEC pairs: 6.40000000000e-05]
    delta = 2.7551e-5 (B3)
      S7   (1/4+3d/4)^7       6.10704781789e-05   [SPEC form (1/4+d)^7: 6.10822560480e-05]
      Phi4 f(1/4)f(1/16)^3    6.11967425084e-05   [refinement: 6.10760053840e-05]
      Phi8 f(1/4)f(1/64)^2    6.14698214756e-05   [refinement: 6.10949952352e-05; SPEC pairs: 6.42542529610e-05]
    delta = 3.1e-5 (FINAL)
      S7   (1/4+3d/4)^7       6.10749012242e-05   [SPEC form (1/4+d)^7: 6.10881544778e-05]
      Phi4 f(1/4)f(1/16)^3    6.12169926379e-05   [refinement: 6.10811882796e-05]
      Phi8 f(1/4)f(1/64)^2    6.15243506890e-05   [refinement: 6.11065791007e-05; SPEC pairs: 6.42861302098e-05]
    delta = 4e-4 (SPEC)
      S7   (1/4+3d/4)^7       6.15497009615e-05   [SPEC form (1/4+d)^7: 6.17220400141e-05]
      Phi4 f(1/4)f(1/16)^3    6.34116792841e-05   [refinement: 6.17239711119e-05]
      Phi8 f(1/4)f(1/64)^2    6.75068180679e-05   [refinement: 6.64050355202e-05; SPEC pairs: 6.77591642161e-05]

    per-N delta (bound for every N < 2^b in the branch; rows of the product bound; relative excess over 4^-7)
    with delta_B:
      b        S7                   Phi4                 Phi8                 excess S7/Phi4/Phi8
      1024     6.10354353553e-05  6.10364321671e-05  6.10385853023e-05  0.000457%/0.002090%/0.005618%
      2048     6.10357112088e-05  6.10376932328e-05  6.10419744906e-05  0.000909%/0.004157%/0.011171%
      4096     6.10362629190e-05  6.10402154208e-05  6.10487531664e-05  0.001813%/0.008289%/0.022277%
      8192     6.10373663523e-05  6.10452600231e-05  6.10623117153e-05  0.003621%/0.016554%/0.044492%
      16384    6.10395732700e-05  6.10553501332e-05  6.10894336025e-05  0.007237%/0.033086%/0.088928%
      131071   6.10704770314e-05  6.11967372553e-05  6.14698073318e-05  0.057870%/0.264734%/0.712132%
      131072   6.10704773009e-05  6.11967384892e-05  6.14698106538e-05  0.057870%/0.264736%/0.712138%
      at b = 16384 the largest excess is 0.088928% (below 0.1%)
    with delta_A:
      b        S7                   Phi4                 Phi8                 excess S7/Phi4/Phi8
      1024     6.10354689828e-05  6.10365858946e-05  6.10389984514e-05  0.000512%/0.002342%/0.006295%
      2048     6.10357792997e-05  6.10380045127e-05  6.10428110812e-05  0.001021%/0.004667%/0.012542%
      4096     6.10363999375e-05  6.10408418205e-05  6.10504367195e-05  0.002038%/0.009315%/0.025036%
      8192     6.10376412293e-05  6.10465167225e-05  6.10656895112e-05  0.004071%/0.018613%/0.050026%
      16384    6.10401238779e-05  6.10578676724e-05  6.10962011555e-05  0.008139%/0.037210%/0.100016%
      131071   6.10748897441e-05  6.12169400734e-05  6.15242091279e-05  0.065099%/0.297835%/0.801264%
      131072   6.10748900473e-05  6.12169414617e-05  6.15242128667e-05  0.065100%/0.297837%/0.801270%
      at b = 16384 the largest excess is 0.100016% (NOT below 0.1%)

    per-N refinement (optional), Phi4 / Phi8, with delta_B and delta_A:
      1024     B: 6.10354752576e-05 / 6.10353973582e-05   A: 6.10355136967e-05 / 6.10354266608e-05
      2048     B: 6.10357906076e-05 / 6.10356393412e-05   A: 6.10358684567e-05 / 6.10356996350e-05
      4096     B: 6.10364214874e-05 / 6.10361342917e-05   A: 6.10365782043e-05 / 6.10362594826e-05
      8192     B: 6.10376839669e-05 / 6.10371680942e-05   A: 6.10379986103e-05 / 6.10374347224e-05
      16384    B: 6.10402118044e-05 / 6.10394110126e-05   A: 6.10408430652e-05 / 6.10400069645e-05
      131071   B: 6.10760040413e-05 / 6.10949923462e-05   A: 6.10811748077e-05 / 6.11065478774e-05
      131072   B: 6.10760043567e-05 / 6.10949930248e-05   A: 6.10811751635e-05 / 6.11065487020e-05

    round-1 constants (delta = 4e-4, SPEC formulas): S7 6.1722041e-05, Phi4 6.3411680e-05, Phi8 6.7759165e-05
    (impl/REPORT.md: 0.000061722041, 0.000063411680, 0.000067759165)

[4] largest delta keeping each bound <= target (rounded down)
    <= 1e-4: S7 2.4359e-02, Phi4 5.5067e-03, Phi8 2.1524e-03;  factor over delta_FINAL: 786, 178, 69
    <= 7e-5: S7 6.5902e-03, Phi4 1.4548e-03, Phi8 5.4863e-04;  factor over delta_FINAL: 213, 47, 18

[5] limits
    S7 extremal input, delta = 3.1e-5: 6 rounds accept with probability >= 2.44004e-04 (> 1e-4: True); 7 rounds <= 6.10750e-05; pi0 <= 2.17e-17
    S7 extremal input, delta = 4e-4: 6 rounds accept with probability >= 2.42388e-04 (> 1e-4: True); 7 rounds <= 6.15498e-05; pi0 <= 2.17e-17
    uniform: 4^-6 = 2.44141e-04 > 1e-4 >= 4^-7 = 6.10352e-05
    level-k anchoring (N = 1 mod 2^k), least rounds m for a proven 1e-4 and the even D that must be screened:
    k   | uniform: m, D screened, bound      | delta = 3.1e-5: m, D, bound          | delta = 4e-4: m, D, bound
    2   | 4, {2}          6.104e-05          | 4, {2}          6.122e-05            | 4, {2}          6.342e-05
    3   | 3, {2,4}        6.104e-05          | 3, {2,4}        6.153e-05            | 3, {2,4}        6.751e-05
    4   | 3, {2}          3.052e-05          | 3, {2}          3.077e-05            | 3, {2}          3.387e-05
    5   | 3, none         6.104e-05          | 3, none         6.153e-05            | 3, none         6.751e-05
    6   | 2, {2,4,6,8}    7.813e-05          | 2, {2,4,6,8}    8.132e-05            | 3, none         1.857e-05
    7   | 2, {2,4,6}      6.104e-05          | 2, {2,4,6}      6.497e-05            | 3, none         5.544e-06
    8   | 2, {2,4}        5.426e-05          | 2, {2,4}        5.946e-05            | 3, none         1.898e-06
    9   | 2, {2}          6.104e-05          | 2, {2}          6.882e-05            | 3, none         7.906e-07
    10  | 2, {2}          3.052e-05          | 2, {2}          3.829e-05            | 3, none         4.159e-07
    11  | 2, none         6.104e-05          | 2, none         7.655e-05            | 3, none         2.733e-07
    12  | 2, none         3.052e-05          | 2, none         4.603e-05            | 3, none         2.132e-07
    two rounds at delta = 3.1e-5: square screens needed per k:
      k = 6   D in {2,4,6,8}      screens: 8N+1, 16N+9, 24N+25, 24N+1, 32N+49; bound 8.13160e-05
      k = 7   D in {2,4,6}        screens: 8N+1, 16N+9, 24N+25, 24N+1; bound 6.49669e-05
      k = 8   D in {2,4}          screens: 8N+1, 16N+9; bound 5.94575e-05
      k = 9   D in {2}            screens: 8N+1; bound 6.88115e-05
      k = 10  D in {2}            screens: 8N+1; bound 3.82826e-05
      k = 11  D in {}             screens: none; bound 7.65461e-05
    two-round floor f(1/4)*2d/(1-d) at delta = 4e-4: 2.0057e-04 (above 1e-4)
    two-round floor f(1/4)*2d/(1-d) at delta = 3.1e-5: 1.5504e-05 (below 1e-4)
    largest delta for which two rounds are certifiable at level k (r=2 squarefree classes screened as needed):
      k=6: 7.784e-05, k=7: 1.692e-04, k=8: 1.921e-04, k=9: 1.978e-04, k=10: 1.992e-04, k=11: 1.996e-04, k=12: 1.996e-04
      limit k -> infinity: 1.997e-04

[6] extremal examples (closed formulas of Theorems 2, 3 on certified factorisations)
    18482222789491348291  S7    18671*728131*1359493391  Carmichael=True s=1 screens passed=True factor<=997=False  acc=4^-7  wide deficit=3.84e-04
    18544244232165345091  S7    1073263*3219787*5366311  Carmichael=True s=1 screens passed=True factor<=997=False  acc=4^-7  wide deficit=1.00e-05
    18615464349840115759  S7    89119*980299*213081139  Carmichael=True s=1 screens passed=True factor<=997=False  acc=4^-7  wide deficit=8.57e-05
    18473200051539750301  Phi4  33301*752581*737108821  Carmichael=True s=2 screens passed=True factor<=997=False  acc=4^-7  wide deficit=2.51e-04
    18489870545298309541  Phi4  1072213*3216637*5361061  Carmichael=True s=2 screens passed=True factor<=997=False  acc=4^-7  wide deficit=1.14e-05
    18545653312514070157  Phi4  7573*2127733*1150951573  Carmichael=True s=2 screens passed=True factor<=997=False  acc=4^-7  wide deficit=1.06e-03
    18572076182116041841  Phi8  53617*4664593*74258161  Carmichael=True s=4 screens passed=True factor<=997=False  acc=4^-7  wide deficit=1.13e-04
    20174599212058811521  Phi8  18049*703873*1588025473  Carmichael=True s=7 screens passed=True factor<=997=False  acc=4^-7  wide deficit=3.41e-04
    20906854617133152361  Phi8  1117033*3351097*5585161  Carmichael=True s=3 screens passed=True factor<=997=False  acc=4^-7  wide deficit=8.24e-06
    13946829751           S7    1531*2551*3571  Carmichael=True s=1 screens passed=True factor<=997=False  acc=4^-7  wide deficit=9.24e-03
    23224518901           Phi4  1901*3301*3701  Carmichael=True s=2 screens passed=True factor<=997=False  acc=4^-7  wide deficit=8.75e-03
    149992092361          Phi8  1657*4969*18217  Carmichael=True s=3 screens passed=True factor<=997=False  acc=4^-7  wide deficit=5.14e-03
    1024651               S7    19*199*271  Carmichael=True s=1 screens passed=True factor<=997=True  acc=4^-7  wide deficit=3.56e-01
    29341                 Phi4  13*37*61  Carmichael=True s=2 screens passed=True factor<=997=True  acc=4^-7  wide deficit=6.08e-01
    410041                Phi8  41*73*137  Carmichael=True s=3 screens passed=True factor<=997=True  acc=4^-7  wide deficit=2.36e-01
    8911: 8*8911+1 = 267^2 -> triangular, removed by screen 3: True
    brute force over every unit (independent of the closed formulas):
      1024651  S7   (L/phi)^7 = 1/16384  True
      29341    Phi4 sum_O nu(O)^4 = 1/16384 over 4 anchor classes  True
      410041   Phi8 sum_O nu(O)^3 = 1/16384 over 16 anchor classes  True

all assertions passed; 2.9 s
```
