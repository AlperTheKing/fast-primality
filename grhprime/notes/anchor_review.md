# Referee report on the counting audit (S7, Phi4, Phi8)

27 Nov 2026. Reviewed: `notes/anchor_audit.md` ("the audit"), its structured summary (field `counting_audit` of `notes/foundations_results.json`), and the claims it audits: `primality/research/grh/anchor.md`, `primality/research/grh-depth/phi8/README.md`, `primality/research/grh/character_bound.md` section 2, as restated in `SPEC.md` section 2. Code and raw output are in `notes/anchor_review/` (section 9).

The task was to refute: find an eligible composite that passes more often than claimed, or a step of a proof that fails.

**Where GRH is used.** Nowhere in the mathematics of this report. Every counting statement below is an unconditional fact about the finite group G = (Z/N)^*. GRH (the Lean statement `DirichletLZerosOnLine`) enters the project only through the hypothesis of SPEC 2.5, "|E_mu chi| <= delta for every nonprincipal Dirichlet character chi modulo N" (the delta lemma). That lemma is not reviewed here. The hypothesis is an assumption in section 4 and in every row marked "delta = 4·10^-4". The Monte Carlo runs with the real 64-bit base law (section 2.3) are measurements; they use no hypothesis and prove nothing.

**Resumed run.** An earlier run of this review wrote most of the code in `notes/anchor_review/` and was cut off before it wrote a report. In this run I read every program whose output is used below (`bf.c`, `naive_ref.py`, `localbf.c`, `calc.py`, `check_bf.py`, `sim.c`, `mc_check.py`, `transfer_lp.py`, `joint.py`, `prime_law.py`, `attack.py`, `t2_big.py`, `c3enum.c`, the parts of `limits.py`, `c3_analyse.py`, `class_max.py`, `verify_counts.py` that produce the quoted lines), rebuilt and re-ran the cross-checks of section 2.1, let the unfinished jobs finish, and added three programs (`screen_check.py`, `attack_t2.py`, `joint_closed.py`) and changed one (`joint.py`, see section 4.3). I treated the earlier run's partial conclusions as unverified and re-derived every statement below. In this run no file of `notes/anchor_audit/` was executed, imported or read, and no program in `notes/anchor_review/` imports or calls one; the audit's numbers were only compared with independently computed ones.

## 0. Verdict

**Confirmed with corrections.** Nothing found invalidates a claimed bound. The corrections are factual slips in example tables and counts of the audit, and one unproved word; they are listed in section 7.

| # | Question | Answer |
|---|---|---|
| 1 | An eligible composite accepted more often than claimed? | **None found.** Largest exact acceptance probabilities found (uniform bases: units for S7, units with Jacobi symbol -1 for Phi4/Phi8), after the polygonal screens: S7 4^-7 (per round exactly 1/4), Phi4 2^-14, Phi8 2^-14. These equal the claimed suprema and are attained by eligible composites above 2^64, each confirmed by a calculation that enumerates every residue modulo each prime factor (section 3). |
| 2 | A proof step that fails? | **None.** I re-derived Lemmas 1.1-1.3, Theorem 2.1, Corollary 2.2, Theorem 3.1, Propositions 3.2, 4.1, 4.2, Corollaries 3.3, 3.4, Theorems 6.1, 6.2, 6.4 and Proposition 6.3 of the audit; all are correct (section 1). |
| 3 | Transfer: is f(x) = x + 2(1-x) delta/(1-delta) respected, is it tight? | **Respected and tight** for single accepting cosets: in 164 linear programs on 19 moduli the supremum over laws whose nonprincipal character means are all at most delta in modulus equals f(x) to 4·10^-8, and an explicit law attains it. For S7 the sharp per-round value is 1/4 + (3/4) delta, and (1/4 + (3/4) delta)^7 is the exact supremum of the S7 acceptance under the hypothesis for every N whose liar subgroup has index 4 (the worst case); the SPEC's (1/4 + delta)^7 is valid but weaker; the difference does not matter (6.1550·10^-5 against 6.1722·10^-5 at delta = 4·10^-4). The product bounds f(A) f(C)^(m-1) of Phi4/Phi8 are valid but **not tight** (section 4.3). |
| 4 | Limits (N = 3 mod 4, level-2^k anchoring) | **Confirmed** by computation (section 5). |
| 5a | "The Phi8 class list of SPEC 2.5 contains pairs that cannot occur for N = 1 (mod 8)" | **True.** No eligible N has (A, C) = (1/25, 1/25) or (1/10, 1/40). The listed pairs are valid componentwise upper bounds, so the SPEC bound is valid, only not sharp (section 6). |
| 5b | "The true Phi8 supremum with uniform bases is 4^-7" | **True** for bases uniform on the units of Jacobi symbol -1: maximum 2^-14, attained exactly at three-prime Carmichael numbers with v2(p_i - 1) = v2(N - 1), eligible examples above 2^64 exist. Under the SPEC's wide law (uniform on [2, N-2]) every value is strictly smaller; that the supremum is still 4^-7 is not proved (section 6, item 7.4). |
| 5c | "No trial division is needed for any counting bound" | **True** (proof and exhaustive check, section 6). SPEC 2.2's remark "the proofs need the bound to be at least 97" is not supported by any counting argument. |

## 1. The claims and the proofs

Notation of the audit: N = prod p_i^{e_i} odd composite, r distinct primes, N - 1 = 2^s d, p_i - 1 = 2^{t_i} u_i (d, u_i odd), g_i = gcd(d, u_i), t = min t_i, J the Jacobi symbol, G^- = {J = -1}, and D = prod p_i^{e_i - 1} 2^{t_i - s} u_i / g_i when all t_i >= s.

Claims under test (uniform bases):

- S7, N = 3 (mod 4): the strong liars are exactly H = {a : a^{(N-1)/2} = +-1}, of index [G:H] = 2^{r-1} prod 2^{t_i - 1} p_i^{e_i - 1} u_i / g_i >= 4; acceptance (1/[G:H])^7 <= 4^-7.
- Anchored test at level k with m bases (Phi4: k = 2, m = 4; Phi8: k = 3, m = 3), N = 1 (mod 2^k) not a square: acceptance exactly 2^{(1-r)(1+k(m-1))} / D^m if all t_i >= s, and 0 otherwise. The first-round set E_1 = {a : a^{(N-1)/2} = -1} and, for every anchor z_1, the later-round set E(z_1) = {a : a^{(N-1)/2^k} in z_1<z_1^2>} are single cosets of subgroups and lie in G^-.

The steps I re-derived, with the argument I used for each:

1. gcd(2^j d, n_i) = 2^{min(j, t_i)} g_i with n_i = p_i^{e_i-1}(p_i - 1), because gcd(d, p_i) = 1 (p_i | N, d | N - 1). With the power-map lemma on a cyclic group this gives every local solution count.
2. a^{(N-1)/2} = -1 modulo p_i^{e_i} forces v2 of the generator exponent of a to be t_i - s (a congruence x = y mod n_i with v2(y) < v2(n_i) forces v2(x) = v2(y)); so the local Legendre symbol is -1 exactly when t_i = s. Reducing N modulo 2^{s+1} (using 2s >= s + 1) gives that the sum of e_i over {t_i = s} is odd, hence J = -1 on E_1. Correct.
3. z_1^2 = psi(a_1^2) puts <z_1^2> inside the image of psi(a) = a^{(N-1)/2^k}, so psi^{-1}(z_1<z_1^2>) = a_1 psi^{-1}(<z_1^2>) has 2^{k-1} |ker psi| elements for every anchor; |ker psi| = 2^{(s-k)r} prod g_i because t_i >= s >= k. Dividing by phi/2 gives C_k = 2^{k(1-r)}/D and A = 2^{1-r}/D. Correct.
4. D for r = 2 squarefree: exactly one prime has t_i = s (parity in step 2), so D = 2^j (u/g)(v/g) = ac is even, and 4acN + (c - a)^2 = (2acw + a + c)^2 (checked by expansion). D = 2 iff q = 2p - 1, D = 4 iff q = 4p - 3. Correct.
5. In the Phi8 branch a first round can pass only if every t_i >= s >= 3, so every p_i = 1 (mod 8), p_i >= 17. Hence r = 1 gives D = p^{e-1} >= 289, r = 2 non-squarefree gives D >= 17. In the Phi4 branch p_i >= 5. No trial division enters.
6. S7: s = 1 forces t = 1, the liars are the preimage of {+1, -1} under a -> a^d, a subgroup; index 2 is impossible for r = 2 (it would give p - 1 | q - 1 and q - 1 | p - 1), and the index is even for r = 2, a multiple of 4 for r >= 3, and p^{e-1} >= 9 for r = 1. Correct.
7. Transfer (Theorems 6.1, 6.2): expanding the indicator of a coset gK of index h in the h characters trivial on K; J is one of them when gK lies in G^- (J(k) = J(gk)/J(g) = 1), with coefficient -1/h. This gives mu(E) <= (1 - E_mu J)/h + (1 - 2/h) delta and, after division by mu(G^-) = (1 - E_mu J)/2 >= (1 - delta)/2, the bound f(x). Correct. f is increasing in x for delta < 1/3, which is what lets each class be evaluated at its largest pair.
8. Theorem 6.4: retained bases are independent with law nu = mu(. | G^-); acceptance = (probability of m retained bases before a divisor of N) times sum over a_1 in E_1 of nu(a_1) nu(E(psi(a_1)))^{m-1} <= nu(E_1) max over anchors nu(E(z_1))^{m-1} <= f(A) f(C)^{m-1}. Correct; the bound on nu(E(z_1)) is uniform in the anchor, which the middle step needs.

The audit's proofs of these steps are complete and correct. I found no gap.

## 2. Simulator and exact calculators (task 1)

### 2.1 Exact calculators

Three calculators that share no code with each other except the line format:

| name | file | method |
|---|---|---|
| T1 | `bf.c` (and the slow reference `naive_ref.py`) | every residue a in [1, N-1] is evaluated: Jacobi symbol, the strong test, a^{(N-1)/2^k} for every k <= s; tallies give the exact acceptance probabilities of the procedures as worded in SPEC 2.4 (the later-round tallies are computed literally from the four residues z_1, -z_1, z_1^3, -z_1^3, and separately by orbits). Only shortcut in `bf.c`: a -> a^d and a -> (a/N) are completely multiplicative. `naive_ref.py` uses `pow` for every a and every exponent. |
| T2 | `localbf.c` + `calc.crt_record` | every unit modulo each prime power p^e is enumerated (directly, or along the powers of a generator whose order is checked); global counts are assembled by the Chinese remainder theorem only. Used for prime powers up to 1.6·10^9 (one factor of an input above 2^64; 2 minutes). |
| T3 | `calc.formula_record` | the closed formulas under review (Monier's count, the index of H, D, 2^{(1-r)(1+k(m-1))}/D^m). Used only as the object of comparison. |

Cross-validation:

- T1 against `naive_ref.py`: identical output for every odd N in [3, 3000), primes included (1,499 lines). In this run both were rebuilt and re-run on [3, 1200): identical.
- T1 over **all 331,794 odd composites below 790,000** (`results/check_bf_lt790000.txt`; the count equals the number of odd composites below 790,000): every line equals T3, 0 differences. Invariants read off the enumeration alone, with zero violations: no unit with J = +1 has a^{(N-1)/2} = -1; every strong liar has a^{(N-1)/2} = J(a); all orbits {z_1^i : i odd} have length 2^{k-1}; for every (N, k) all anchors have the same later-round count; the literal four-residue tallies equal the orbit tallies; L/phi <= 1/4 for every N != 9. A separate run including the 429 odd primes below 3000 shows each of them accepted with probability 1 by every procedure. The stored enumeration was re-checked in this run against a fresh build on [700001, 702001): 854 lines, identical.
- T2 against T1 for all 3,771 odd composites below 10,000: identical except N = 8193 = 3·2731, where the two lines differ only in how many (all-zero) anchor levels are printed (T2 caps the level at 12, `bf.c` at 24; s = 13). Not a disagreement.
- T2 against T3 on larger N: 1,107 composites (`attack.py` part B), 300 three-prime Carmichael numbers with prime factors up to 2·10^6 (`c3_analyse.py`), 27 inputs above 10^11 including nine above 2^64 (`t2_big.py`), the level-k inputs of section 5 (`limits.py levels`), 16 composites removed by the screens (`screen_check.py`), and the 1,250 composites of the construction search of section 3.3, about 2,770 composites in all, up to 2.5·10^19: **0 disagreements**.
- Individual brute force (T1) of 14 N between 1.0·10^6 and 1.6·10^7, among them 1024651, 1152271, 5481451, 10267951 (S7, liar density exactly 1/4) and 15247621 (Phi4, 2^-14): `results/bf_selected.txt`; every line equals T3.

### 2.2 The simulator

`sim.c` implements SPEC 2.2-2.4 as worded: pre-screens in order (trial division to 997, square, 8N+1, 16N+9 when N = 1 mod 8), branch by N mod 8, the base law of 2.3 (three independent uniform 64-bit words, their minimum, accepted if an odd prime; composite if it divides N), and S7, Phi4, Phi8 exactly as in 2.4 (Phi: draw until (p/N) = -1; first base z^{2^{k-1}} = -1; later bases z among the odd powers of z_1). Options, all off by default: wide bases on [2, N-2], smaller T, skipping the polygonal screens, trial-division bound, general (k, m). The 64-bit primality test is trial division by the primes up to 37 followed by the strong test to the bases 2, 3, ..., 37; this decides primality for every n below psi_12 = 318665857834031151167461 > 2^64 (section 8). Self-test (`results/sim_selftest.txt`): all n < 2^22 against a sieve, 2·10^6 random odd values up to 64 bits (half of them minima of three words) against GMP, and 15 known hard cases: 0 disagreements.

Agreement with exact values:

- Wide bases, small N (`results/mc_part1.txt`): 20 cases (Phi4, Phi8, S7, general k up to 6, with and without the screens, both treatments of a Jacobi-zero wide base), 4·10^6 to 2·10^7 trials each, exact values from T2: all acceptance counts and per-round pass rates within |z| <= 1.93.
- The real min-of-three prime law scaled down to T = 2^8 ... 2^20 (`results/prime_law.txt`, 67 pairs (N, T) on 13 moduli): the exact acceptance under that law computed directly, the simulator within |z| <= 2.12.

### 2.3 The real 64-bit law on extremal inputs above 2^64

`results/mc_part2.txt` (10^7 trials each, SPEC 2.2-2.4 unmodified, short bases):

| branch | N | accepted / trials | rate | first round | later rounds |
|---|---|---:|---:|---:|---:|
| S7 | 18482222789491348291 | 594 / 10^7 | 5.94(24)·10^-5 | 0.250271(137) | 0.250000(237) |
| S7 | 18544244232165345091 | 618 / 10^7 | 6.18(25)·10^-5 | 0.249948(137) | 0.250496(237) |
| Phi4 | 18473200051539750301 | 597 / 10^7 | 5.97(24)·10^-5 | 0.250127(137) | 0.062481(148) |
| Phi4 | 18545653312514070157 | 637 / 10^7 | 6.37(25)·10^-5 | 0.250064(137) | 0.062463(148) |
| Phi8 | 18572076182116041841 | 633 / 10^7 | 6.33(25)·10^-5 | 0.250133(137) | 0.015625(78) |
| Phi8 | 20174599212058811521 | 608 / 10^7 | 6.08(25)·10^-5 | 0.250241(137) | 0.015511(78) |

Uniform values: 4^-7 = 6.1035·10^-5 per run; 1/4, 1/16, 1/64 per round (standard errors in parentheses, in units of the last digit). All 18 statistics (acceptance rate, first-round and later-round pass rates of the six inputs) lie within 2.1 standard errors of the uniform values; the largest deviations are +2.09 (later rounds of S7 on 18544244232165345091), +1.98 and +1.76 (first rounds of S7 on 18482222789491348291 and of Phi8 on 20174599212058811521), and -1.46 (later rounds of Phi8 on the same N). No base divided N in any run. So on these inputs the real law cannot be told apart from the uniform law at this resolution (standard error 5.5·10^-4 relative on a first-round rate, 2.4·10^-3 and 5·10^-3 relative on the later-round rates of Phi4 and Phi8). This is consistent with the delta lemma and proves nothing about it.

## 3. Attack (task 2)

### 3.1 Exhaustive: every odd composite below 790,000, every unit

`results/check_bf_lt790000.txt` (T1; no trial division unless stated):

| procedure | square screen only | + 8N+1 | + 16N+9 (Phi8) | + trial division to 97 |
|---|---|---|---|---|
| S7 (per-round density) | 1/4: 19 N (18 of the form p(2p-1), and 8911) | 1/8: 17 N, first 451 = 11·41 | same | 1/8, first 42127 |
| Phi4 | 2^-11: 2701, 49141, 104653 (all p(2p-1)) | 2^-14: only 29341 = 13·37·61 | same | 2^-15, first 40501 |
| Phi8 | 2^-10: 18721, 226801, 665281, 721801 | 2^-13: 7 N, first 31417 = 89·353 | 2^-14: only 410041 = 41·73·137 | 1/27648, first 76049 |

Fourteen anchored-branch composites below 790,000 exceed 10^-4 before the polygonal screens; all are p(2p-1) or p(4p-3) and all are removed by the screens. The audit's table of section 5.2 (below 500,000) is reproduced line by line by the same data restricted to N < 500,000 (`results/check_bf_lt500000.txt`).

### 3.2 Structured families, evaluated by the closed formulas, then re-checked by T2

`results/attack.txt` (`attack.py`), far beyond the exhaustive range:

- semiprimes q - 1 = (c/a)(p - 1) for all 885 coprime pairs a < c with ac <= 400: 2,156 examples with p > 997 and 64 more with p > 10^6 and p > 2^32; every value equals 2^-7/(ac)^m (anchored, unequal valuations), 0 (equal valuations), (1/(2ac))^7 (S7);
- all 1,521,520 products of three distinct odd primes below 1300: the value 2^-14 occurs exactly for the 9 Carmichael numbers among them with v2(p_i - 1) = v2(N - 1); every other triple is at most (1/12)^7 (S7), 2^-18 (Phi4), 2^-17 (Phi8);
- all products of four distinct odd primes below 230 (211,876), of five below 110, of four primes = 1 (mod 16) among the first 40 such primes: largest values after the screens (1/16)^7 (S7), 2^-25 (Phi4), 2^-24 (Phi8);
- prime powers p^e (p < 3000, e <= 7), p^e q^f (p, q < 700), p^2 q r and p^3 q r (p, q, r < 200): largest for prime powers 9^-7 (27, S7), 25^-4 (125, Phi4), 289^-3 (4913, Phi8); with a repeated factor and two or more primes, after the screens, at most (1/18)^7 (S7, 63 = 3^2·7), 1/6480000 (Phi4, 925 = 5^2·37) and 1/8821888 (Phi8, 472361 = 41^2·281);
- 250,000 random products of 1 to 6 prime factors (with multiplicity) up to about 10^40, biased to primes = 1 (mod 2^j).

After the polygonal screens no value above 2^-14 occurs. 1,107 of the evaluated composites (the top entries of every family and a random sample) were recomputed with T2: 0 disagreements.

### 3.3 Construction-only search, evaluated only by T2

`results/attack_t2.txt` (`attack_t2.py`, new in this run). Here no formula is used to select or to evaluate candidates: they are built from structure, and every value comes from T2.

1,250 composites between 10^6 and 2.6·10^17 were evaluated; T2 and T3 agree on all of them.

| family | construction | evaluated | largest after the polygonal screens (S7 / Phi4 / Phi8) | largest when eligible (all of SPEC 2.2) |
|---|---|---:|---|---|
| F1 | three-prime Carmichael numbers with v2(p_i - 1) = v2(N - 1), at most 6 per branch and decade, N from 10^9 to 10^18, from the complete `c3enum.c` list | 159 | 4^-7 / 2^-14 / 2^-14 (every member attains it) | 4^-7 / 2^-14 / 2^-14 (smallest: 13946829751, 23224518901, 149992092361) |
| F2 | products of 2 to 5 primes p with p - 1 \| L for six highly composite L, kept when lcm(p_i - 1) divides c(N - 1) for some c in {1, 2, 3, 4, 6}, or when every v2(p_i - 1) >= v2(N - 1) and the lcm of the odd parts of the p_i - 1 divides 3d | 821 of 6,478 candidates | 4^-7 / 2^-15 / 2^-14 | 4^-7 (e.g. 147523256371 = 2143·6427·10711) / 2^-15 (85400701 = 4621·18481) / 1/27648 (11767001 = 2801·4201) |
| F3 | p^3, p^2 q, p^3 q, p^2 q r from the same primes | 243 of 11,718 | at most 4.8·10^-13 (113^3, Phi8) | at most 1.1·10^-19 |
| F4 | semiprimes q - 1 = (c/a)(p - 1), ac <= 12, p > 10^6 | 27 | (1/8)^7 / 2^-15 / 1/27648 (2^-11 and 2^-10 before the screens) | same |

No composite that passes the polygonal screens has a T2 value above 2^-14.

### 3.4 Inputs above 10^11 and above 2^64 (T2)

`results/t2_big.txt`: the CRT calculator on the audit's three extremal examples above 2^64, on six more extremal three-prime Carmichael numbers above 2^64 (among them the first members above 2^64 of the family (x+1)(3x+1)(5x+1) in the S7 and Phi4 classes, see section 7), and on semiprimes of the families q = 2p - 1, 4p - 3, 6p - 5, 8p - 7, 10p - 9 (N > 10^12) and 3q = 2p + 1 (N about 6.7·10^11) in every branch. All values equal the closed formulas, and in every case the later-round count is the same for all anchor sets (2 or 4 of them for the semiprimes, 4 or 16 for the three-prime inputs, Phi4 or Phi8).

### 3.5 Largest exact acceptance probabilities found

Uniform bases (units for S7, units of Jacobi symbol -1 for Phi4/Phi8). "Eligible" means all of SPEC 2.2, trial division included. T1 = every unit enumerated, T2 = CRT enumeration.

| procedure | no polygonal screen | after the polygonal screens (supremum claimed: 4^-7) | eligible examples above 2^64 attaining it (T2) | next value after the screens |
|---|---|---|---|---|
| S7 | 4^-7: p(2p-1) (15, T1) and three-prime Carmichael | **4^-7**, per round 1/4: three-prime Carmichael numbers, all p_i = 3 (mod 4); first 1024651 = 19·199·271 (T1); first eligible 13946829751 = 1531·2551·3571 | 18482222789491348291, 18544244232165345091, 18615464349840115759 | (1/8)^7: q = 4p - 3 (451, T1; 4000309005967, T2) |
| Phi4 | 2^-11: p(2p-1) (2701, T1; 2003444481781, T2) | **2^-14**: three-prime Carmichael numbers with t_i = s = 2; first 29341 (T1); first eligible 23224518901 = 1901·3301·3701 | 18473200051539750301, 18489870545298309541, 18545653312514070157 | 2^-15: q = 4p - 3 (85, T1; 4002021255277, T2) |
| Phi8 | 2^-10: p(2p-1) (18721, T1; 2000995123753, T2); 2^-13 with the 8N+1 screen alone: p(4p-3) (31417, T1; 4001989247257, T2) | **2^-14**: three-prime Carmichael numbers with t_i = s >= 3; first 410041 (T1); first eligible 149992092361 = 1657·4969·18217 | 18572076182116041841, 20174599212058811521, 20906854617133152361 | 1/27648 (D = 6): 1649 (T1), 2163001 (eligible), 6000967038961 and 667191103097 (T2) |

No composite was found whose exact acceptance exceeds the claimed bound of its branch, and the values found coincide with the closed formulas everywhere they were compared.

### 3.6 What the polygonal screens remove below 10^9

`results/screen_check.txt` lists every N < 10^9 with 8N+1 a square (N = k(k+1)/2) and every N = 1 (mod 8) with 16N+9 a square (N = j(4j +- 3)), factors it, and evaluates it (T3; the largest 16 also by T2):

| screen | branch | removed odd composites | of these with acceptance >= 10^-7 | largest |
|---|---|---:|---:|---|
| 8N+1 | S7 | 11,179 | 189 (185 p(2p-1), 4 three-prime Carmichael) | 4^-7 at 15 |
| 8N+1 | Phi4 | 5,590 | 83 (78 p(2p-1), 1 Carmichael, 4 others) | 2^-11 at 2701 |
| 8N+1 | Phi8 | 5,587 | 80 (77 p(2p-1), 3 others) | 2^-10 at 18721 |
| 16N+9 | Phi8 | 3,951 | 118 (113 p(4p-3), 2 Carmichael, 3 others) | 2^-13 at 31417 |

Every removed anchored-branch composite above 2^-14 is p(2p-1) or p(4p-3) (Proposition 4.2 of the audit). The audit's counts 84, 96 and 125 are not the counts of composites with acceptance >= 10^-7; they are reproduced exactly if the Carmichael numbers of acceptance 0 that the screens remove (1, 16 and 7) are added (section 7.3).

## 4. Transfer inequality (task 3)

### 4.1 Linear programs

`transfer_lp.py`, `results/transfer_lp.txt`, summary in `results/transfer_lp_summary.txt`. For each modulus, the accepting sets were computed by evaluating every unit (not from theory): the subgroup H of S7, the first-round set E_1, and the later-round set E(z_1) of one anchor at levels k = 2, 3, 4 when 2^k | N - 1. The program maximises mu(H), resp. mu(E | J = -1), over all probability laws mu on G with |E_mu chi| <= delta for every nonprincipal chi. The disc |w| <= delta is replaced by the circumscribed polygon with 24 or more sides (2 for real characters), so the LP optimum is an upper bound for the true supremum; the ratio is linearised by the Charnes-Cooper substitution. The LP is solved on the cosets of the subgroup of which the set is a coset (legitimate: averaging a law over that subgroup keeps the hypothesis and the objective) and, for the seven moduli 15, 85, 91, 125, 325, 451, 561, on all units as well. A lower bound comes from the explicit law with density proportional to 1 - delta + delta h 1_H (S7), resp. 1 - delta + 2 delta J + delta h 1_E (anchored), whose character means were computed for every character.

- 164 programs on 19 moduli (15, 85, 91, 125, 325, 343, 451, 561, 697, 703, 1649, 2197, 2701, 4913, 8911, 18721, 29341, 31417, 410041), delta in {4·10^-4, 8.07·10^-4, 5·10^-3, 0.05, 0.2, 1/3}, indices h from 4 to 289.
- max |LP optimum - claimed bound| = 3.9·10^-8 (N = 4913, h = 289, the polygon slack); 85 programs on all units: 1.0·10^-13.
- The explicit law has nonnegative density, its largest character bias equals delta, and its conditional mass equals the claimed bound to 10^-9, in every row.

Examples at delta = 4·10^-4: 8911, S7, h = 4: LP 0.2503000000 = 1/4 + (3/4) delta. 410041, first round, x = 1/4: LP 0.2506002401 = f(1/4). 410041, later round at k = 3, x = 1/64: LP 0.0164128151 = f(1/64). 1649, first round, x = 1/12: LP 0.0840669601 = f(1/12).

So **f(x) is respected and is the exact supremum** for a single accepting coset, and 1/h + (1 - 1/h) delta is the exact supremum for a subgroup of index h, under the hypothesis alone (the extremal law of the anchored case is nonnegative for delta <= 1/3, that of a subgroup for every delta <= 1).

### 4.2 S7: (1/4 + delta)^7 or (1/4 + (3/4) delta)^7?

For N = 3 (mod 4) the liars are the subgroup H of index h >= 4, and one round passes with probability (1 - pi_0) mu(H) <= 1/h + (1 - 1/h) delta, which decreases in h for delta < 1. So the per-round bound is 1/4 + (3/4) delta, and since the rounds are independent draws from the same law, (1/4 + (3/4) delta)^7 is not only a bound but the **exact supremum** of the S7 acceptance over laws satisfying the hypothesis when [G:H] = 4 (take the extremal law of 4.1 with no mass on divisors of N). The SPEC's (1/4 + delta)^7 is valid and weaker. It does not matter for the target: at delta = 4·10^-4 the two values are 6.1550·10^-5 and 6.1722·10^-5; the largest delta keeping them below 10^-4 are 0.02436 and 0.01827, below 7·10^-5 they are 0.00659 and 0.00494 (`results/class_max.txt` and a bisection in exact arithmetic). The paper should state the sharp form.

### 4.3 The whole procedure: how much slack is in f(A) f(C)^(m-1)?

The acceptance of Phi(k, m) under a law nu on G^- is F(nu) = sum over anchor sets O of nu(E(O))^m, where the sets E(O) partition E_1. This is convex, not linear, in nu. `joint.py` (`results/joint.txt`) works on the quotient G/ker(psi) and reports: a feasible law of large F (the explicit single-tilt law, and for the two smallest quotients a Frank-Wolfe ascent over the laws satisfying the inner polygon constraints, re-checked against the true constraint |E chi| <= delta); and two valid upper bounds, the audit's product f(A) f(C)^(m-1) and the elementary refinement q f(C)^m + (f(A) - q f(C))^m, q = floor(f(A)/f(C)), which follows from sum_O nu(E(O)) <= f(A) and nu(E(O)) <= f(C) by convexity. In this run the Frank-Wolfe part was restricted to the quotients of order 64 (it needed more than 15 minutes per delta on the quotient of order 384 of N = 1649).

The single-tilt law (density proportional to 1 - delta + 2 delta J + delta h 1_E(O), for one anchor set O) is feasible by the argument of the audit's Proposition 6.3(b), and its acceptance has the closed form f(C)^m + (n - 1)(C(1 - 3 delta)/(1 - delta))^m for n anchor sets; `joint_closed.py` evaluates this and the two upper bounds in exact arithmetic (`results/joint_closed.txt`); `joint.py` builds each single-tilt law on the quotient, checks that its largest character bias over all characters of the quotient is exactly delta, and reproduces every single-tilt value of the table to the printed digits (18 runs: 29341, 85, 1649, and 410041 at levels 3 and 2).

| N, test | delta | uniform | feasible (single-tilt law) | elementary upper bound | product bound (audit) |
|---|---|---:|---:|---:|---:|
| 29341, Phi4, r = 3, n = 4 | 4·10^-4 | 6.1035·10^-5 | 6.1635·10^-5 | 6.1724·10^-5 | 6.3412·10^-5 |
| 29341 | 5·10^-3 | 6.1035·10^-5 | 7.0721·10^-5 | 8.3318·10^-5 | 9.5814·10^-5 |
| 85, Phi4, r = 2, D = 4, n = 2 | 4·10^-4 | 3.0518·10^-5 | 3.1215·10^-5 | 3.1215·10^-5 | 3.1807·10^-5 |
| 85 | 5·10^-3 | 3.0518·10^-5 | 4.1412·10^-5 | 4.1412·10^-5 | 4.9776·10^-5 |
| 1649, Phi8, r = 2, D = 6, n = 4 | 4·10^-4 | 3.6169·10^-5 | 3.7163·10^-5 | 3.7400·10^-5 | 3.9284·10^-5 |
| 1649 | 5·10^-3 | 3.6169·10^-5 | 5.5179·10^-5 | 8.6585·10^-5 | 8.7077·10^-5 |
| 410041, Phi8, r = 3, n = 16 | 4·10^-4 | 6.1035·10^-5 | 6.1504·10^-5 | 6.6405·10^-5 | 6.7507·10^-5 |
| 410041 | 5·10^-3 | 6.1035·10^-5 | 7.2129·10^-5 | 1.6618·10^-4 | 1.6770·10^-4 |

The supremum S of the acceptance under the hypothesis lies between the feasible value and the smaller upper bound. For N = 85 the two meet, so S is known exactly, and it is below the product bound (3.1215 against 3.1807·10^-5 at delta = 4·10^-4). For 29341, S lies in [6.1635, 6.1724]·10^-5 against the product bound 6.3412·10^-5: the product overstates the excess over 4^-7 by a factor between 3.4 and 4.0. For the Phi8 inputs the bracket is wider (410041: [6.150, 6.641]·10^-5 against 6.751·10^-5). On the two quotients where it was run, the Frank-Wolfe ascent never found a law better than the single-tilt law, which suggests that S is near the lower end; this is not proved. So the product bound is valid but **not tight**. This is slack, not an error, and the claimed bounds stand. Using the hypothesis alone, the elementary refinement would lower the SPEC 2.5 figures at delta = 4·10^-4 from 6.3412·10^-5 to 6.1724·10^-5 (Phi4) and from 6.7507·10^-5 to 6.6405·10^-5 (Phi8); it is valid for every N, because the anchor sets always partition E_1 (Theorem 3.1(b)).

### 4.4 A real, strongly biased law

`prime_law.py` evaluates the procedures exactly under the SPEC's min-of-three prime law scaled down to T = 2^8 ... 2^20 on 13 moduli, with delta the true bias of that law (computed over all characters by a multidimensional FFT; between 0.009 and 0.64). In all 67 cases every inequality of the audit holds: S7 per round <= 1/h + (1 - 1/h) delta, first round <= f(A), every anchor <= f(C), whole procedure <= f(A) f(C)^(m-1). At T = 2^20 the acceptance is already within about 1 per cent of 4^-7 = 6.1035·10^-5 (1024651: 6.0433·10^-5; 29341: 6.1445·10^-5; 410041: 6.1388·10^-5).

## 5. Limits (task 4)

**N = 3 (mod 4).** Below 790,000 every composite N = 3 (mod 4) with liar density 1/4 is p(2p-1) (18 of them) or 8911 = 7·19·67; all 19 are removed by the 8N+1 screen (`results/limits_s7.txt`). Density 1/4 after the screens first occurs at 1024651 (T1), and in the short-base domain at the eligible inputs of 3.5 (T2). After the 8N+1 screen the largest density below 790,000 is 1/8, exactly for q = 4p - 3; next 1/9 (27) and 1/12 (q = 6p - 5, 3q = 2p + 1, and two three-prime non-Carmichael numbers 7107, 35371). For a density-1/4 composite, m uniform rounds accept with probability exactly 4^-m: 4^-6 = 2.44·10^-4 > 10^-4 >= 4^-7. Under a law satisfying the hypothesis, one round passes with probability at least (1 - pi_0)(1/4 - (3/4) delta) (Theorem 6.1 applied to the coset H), so six rounds accept with probability at least about 0.2497^6 = 2.42·10^-4 at delta = 4·10^-4; the measured per-round rates with the real 64-bit law on two eligible inputs above 2^64 lie between 0.24995 and 0.25050 (section 2.3). **Seven rounds are necessary for independent strong tests**, as SPEC section 1 says. As the audit notes, 8911 itself is triangular and is rejected by screen 3; tests should use 1024651 or the inputs of 3.5.

**Level-2^k anchoring.** (`results/limits_levels.txt`, `results/limits_table.txt`.) T2 on squarefree semiprimes with D = 2, 4, 6, 8, 10 and v2(p - 1) = k = v2(N - 1) for every k from 3 to 11, and on three-prime Carmichael numbers with t_i = s for s from 1 to 9 (up to 2.45·10^19): every value equals 2^{(1-r)(1+k(m-1))}/D^m for m = 2, 3, 4; 0 disagreements. The least number of rounds for a worst-case 10^-4, recomputed from the classes:

| k | uniform bases: rounds, D to screen, bound | delta = 4·10^-4: rounds, D to screen, bound |
|---:|---|---|
| 2 | 4, {2}, 6.10·10^-5 | 4, {2}, 6.34·10^-5 |
| 3 | 3, {2, 4}, 6.10·10^-5 | 3, {2, 4}, 6.75·10^-5 |
| 4 | 3, {2}, 3.05·10^-5 | 3, {2}, 3.39·10^-5 |
| 5 | 3, none, 6.10·10^-5 | 3, none, 6.75·10^-5 |
| 6 | 2, {2, 4, 6, 8}, 7.81·10^-5 | 3, none, 1.86·10^-5 |
| 7 | 2, {2, 4, 6}, 6.10·10^-5 | 3, none, 5.54·10^-6 |
| 8 | 2, {2, 4}, 5.43·10^-5 | 3, none, 1.90·10^-6 |
| 9, 10 | 2, {2}, 6.10·10^-5 and 3.05·10^-5 | 3, none |
| >= 11 | 2, none, <= 6.10·10^-5 | 3, none |

This is the audit's table of section 7.2. With short bases two rounds cannot be certified by the transfer argument for any k: f(C) >= 2 delta/(1 - delta), so f(A) f(C) >= f(1/4) · 2 delta/(1 - delta) = 2.0056·10^-4 at delta = 4·10^-4; two rounds would need delta <= 7.78·10^-5 at k = 6 and delta <= 1.997·10^-4 even for large k. The square tests 4acN + (c - a)^2 = (2acw + a + c)^2 that remove a class D = ac are correct (identity checked by expansion).

**Exponent bound of `limit.md`** (audited in the audit's section 7.3, not part of my task list): for all primes p = 1 (mod 4) below 600 and all 1 <= t <= 2(p - 1) (27,560 pairs), the non-residues take h/gcd(2, h) values, h = (p - 1)/gcd(t, p - 1), so "at most m values" forces gcd(t, p - 1) >= (p - 1)/(2m); constants 0.401614 and 0.4995965 confirmed (`results/limits_expo.txt`).

## 6. Decisions on the three claims (task 5)

**(a) "The Phi8 class list of SPEC 2.5 contains pairs that cannot occur for N = 1 (mod 8)." True.** In the Phi8 branch a nonzero acceptance needs every t_i >= s >= 3 (otherwise E_1 is empty), so every prime factor is 1 (mod 8). Then A = 2^{1-r}/D equals 1/25 only for r = 1 and D = p^{e-1} = 25, i.e. p = 5, which is not 1 (mod 8) (indeed 5^e = 5 mod 8 for odd e). (1/10, 1/40) needs r = 2 and D = 5, but D is even for squarefree semiprimes (step 4 of section 1) and D >= 17 otherwise. The true class maxima are (1/289, 1/289) (attained at 17^3 = 4913), (1/12, 1/48) for squarefree semiprimes (attained at 1649 and at eligible inputs above 2^64), at most (1/34, 1/136) with a repeated factor, (1/4, 1/64) for r = 3 (attained), at most (1/8, 1/512) for r >= 4. The listed pairs are componentwise upper bounds of these and f is increasing, so the SPEC's Phi8 bound is **valid but not sharp**. At delta = 4·10^-4 the maximum over the SPEC pairs is f(1/25)^3 = 6.7759·10^-5; over the true classes it is f(1/4) f(1/64)^2 = 6.7507·10^-5, and the row r = 3 is the largest for every delta in [0, 1/3), not only on the audit's grid: the difference to the row (1/12, 1/48) is eps q(eps) with eps = (1 - 3 delta)/(1 - delta) and q(eps) = 5/32 - (1263/4096) eps + (67295/442368) eps^2, which is positive on [0, 1] (positive leading coefficient, vertex at 1.0135 > 1, q(1) = 11/442368 > 0), and every other row is dominated termwise (`class_max.py`).

**(b) "The true Phi8 supremum with uniform bases is 4^-7." True**, in the model of the audit (retained bases uniform on G^-): the acceptance is 2^{7(1-r)}/D^3, at most 2^-14 for every eligible composite, with equality exactly for three-prime Carmichael numbers with v2(p_i - 1) = v2(N - 1); eligible ones above 2^64 exist and were confirmed by T2 (section 3.5). So "0.000064" in the phi8 README and SPEC 2.5 should read 4^-7 = 6.1035·10^-5, a maximum and not only a supremum. With the SPEC's wide law (uniform on [2, N-2]) the value for each N is rho^3 times its uniform value, rho = (phi/2)/(phi/2 + N - 1 - phi) < 1 (a base sharing a factor with N ends the run), so 4^-7 is never attained; the extremal inputs above 2^64 of section 3.5 come within a relative 1.2·10^-5 of it (the members of the family (x+1)(3x+1)(5x+1): 1.0·10^-5 for S7, 1.1·10^-5 for Phi4, 8.2·10^-6 for Phi8).

**(c) "No trial division is needed for any counting bound." True.** Every class bound of Corollaries 3.3 and 3.4 uses only p_i = 1 (mod 2^s), which the first round forces, and the polygonal screens; the S7 bound uses [G:H] >= 4, which holds for every odd composite N != 9, and 9 is not in the S7 branch. The exhaustive data confirm it: below 790,000 without any trial division, the maxima after the polygonal screens are S7 1/8 per round, Phi4 2^-14, Phi8 2^-14, all within the bounds. The SPEC's parenthesis "(The proofs need the bound to be at least 97.)" is therefore unsupported as far as the counting is concerned. A text search found no use of the numbers 97 or 997 in `sampler_bound_A.md` and `sampler_bound_B.md` either, but the delta lemma is outside this review; if it does need the bound, SPEC 2.2 should say so and point to the place. Keeping trial division is harmless (it only removes composites).

## 7. Errors and imprecisions found

### In the audit (none affects a bound)

7.1. **Section 5.4, table "Products of two primes", family 3q = 2p + 1.** The column "example above 2^64" lists 4294967563·2863311709 = 12297830912913095167, 4294970749·2863313833 = 12297849157942070917 and 4294968409·2863312273 = 12297835757636983657. All three are **below** 2^64 = 18446744073709551616: here q < p, so N is about (2/3)p^2 and p > 2^32 is not enough; N > 2^64 needs p > 5.26·10^9. Examples above 2^64 with the same exact values (both factors prime, all pre-screens passed): 5260239343·3506826229 = 18446745298850127547 (S7, (1/12)^7), 5260240213·3506826809 = 18446751400728270317 (Phi4, 1/165888), 5260244761·3506829841 = 18446783298838713001 (Phi8, 1/27648) (`results/fix_examples.txt`).

7.2. **Section 5.4, family (x+1)(3x+1)(5x+1).** The rows called "the first member above 2^64 (x > 1.1·10^6)" are not the first in two classes. N > 2^64 already for x >= 1071378. The first members above 2^64 are x = 1073262 (class 42 mod 60, S7: N = 18544244232165345091 = 1073263·3219787·5366311) and x = 1072212 (class 12 mod 120, Phi4: N = 18489870545298309541 = 1072213·3216637·5361061), not x = 1106922 and x = 1104612. Both new numbers are eligible and attain 4^-7 (T2, `results/t2_big.txt`). The Phi8 rows (x = 1117032, 1137552, 1142592) are correct.

7.3. **Section 5.3, "What the screens remove among the composites with acceptance at least 10^-7".** The count 189 (S7) is right, but 84 (Phi4), 96 (Phi8) and 125 (16N+9) are not counts of composites with acceptance >= 10^-7: those are 83, 80 and 118. The audit's numbers are reproduced exactly when the Carmichael numbers of acceptance 0 that the screens remove are added (1, 16 and 7 of them), which suggests they were taken from the audit's records file (acceptance >= 10^-7 **or** Carmichael). The largest values quoted (2^-11 at 2701, 2^-10 at 18721, 2^-13 at 31417) are right.

7.4. **Section 0 (paragraph after the table) and the summary's open issues:** "approached but not attained". "Not attained" is right. "Approached", i.e. that the supremum over N of the wide-law acceptance is still 4^-7, would need extremal three-prime Carmichael numbers with arbitrarily large least prime factor; whether infinitely many three-prime Carmichael numbers exist is, to my knowledge, open (it would follow from Dickson's conjecture applied to the family (x+1)(3x+1)(5x+1), as the audit says elsewhere). Proved: values within a relative 1.2·10^-5 of 4^-7 occur inside the short-base domain (section 6b).

I found no error in the proofs, in the statements of the theorems, in the bounds, or in the other numbers of the audit that I re-computed: its sections 5.2, 5.3 (counts by family), 5.4 (apart from the rows of items 7.1 and 7.2 above), 6, 7.1 and 7.2 (`results/verify_examples.txt`, `results/verify_counts.txt`, `results/check_bf_lt500000.txt`).

### In SPEC.md and in the audited notes

7.5. SPEC 2.5 and `phi8/README.md`, Phi8: the class pairs (1/25, 1/25) and (1/10, 1/40) cannot occur; the uniform bound 0.000064 should be 4^-7 (attained); at delta = 4·10^-4 the sharp class maximum is f(1/4) f(1/64)^2 = 6.7507·10^-5 (section 6a). (As in the audit.)

7.6. SPEC 2.5, S7: (1/4 + delta)^7 is valid; the sharp bound, and the exact supremum under the hypothesis, is (1/4 + (3/4) delta)^7 (section 4.2). (As in the audit; `character_bound.md` has the sharp per-round expression.)

7.7. SPEC 2.2 item 1: "The proofs need the bound to be at least 97": not true of the counting proofs (section 6c). (As in the audit.)

7.8. SPEC 2.5, last sentence: "With wide bases, delta = 0". For S7 this is not literally true: a wide base is uniform on [2, N-2], so conditioned on being a unit it is uniform on G minus {1, -1}, whose even characters have mean -2/(phi - 2), and non-units occur. The bound itself holds directly, because one round passes with probability (L - 2)/(N - 3) <= L/phi <= 1/4 (audit, end of section 2). For Phi4/Phi8 the retained wide base is exactly uniform on G^- (J(1) = J(-1) = 1 when N = 1 mod 4), so there delta = 0 is right. New in this report; wording only.

7.9. SPEC 2.4 does not say what a wide base with Jacobi symbol 0 does in Phi4/Phi8 (for short bases 2.3 returns `composite` when p | N). Either "return composite" or "draw again" keeps the bound (the simulator implements both, `results/mc_part1.txt`); "return composite" is natural, since gcd(base, N) is a proper factor. New in this report.

7.10. `anchor.md`, "D >= 5 because 2 and 3 were screened", and `character_bound.md`, the missing reason why index 3 is impossible for two prime factors: minor, as the audit says (no screening is needed; the index is even).

## 8. External statements used

- J. Sorenson and J. Webster, "Strong pseudoprimes to twelve prime bases", arXiv:1509.00864v1 (2 Sep 2015), Theorem 1.1: "psi_12 = 3186 65857 83403 11511 67461" and "psi_13 = 33170 44064 67988 73859 61981", where psi_m is defined in the introduction as "the smallest integer that is a strong pseudoprime to the first m prime bases". VERIFIED in the arXiv PDF (pages 1-2) on 27 Nov 2026; the journal version (Math. Comp. 86 (2017) 985-1003) was not consulted. Used for: the 64-bit primality test of `sim.c` (exact for all 64-bit n), and `calc.is_prime` / `c3enum.c` for n below psi_12. Every prime factor of the examples above 2^64 quoted in this report was in addition certified by trial division up to its square root (`tdiv.c`, `results/tdiv.txt`, 48 numbers) or is below 2^33 and covered by the theorem.
- Korselt's criterion is used only as the definition "squarefree, p - 1 | N - 1 for every p | N" of a Carmichael number; no proof depends on it.
- Counts of Carmichael numbers: the complete list of three-prime Carmichael numbers with least prime factor at most 99991 (`c3enum.c`, own derivation of the classical parametrisation, `results/c3_1e5.txt.gz`) gives 172 below 10^9, 1000 below 10^12 and 6083 below 10^15; these agree with the values I remember from R. G. E. Pinch's tables of Carmichael numbers. UNVERIFIED against the source; nothing depends on them.

## 9. Files, reproduction, and what was cut short

Code in `notes/anchor_review/` (C: `cc -O2`; `sim` additionally `$(pkg-config --cflags --libs gmp)`; Python 3.11 with numpy and scipy for the LPs):

| file | content |
|---|---|
| `bf.c`, `naive_ref.py` | T1: every unit enumerated; slow literal reference |
| `localbf.c`, `calc.py` | T2 (local enumeration + CRT), T3 (closed formulas), pre-screens of SPEC 2.2, factoring, exact primality below psi_12 |
| `check_bf.py` | T1 against T3 (every line) and T2; maxima by procedure and screens |
| `sim.c`, `mc_check.py` | simulator of SPEC 2.2-2.4; Monte Carlo against exact values (part 1 wide bases, part 2 real 64-bit law) |
| `attack.py`, `attack_t2.py`, `t2_big.py`, `c3enum.c`, `c3_analyse.py` | constructions (section 3) |
| `screen_check.py` | what the polygonal screens remove below 10^9 (section 3.6) |
| `transfer_lp.py`, `lp_summary.py`, `joint.py`, `joint_closed.py` | linear programs for the transfer; whole-procedure slack, numerically and in closed form (section 4) |
| `prime_law.py` | exact evaluation under the scaled-down real base law |
| `class_max.py` | class maxima, thresholds in delta, the proof that the row r = 3 is the largest |
| `limits.py` | section 5 |
| `verify_examples.py`, `verify_counts.py`, `tdiv.c` | re-computation of the audit's examples and counts; primality certificates |
| `results/` | all outputs quoted; `bf_lt790000.txt.gz` (the full enumeration, SHA-256 of the uncompressed file 357ff283...3e62) and `c3_1e5.txt.gz` (SHA-256 3761d1b3...aa7) |

`attack_t2.py`, `c3_analyse.py` and `check_bf.py` were run on uncompressed copies of these two files in the scratch directory; `gunzip` restores them. Two edits after the runs: in `t2_big.py` the label "N > 10^12" of the semiprime rows now reads "p > 10^6" (for 3q = 2p + 1, N is about 6.7·10^11; `results/t2_big.txt` still has the old label); `joint.py` got the option to skip the Frank-Wolfe ascent, a cache for the quotient, and evaluates each character once instead of once per atom (a speed fix that does not change any value); `results/joint.txt` comes from that version.

Cut short or not done, on a machine with load average 110 to 170, never more than 4 of my processes at a time:

- The exhaustive enumeration stops at 790,000 (the plan was 10^6; about two more CPU hours would have been needed). Above it the evidence is T2 (CRT enumeration), which needs the factorisation but not the theory.
- `attack_t2.py` evaluates at most 150 candidates per construction modulus L and 6 Carmichael numbers per branch and decade; the full candidate lists are larger (counts printed in the output).
- The whole-procedure optimisation of section 4.3 gives a lower bound (a feasible law) and an upper bound, not the exact supremum, except where the two coincide; the Frank-Wolfe ascent was run only on the two smallest quotients.
- The delta lemma, the literature claims of the audited notes, and the sections of `limit.md` after the exponent bound were not reviewed.
