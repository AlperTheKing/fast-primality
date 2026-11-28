# Audit of the counting arguments behind S7, Phi4 and Phi8, and of the limits of this family of tests

27 Nov 2026. Audited: `SPEC.md` v0, sections 1 and 2, and four earlier notes

- `primality/research/grh/anchor.md` (Phi4),
- `primality/research/grh-depth/phi8/README.md` (Phi8),
- `primality/research/grh/character_bound.md`, section 2 (strong liars inside a subgroup of index at least 4),
- `primality/research/grh-depth/limit.md` (exponent lower bound).

Code and raw results are in `notes/anchor_audit/`; section 10 lists them.

**Where GRH is used.** Nowhere in this note. Every theorem below is an unconditional statement about the finite group (Z/N)^*. GRH enters the project through one hypothesis only: "|E_mu chi| <= delta for every nonprincipal character chi modulo N" (the delta lemma of SPEC 2.5). It appears as an assumption in Theorems 6.1 to 6.4 and, in the same way, in the short-base form of the exponent bound of `limit.md` (section 7.3). That lemma is not part of this audit.

## 0. Findings

| # | Item | Verdict |
|---|---|---|
| 1 | S7, uniform bases, bound 4^-7 | Correct and attained. Per round the liar density is at most 1/4; in the branch N = 3 (mod 4) it equals 1/4 exactly for Carmichael numbers with three prime factors (and for p(2p-1), which screen 3 rejects), and is at most 1/8 otherwise (Corollary 2.2). Eligible example above 2^64: 18482222789491348291 = 18671 · 728131 · 1359493391. |
| 2 | Phi4, uniform bases, bound 4^-7 | Correct and attained; the exact acceptance probability is 2^(7(1-r)) / D^4 (Theorem 3.1). The maximum 4^-7 occurs exactly at Carmichael numbers with three prime factors, all = 5 (mod 8). Eligible example above 2^64: 18545653312514070157 = 7573 · 2127733 · 1150951573. |
| 3 | Phi8, uniform bases, bound 6.4·10^-5 | Valid as an upper bound, but **not attained and not the supremum**. The exact acceptance probability is 2^(7(1-r)) / D^3; the true supremum over eligible composites is 4^-7 = 6.1035·10^-5, attained exactly at Carmichael numbers with three prime factors p_i with v2(p_i - 1) = v2(N - 1). The pairs (1/25, 1/25) and (1/10, 1/40) of the table in SPEC 2.5 cannot occur when N = 1 (mod 8); the true class maxima are (1/289, 1/289) and (1/12, 1/48) (Corollary 3.4). Eligible example above 2^64: 20174599212058811521 = 18049 · 703873 · 1588025473. |
| 4 | The screens 8N+1 and 16N+9 | Correct, and exactly the right ones: a non-square composite N = 1 (mod 4) has Phi4 acceptance above 4^-7 if and only if N = p(2p-1) with both factors prime; a non-square composite N = 1 (mod 8) has Phi8 acceptance above 4^-7 if and only if N = p(2p-1) or N = p(4p-3) with both factors prime (Proposition 4.2). The implications "square, hence composite" hold for N > 3 and N > 7 respectively. |
| 5 | Trial division | Not needed for any of the three uniform-base counting bounds: the branch conditions force every prime factor to be 1 (mod 4) for Phi4 and 1 (mod 8) for Phi8 whenever the first round can pass at all. The remark "the proofs need the bound to be at least 97" in SPEC 2.2 cannot refer to the counting. |
| 6 | Exhaustive computation | Brute force over all units for all 208,462 odd composites below 500,000, and counting from the group structure for all 449,152,466 odd composites below 10^9: no disagreement with each other or with the closed formulas. Maxima after the screens: S7 1/4 per round (first at 1024651), Phi4 2^-14 (first at 29341), Phi8 2^-14 (first at 410041). Section 5. |
| 7 | Transfer to a law with character bias delta | (i) true; (ii) true; both are best possible under the hypothesis alone. (iii) S7: the argument gives (1/4 + (3/4) delta)^7; the SPEC's (1/4 + delta)^7 is valid but weaker. Phi4: f(1/4) f(1/16)^3 correct. Phi8: max f(A) f(C)^2 correct; with the true classes the maximum is f(1/4) f(1/64)^2. Every accepting set is a single coset inside {Jacobi = -1}, first round and later rounds, for every anchor; independence and the conditioning on "p does not divide N" are used correctly. Section 6. |
| 8 | Limits | (i) For N = 3 (mod 4) seven rounds cannot be reduced: m rounds accept the composites of row 1 with probability exactly 4^-m under uniform bases, and at least (1/4 - (3/4) delta)^m (up to the negligible chance of drawing a factor) under a law with bias delta. After the 8N+1 screen the worst product of two primes is p(4p-3), density 1/8. (ii) Level-k anchoring (z = a^((N-1)/2^k), N = 1 mod 2^k) has acceptance 2^((1-r)(1+k(m-1))) / D^m with m rounds; with uniform bases three rounds suffice for k = 3, 4, 5 and two rounds for k >= 6 (with extra square screens up to k = 10); with short bases at delta = 4·10^-4 two rounds can never be certified by the transfer bound, three rounds suffice for every k >= 3. (iii) The exponent lower bound of `limit.md` is correct as stated. Section 7. |
| 9 | Errors in the audited material | No claimed bound is invalid. Non-sharp or imprecise statements are listed in section 8. |

"Uniform bases" means, as in the task: uniform on the units for S7, uniform on the units with Jacobi symbol -1 for Phi4 and Phi8. With the wide-base law of SPEC 2.1 (uniform on [2, N-2]) the same numbers are upper bounds that are approached but not attained, because a base sharing a factor with N never leads to acceptance (and, for S7, the liars 1 and N-1 lie outside the range); see sections 2 and 6.

## 1. Notation and three lemmas

Throughout, N is an odd composite integer with factorisation N = prod_{i=1..r} p_i^{e_i} (r distinct primes), G = (Z/N)^*, phi = |G|.

- N - 1 = 2^s d with d odd; p_i - 1 = 2^{t_i} u_i with u_i odd; t = min_i t_i.
- n_i = p_i^{e_i - 1} (p_i - 1) is the order of (Z/p_i^{e_i})^*; g_i = gcd(d, u_i).
- J is the Jacobi symbol modulo N and G^- = {a in G : J(a) = -1}.
- When t_i >= s for all i: D = prod_i p_i^{e_i - 1} · 2^{t_i - s} · u_i / g_i, a positive integer.
- A *Carmichael number* is a squarefree composite N with p_i - 1 | N - 1 for all i. (By Korselt's criterion these are the composites with a^{N-1} = 1 for all units a; only the divisibility property is used below.)
- "Eligible" means: N passes the pre-screens of SPEC 2.2 and lies in the branch of the procedure in question.

**Lemma 1.1 (power maps on a cyclic group).** Let C be cyclic of even order n, E a non-negative integer and g = gcd(E, n). The map x -> x^E is an endomorphism of C with kernel of order g and image the subgroup of order n/g; every non-empty fibre has g elements. The element -1 of order 2 lies in the image if and only if n/g is even.

*Proof.* Identify C with Z/n; the map is k -> Ek, with image gZ/nZ and kernel (n/g)Z/nZ. A cyclic group contains an element of order 2 iff its order is even, and -1 is the only such element of C. ∎

**Lemma 1.2 (local structure).** For odd p the group (Z/p^e)^* is cyclic of order n = p^{e-1}(p-1). If gamma generates it then gamma generates (Z/p)^* as well, so the Legendre symbol of gamma^k modulo p is (-1)^k. Since d | N - 1 and p_i | N, gcd(d, p_i) = 1, hence for every j >= 0

    gcd(2^j d, n_i) = 2^{min(j, t_i)} g_i.

**Lemma 1.3 (2-adic bookkeeping).** (a) t <= s. (b) If t_i >= s for all i, then the sum of the e_i over the indices with t_i = s is odd.

*Proof.* (a) Every p_i is 1 modulo 2^t, hence so is N. (b) Write p_i = 1 + 2^s eps_i (mod 2^{s+1}) with eps_i = 1 if t_i = s and 0 if t_i > s. Because 2s >= s + 1, p_i^{e_i} = 1 + 2^s eps_i e_i (mod 2^{s+1}) and N = 1 + 2^s sum_i eps_i e_i (mod 2^{s+1}). As v2(N - 1) = s exactly, the sum is odd. ∎

By the Chinese remainder theorem G is the product of the cyclic groups (Z/p_i^{e_i})^*, and for any target c = (c_i) the number of a in G with a^E = c is the product of the local solution counts. This is used without further comment.

## 2. S7: the strong test

A unit a is a *strong liar* if a^d = 1 or a^{2^j d} = -1 for some 0 <= j < s. Let L be the number of strong liars.

**Theorem 2.1.** Let N be an odd composite number.

(a) L = (1 + (2^{rt} - 1)/(2^r - 1)) · prod_i g_i.

(b) Every strong liar lies in H = {a in G : a^{2^{t-1} d} = +1 or -1}. H is a subgroup of G of index

    [G : H] = 2^{r-1} · prod_i 2^{t_i - t} · p_i^{e_i - 1} · u_i / g_i ,

and the liars are all of H if and only if t = 1 or r = 1.

(c) [G : H] >= 4 unless N = 9. Hence L/phi <= 1/4 for every odd composite N other than 9.

*Proof.* (a) The equation a^d = 1 has prod_i gcd(d, n_i) = prod_i g_i solutions (Lemmas 1.1, 1.2). For 0 <= j < s, the equation a^{2^j d} = -1 is solvable modulo p_i^{e_i} iff n_i / gcd(2^j d, n_i) = p_i^{e_i - 1} 2^{t_i - min(j, t_i)} u_i / g_i is even, i.e. iff j < t_i; so it is solvable in G iff j < t, and then it has prod_i 2^j g_i solutions. The s + 1 conditions are mutually exclusive (if a^{2^j d} = -1 then a^{2^i d} is neither 1 nor -1 for i < j, and is 1 for i > j). Since t <= s, L = prod g_i · (1 + sum_{j=0}^{t-1} 2^{jr}).

(b) If a^d = 1 then a^{2^{t-1} d} = 1. If a^{2^j d} = -1 then j < t by the solvability criterion, and a^{2^{t-1} d} = (-1)^{2^{t-1-j}} is +1 or -1. So liars lie in H. H is the preimage of the subgroup {1, -1} under the endomorphism a -> a^{2^{t-1} d}. Its kernel has prod_i 2^{t-1} g_i elements, and -1 is in the image because locally n_i / gcd(2^{t-1} d, n_i) contains the factor 2^{t_i - t + 1}. So |H| = 2 · 2^{(t-1) r} prod g_i and [G:H] = prod_i (p_i^{e_i-1} 2^{t_i} u_i) / (2 · 2^{(t-1)r} prod g_i), which is the stated formula. Finally L/|H| = (2^r - 2 + 2^{rt}) / ((2^r - 1) 2^{rt - r + 1}), which is 1 if t = 1 or r = 1, and smaller than 1 otherwise (the difference of denominator and numerator is (2^{r-1} - 1)(2^{rt-r+1} - 2)).

(c) r = 1: the index is p^{e-1} with e >= 2, which is 3 only for N = 9 and at least 5 otherwise. r >= 3: the index is a multiple of 2^{r-1} >= 4. r = 2: the index is even. If it were 2, then N = pq would be squarefree with t_1 = t_2 = t and u_i | d, so p - 1 | N - 1 and q - 1 | N - 1 (recall t <= s). But N - 1 = p(q - 1) + (p - 1) gives q - 1 | p - 1, and symmetrically p - 1 | q - 1, so p = q, a contradiction. ∎

Part (a) is Monier's formula; see section 9 for the comparison with the literature.

**Corollary 2.2 (the S7 branch).** Let N = 3 (mod 4) be composite. Then s = t = 1, the strong liars are exactly the subgroup H = {a : a^{(N-1)/2} = +1 or -1}, and L/phi = 1/[G:H]. Moreover:

(a) L/phi = 1/4 if and only if either N = p(2p - 1) with p = 3 (mod 4) and p, 2p - 1 prime, or N is a Carmichael number with exactly three prime factors (which are then all 3 mod 4).

(b) In every other case L/phi <= 1/8. For N = pq with p = 1 + 2u, q = 1 + 2^{1+j} v (u, v odd, j >= 1; one prime factor must be 3 and the other 1 modulo 4), put g = gcd(u, v), a = u/g, c = 2^j v/g. Then L/phi = 1/(2ac). So after the 8N+1 screen, which removes the family (a, c) = (1, 2), the worst product of two primes is q = 4p - 3 with density 1/8, followed by q = 6p - 5 and 3q = 2p + 1 with density 1/12.

(c) With seven independent bases uniform on G, S7 accepts N with probability exactly (L/phi)^7 <= 4^-7, with equality exactly in case (a).

*Proof.* s = 1 and t <= s give t = 1; apply Theorem 2.1(b). The index is 2^{r-1} W with W = prod_i 2^{t_i - 1} p_i^{e_i - 1} u_i / g_i.

r = 1: N = p^e with e odd, e >= 3, so the index is p^{e-1} >= 9.

r = 3: the index is 4W, and W = 1 iff N is squarefree, all t_i = 1 and u_i | d, i.e. iff p_i - 1 = 2u_i divides 2d = N - 1 for all i: a Carmichael number. Conversely a Carmichael number N = 3 (mod 4) has p_i - 1 | N - 1 = 2d, so all t_i = 1. If W > 1 the index is at least 8. r >= 4: the index is at least 8.

r = 2: N = 3 (mod 4) forces exactly one of the two primes to be 3 (mod 4) with odd exponent. If N = pq is squarefree, the other prime has t_2 = 1 + j with j >= 1. Then N - 1 = (p-1)(q-1) + (p-1) + (q-1) = 2 [2^{1+j} uv + u + 2^j v], the bracket is odd and equals d, and gcd(d, u) = gcd(2^j v, u) = g, gcd(d, v) = gcd(u, v) = g. So W = 2^j (u/g)(v/g) = ac and the index is 2ac, where a and c/2^j are coprime odd numbers. ac = 2 means u = v, j = 1, i.e. q = 2p - 1; ac = 4 means q - 1 = 4(p - 1); ac = 6 means (a, c) = (1, 6) or (3, 2). If N is not squarefree, W is divisible by an odd prime factor of N, so W is not 1, 2 or 4; W = 3 would force N = 9q with q = 3 (mod 4) and u_q | d, but d = (9q - 1)/2 = 9u_q + 4 gives u_q | 4, u_q = 1, q = 3, impossible. So W >= 5 and the index is at least 10. ∎

*Bases uniform on [2, N-2].* SPEC 2.1 uses this law for wide bases. A non-unit never passes; 1 and N-1 are liars outside the range; so one round passes with probability (L - 2)/(N - 3), which is at most L/(N - 1) <= L/phi because L <= N - 1. The bound 4^-7 holds, but is not attained; for the example in row 1 of section 0 the value is 4^-7 (1 - 3.8·10^-4), the relative deficit being about 7(1/p_1 + 1/p_2 + 1/p_3).

## 3. Phi4, Phi8 and the general anchored test

**Definition.** Let k >= 2, m >= 1, and let N = 1 (mod 2^k) be odd and not a perfect square. The test Phi(k, m) takes bases a_1, ..., a_m in G^-, computes z_j = a_j^{(N-1)/2^k}, and accepts iff z_1^{2^{k-1}} = -1 and z_j lies in {z_1^i : i odd} for 2 <= j <= m. Phi4 of SPEC 2.4 is Phi(2, 4) (the set is {z_1, -z_1}); Phi8 is Phi(3, 3) (the set is {z_1, -z_1, z_1^3, -z_1^3}).

N not a square makes J a nonprincipal character, so |G^-| = phi/2. If N is a perfect square, G^- is empty and no base is ever retained; the square screen is needed for the procedure to terminate at all.

A prime N always passes: for a non-residue a, z = a^{(N-1)/2^k} satisfies z^{2^{k-1}} = a^{(N-1)/2} = -1, so z has order 2^k, and the elements of order 2^k of the cyclic group F_N^* are the odd powers of any one of them.

**Theorem 3.1.** Let N be odd, composite, not a perfect square, N = 1 (mod 2^k), k >= 2.

(a) The set E_1 = {a in G : a^{(N-1)/2} = -1} is non-empty if and only if t_i >= s for all i. In that case E_1 is a coset of the subgroup ker(a -> a^{(N-1)/2}), |E_1| = 2^{(s-1) r} prod_i g_i, and E_1 is contained in G^-.

(b) Let a_1 be in E_1 and z_1 = a_1^{(N-1)/2^k}. The accepting set of a later round, E(z_1) = {a in G : a^{(N-1)/2^k} in {z_1^i : i odd}}, equals a_1 · Lambda(z_1), where Lambda(z_1) = {a in G : a^{(N-1)/2^k} in <z_1^2>} is a subgroup of G. Its size is 2^{k-1} · 2^{(s-k) r} prod_i g_i for every anchor, and E(z_1) is contained in E_1, hence in G^-.

(c) With independent bases uniform on G^-, Phi(k, m) accepts N with probability exactly

    A · C_k^{m-1},   A = 2^{1-r} / D,   C_k = 2^{k(1-r)} / D,

if t_i >= s for all i, and with probability 0 otherwise. In closed form the probability is 2^{(1-r)(1 + k(m-1))} / D^m.

*Proof.* (a) Put M = (N-1)/2 = 2^{s-1} d. By Lemmas 1.1 and 1.2, x^M = -1 is solvable modulo p_i^{e_i} iff n_i / (2^{min(s-1, t_i)} g_i) is even, i.e. iff t_i >= s, and then it has 2^{s-1} g_i solutions. A non-empty fibre of an endomorphism is a coset of its kernel. For the Jacobi symbol let a be in E_1 and a = gamma_i^{k_i} modulo p_i^{e_i} with gamma_i a generator. Then M k_i = n_i/2 (mod n_i). The right side has 2-adic valuation t_i - 1 < v2(n_i), so v2(M k_i) = t_i - 1 and v2(k_i) = t_i - s. Hence k_i is odd iff t_i = s, the Legendre symbol of a modulo p_i is -1 iff t_i = s (Lemma 1.2), and J(a) = (-1)^{sum of e_i over t_i = s} = -1 by Lemma 1.3(b).

(b) Let psi(a) = a^{(N-1)/2^k}, an endomorphism of G. Since z_1^{2^{k-1}} = -1, z_1 has order 2^k and {z_1^i : i odd} = z_1 <z_1^2>, a coset of the subgroup <z_1^2> of order 2^{k-1}. This subgroup lies in the image of psi (z_1^2 = psi(a_1^2)), so psi^{-1}(z_1 <z_1^2>) = a_1 psi^{-1}(<z_1^2>) and |Lambda(z_1)| = 2^{k-1} |ker psi| = 2^{k-1} prod_i 2^{min(s-k, t_i)} g_i = 2^{k-1} 2^{(s-k) r} prod_i g_i, using t_i >= s. For a in E(z_1), a^{(N-1)/2} = psi(a)^{2^{k-1}} = (z_1^i)^{2^{k-1}} = (-1)^i = -1 with i odd.

(c) By (a), the first round passes with probability |E_1| / (phi/2) = 2 · 2^{(s-1) r} prod g_i / prod (p_i^{e_i - 1} 2^{t_i} u_i) = 2^{1-r} / D. Given a_1, each later base passes with probability |E(z_1)| / (phi/2) = 2^k 2^{-kr} / D, the same number for every anchor, and the later bases are independent of a_1 and of each other. ∎

**Proposition 3.2 (the values of D).** In the situation of Theorem 3.1 assume t_i >= s for all i. Then every p_i is 1 (mod 2^s), and:

(a) r = 1: N = p^e with e odd, e >= 3, and D = p^{e-1}.

(b) r = 2, N = pq squarefree: exactly one prime, say p, has t_p = s; write p = 1 + 2^s u, q = 1 + 2^{s+j} v with j >= 1 and u, v odd, g = gcd(u, v), a = u/g, c = 2^j v/g, w = 2^s g. Then p = 1 + aw, q = 1 + cw, gcd(a, c) = 1, a is odd, c is even, and

    D = ac,    4ac·N + (c - a)^2 = (2acw + a + c)^2.

In particular D is even; D = 2 iff q = 2p - 1; D = 4 iff q = 4p - 3; D = 6 iff q = 6p - 5 or 3q = 2p + 1.

(c) r = 2, N not squarefree: D >= min(p_1, p_2) >= 2^s + 1.

(d) r >= 3: D = 1 if and only if N is a Carmichael number with t_i = s for all i; this forces r to be odd.

*Proof.* (a) N is not a square, so e is odd, and e >= 3 as N is composite. p^e - 1 = (p - 1)(1 + p + ... + p^{e-1}) and the second factor is a sum of e odd numbers, so s = t_1 and u_1 | d. (b) By Lemma 1.3(b) the number of indices with t_i = s is odd, so it is 1. N - 1 = 2^s [2^{s+j} uv + u + 2^j v] with an odd bracket, which is therefore d, and gcd(d, u) = gcd(2^j v, u) = g = gcd(d, v). So D = 2^j (u/g)(v/g) = ac. The identity is 4ac(1 + aw)(1 + cw) + (c - a)^2 = (2acw + a + c)^2, checked by expansion. (c) Some e_i >= 2, so p_i divides D. (d) D = 1 iff all e_i = 1, all t_i = s and all u_i | d, i.e. iff N is squarefree and p_i - 1 = 2^s u_i divides 2^s d = N - 1 with t_i = s. Then the sum in Lemma 1.3(b) is r. ∎

**Corollary 3.3 (Phi4).** Let N = 1 (mod 4) be an odd composite non-square. Under uniform bases Phi4 accepts with probability 2^{7(1-r)} / D^4 (or 0). If 8N+1 is not a perfect square this is at most 2^-14 = 4^-7, with equality if and only if N is a Carmichael number with three prime factors and t_1 = t_2 = t_3 = s (in the SPEC branch N = 5 mod 8: all three primes are 5 mod 8). By number of prime factors:

| r | condition | (A, B) at most | acceptance at most |
|---|---|---|---|
| 1 | N = p^e, p = 1 (mod 4) | (1/25, 1/25) | 5^-8 = 2.56·10^-6 |
| 2 | squarefree, 8N+1 not a square, so D >= 4 | (1/8, 1/16) | 2^-15 = 3.05·10^-5 |
| 2 | not squarefree, so D >= 5 | (1/10, 1/20) | 1.25·10^-5 |
| 3 | D >= 1 | (1/4, 1/16) | 2^-14 = 6.10·10^-5 |
| >= 4 | | (1/8, 1/64) | 2^-21 |

Without the 8N+1 screen the supremum is 2^-11 = 4.88·10^-4, attained exactly by N = p(2p-1) with p = 1 (mod 4) and both factors prime.

**Corollary 3.4 (Phi8).** Let N = 1 (mod 8) be an odd composite non-square. Under uniform bases Phi8 accepts with probability 2^{7(1-r)} / D^3 (or 0). If neither 8N+1 nor 16N+9 is a perfect square this is at most 2^-14 = 4^-7 = 6.1035·10^-5, with equality if and only if N is a Carmichael number with three prime factors and t_1 = t_2 = t_3 = s. By number of prime factors:

| r | condition | (A, C) at most | acceptance at most |
|---|---|---|---|
| 1 | N = p^e, p = 1 (mod 8), so p >= 17 | (1/289, 1/289) | 17^-6 = 4.1·10^-8 |
| 2 | squarefree, both screens passed, so D >= 6 | (1/12, 1/48) | 1/27648 = 3.62·10^-5 |
| 2 | not squarefree, so D >= 17 | (1/34, 1/136) | 1.6·10^-6 |
| 3 | D >= 1 | (1/4, 1/64) | 2^-14 = 6.10·10^-5 |
| >= 4 | | (1/8, 1/512) | 2^-21 |

Without the screens the supremum is 2^-10 (N = p(2p-1)); with the 8N+1 screen alone it is 2^-13 = 1.22·10^-4 (N = p(4p-3)), which is why the second screen is needed. In both families p = 1 (mod 8) and both factors are prime.

*Proof of both corollaries.* Insert Proposition 3.2 into Theorem 3.1(c). For r >= 4, A = 2^{1-r}/D <= 1/8. The rows for r = 1 and for non-squarefree N use only p_i = 1 (mod 2^s). The rows for r = 1, for squarefree r = 2 and for r = 3 are attained (125 and 4913; 85 and 1649; 29341 and 410041; see section 5); the rows for non-squarefree N and for r >= 4 are upper bounds only. ∎

## 4. The screens

**Proposition 4.1.** (a) If 8N+1 = y^2 then y is odd and N = k(k+1)/2 with k = (y-1)/2; N is composite if N > 3. (b) If 16N+9 = y^2 with y > 0 then y = +3 or -3 (mod 8) and N = j(4j+3) (for y = 8j+3) or N = j(4j-3) (for y = 8j-3); N is composite if N > 7. The hypothesis N = 1 (mod 8) is not needed for (b).

*Proof.* (a) y^2 - 1 = 4k(k+1). For k >= 3 one of k/2, (k+1)/2 is an integer at least 2 and the cofactor is at least 3. (b) y is odd and y^2 = 9 (mod 16), so y = +-3 (mod 8); (8j +- 3)^2 - 9 = 16 j (4j +- 3). Both factors exceed 1 once j >= 2; j = 1 gives N = 7 and N = 1. ∎

In the domain of the short-base procedures (N > 2^64) both implications are safe. The families of Proposition 3.2(b) are caught: N = p(2p-1) gives 8N+1 = (4p-1)^2 and N = p(4p-3) gives 16N+9 = (8p-3)^2.

**Proposition 4.2 (these are exactly the families that break the bounds).** Let N be an odd composite non-square.

(a) If N = 1 (mod 4): Phi4 accepts with probability greater than 2^-14 if and only if N = p(2p-1) with p and 2p-1 prime (then p = 1 mod 4 and the probability is 2^-11).

(b) If N = 1 (mod 8): Phi8 accepts with probability greater than 2^-14 if and only if N = p(2p-1) (probability 2^-10) or N = p(4p-3) (probability 2^-13), with both factors prime (then p = 1 mod 8).

In both cases "greater than 2^-14" is equivalent to "greater than 10^-4".

*Proof.* (b) 2^{7(1-r)} / D^3 > 2^-14 means D^3 < 2^{7(3-r)}. r >= 3: impossible. r = 1: D < 26, but D = p^{e-1} >= 17^2. r = 2: D^3 < 128, so D <= 5; a non-squarefree N has D >= 17, and a squarefree one has D even, so D is 2 or 4, which are the two families by Proposition 3.2(b). So the only values above 2^-14 are 2^-10 and 2^-13, and both exceed 10^-4 > 2^-14. (a) is the same with D^4 < 2^{7(3-r)}: r = 1 needs D <= 11 but D >= 25; r = 2 needs D <= 3, so D = 2 and the only value above 2^-14 is 2^-11. ∎

The screens remove more than these families (all triangular numbers; all j(4j+-3)), which is harmless because everything removed is composite. What each pre-screen is needed for:

| screen | S7 | Phi4 | Phi8 |
|---|---|---|---|
| trial division | not needed for the bound 1/4 per round | not needed | not needed |
| N not a square | vacuous (N = 3 mod 4) | needed: otherwise no base has Jacobi symbol -1; also makes J nonprincipal for the transfer | same |
| 8N+1 not a square | not needed (it removes the family p(2p-1), but three-prime Carmichael numbers keep the density 1/4) | needed (else 2^-11) | needed (else 2^-10) |
| 16N+9 not a square | not applied | not needed (the family p(4p-3) has 2^-15) | needed (else 2^-13 > 10^-4) |

## 5. Exhaustive computations

All code was written for this audit; the earlier audit scripts were not used or read.

### 5.1 Programs and cross-validation

| program | method | range |
|---|---|---|
| `brute.c` | Every unit a of Z/N individually: Jacobi symbol and the residues a^{2^j d}, tallied. Only shortcut: a^d and (a/N) are completely multiplicative in a, so they are computed by square-and-multiply for prime a and by one multiplication for composite a. No counting formula. | all odd composites below 500,000, plus seven selected N up to 3.7·10^7 |
| `naive_check.py` | Reference for `brute.c`: `pow` for every unit and every exponent, Jacobi symbol by Euler's criterion prime by prime. Also explicit set-level checks (cosets, subgroups). | N < 3,000 (lines); N < 5,000 and four more (sets) |
| `structsweep.c` | Counting from the group structure: (Z/N)^* = prod Z/n_i, solutions of linear congruences E k = c (mod n_i) with the parity of k tracked for the Jacobi symbol, all anchors enumerated. The closed formulas are not used for counting, only compared afterwards. | all odd composites below 10^9 |
| `phi_exact.py` | The same counting again in Python (`struct_stats`), and a CRT brute force (`crt_stats`): every unit modulo each prime power separately, combined by the Chinese remainder theorem only. | N < 20,000, and the family examples |
| `carm3.c`, `families.py`, `rough_carmichael.py` | Structured families (section 5.4). | |
| `simulate.py` | Monte Carlo run of Phi4, Phi8 and the strong test as worded in SPEC 2.4, wide bases; shares no code with the counting programs. | 11 cases, 400,000 trials each |

Agreement (logs in `anchor_audit/results/crosschecks.txt`):

- `naive_check.py` and `brute.c` give identical output for all 1,070 odd composites below 3,000.
- `brute.c` and `structsweep dump` give byte-identical output for all 82,016 odd composites below 200,000 (SHA-256 `14ebf637...`), for all 126,446 odd composites in [200,000, 500,000) (SHA-256 `02e44bc2...`), and for the seven selected N (1024651, 1152271, 1773289, 5481451, 10267951, 15247621, 36765901).
- `phi_exact.py` (both methods) agrees with `brute.c` on all 7,738 odd composites below 20,000.
- `simulate.py`: the simulated acceptance frequencies of Phi4 (on 2701, 85, 325, and 29341 with two rounds), Phi8 (on 18721, 31417, 1649, and 410041 with two rounds) and of the strong test (on 8911, 1024651, 451) agree with the exact values computed from the tallies (all within 2.0 standard deviations).
- In the sweep to 10^9 every one of the following held for all 449,152,466 odd composites, with zero failures: L equals Monier's formula; L · [G:H] <= phi with equality when N = 3 (mod 4); [G:H] >= 4 for N != 9; no unit with Jacobi symbol +1 has a^{(N-1)/2} = -1; the first-round count equals (phi/2) · 2^{1-r} / D (or 0 when some t_i < s); and at each of the 32,067,051 (N, k) levels examined (k = 2..min(s, 6)) the number of anchors is 2^{(k-1) r}, the later-round accepting set has the same size for every anchor, and that size equals (phi/2) · 2^{k(1-r)} / D. The sweep also counts 646 Carmichael numbers below 10^9, the known value.
- Explicit set computations (`results/coset_checks.txt`): for all 886 non-square composites N = 1 (mod 4) below 5,000 and for 18721, 29341, 31417, each of the 1,252 accepting sets (first round, and every anchor at every level k = 2..s) is a single coset of a subgroup and lies inside {J = -1}; for every odd composite N != 9 below 5,000 the strong liars lie in the subgroup H of index at least 4, and equal H when N = 3 (mod 4).

### 5.2 Brute force over all units, every odd composite below 500,000

208,462 odd composites; 16,300 (N, k) anchor levels. Maximum of the exact acceptance probability of the applicable procedure (`results/brute_summary_lt500000.txt`):

| procedure | screens applied | eligible N | maximum | decimal | first N | how many N |
|---|---|---:|---:|---:|---:|---:|
| S7 | square | 104194 | (1/4)^7 | 6.1035·10^-5 | 15 | 16 |
| S7 | square, 8N+1 | 103945 | (1/8)^7 | 4.7684·10^-7 | 451 | 14 |
| Phi4 | square | 52103 | 1/2048 | 4.8828·10^-4 | 2701 | 3 |
| Phi4 | square, 8N+1 | 51978 | 1/16384 | 6.1035·10^-5 | 29341 | 1 |
| Phi8 | square | 51812 | 1/1024 | 9.7656·10^-4 | 18721 | 2 |
| Phi8 | square, 8N+1 | 51689 | 1/8192 | 1.2207·10^-4 | 31417 | 6 |
| Phi8 | square, 8N+1, 16N+9 | 51601 | 1/16384 | 6.1035·10^-5 | 410041 | 1 |

Below 500,000 every composite with S7 density 1/4 is of the form p(2p-1) or is 8911 = 7·19·67, which happens to be triangular (8·8911 + 1 = 267^2). No trial division is applied in this table; with trial division up to 997 no composite below 1009^2 survives at all.

### 5.3 Counting from the group structure, every odd composite below 10^9

Merged output: `results/structsweep_lt1e9/` (`summary.txt`, `records.txt` with all 4,471 composites whose applicable procedure accepts with probability at least 10^-7 or which are Carmichael numbers, and `tables.md`).

Maximum over eligible N, by trial-division bound and screens (S7: liar density per round; Phi4, Phi8: full acceptance probability):

| procedure | trial division | screens | eligible N | maximum | first N | how many N |
|---|---|---|---:|---:|---:|---:|
| S7 | none | square | 224575958 | 1/4 per round | 15 | 200 |
| S7 | none | square, 8N+1 | 224564779 | 1/4 per round | 1024651 | 11 |
| S7 | up to 97 | square, 8N+1 | 34735327 | 1/4 per round | 64377991 | 7 |
| S7 | up to 997 | square, 8N+1 | 15333077 | 1/8 per round | 4150387 | 209 |
| Phi4 | none | square | 112287729 | 2^-11 | 2701 | 78 |
| Phi4 | none | square, 8N+1 | 112282139 | 2^-14 | 29341 | 9 |
| Phi4 | up to 97 | square, 8N+1 | 17367474 | 2^-14 | 133800661 | 6 |
| Phi4 | up to 997 | square, 8N+1 | 7666210 | 2^-15 | 4101637 | 111 |
| Phi8 | none | square | 112272969 | 2^-10 | 18721 | 77 |
| Phi8 | none | square, 8N+1 | 112267382 | 2^-13 | 31417 | 113 |
| Phi8 | none | square, 8N+1, 16N+9 | 112263431 | 2^-14 | 410041 | 5 |
| Phi8 | up to 97 | square, 8N+1, 16N+9 | 17364558 | 2^-14 | 620169409 | 2 |
| Phi8 | up to 997 | square, 8N+1, 16N+9 | 7664374 | 1/27648 | 2163001 | 196 |

With trial division up to 997 the bound 2^-14 is not reached below 10^9 only because a product of three primes above 997 exceeds 10^9; section 5.4 gives eligible composites that reach it.

Largest values after all screens, no trial division (each value is the exact rational; `r` is the number of prime factors of every N in the row):

| procedure | value | per-round data | r | count below 10^9 | first examples |
|---|---:|---|---:|---:|---|
| S7 | (1/4)^7 | L/phi = 1/4 | 3 | 11 | 1024651 = 19·199·271; 1152271 = 43·127·211; 5481451 = 31·151·1171 |
| S7 | (1/8)^7 | L/phi = 1/8 | 2 | 244 | 451 = 11·41; 1387 = 19·73; 2047 = 23·89 (all q = 4p - 3) |
| S7 | (1/9)^7 | L/phi = 1/9 | 1 | 1 | 27 |
| Phi4 | 1/16384 | A = 1/4, B = 1/16 | 3 | 9 | 29341 = 13·37·61; 15247621 = 61·181·1381; 36765901 = 37·613·1621 |
| Phi4 | 1/32768 | A = 1/8, B = 1/16 (D = 4) | 2 | 126 | 85 = 5·17; 3277 = 29·113; 14701 = 61·241 |
| Phi4 | 1/165888 | A = 1/12, B = 1/24 (D = 6) | 2 | 220 | 949 = 13·73; 2501 = 41·61; 7957 = 73·109 |
| Phi4 | 1/390625 | A = B = 1/25 | 1 | 1 | 125 = 5^3 |
| Phi8 | 1/16384 | A = 1/4, C = 1/64 | 3 | 5 | 410041 = 41·73·137; 188516329 = 89·617·3433; 532758241 = 97·673·8161 |
| Phi8 | 1/27648 | A = 1/12, C = 1/48 (D = 6) | 2 | 219 | 1649 = 17·97; 9881 = 41·241; 31609 = 73·433 |
| Phi8 | 1/65536 | A = 1/16, C = 1/64 (D = 8) | 2 | 46 | 42121 = 73·577; 74593 = 97·769; 906193 = 337·2689 |
| Phi8 | 1/128000 | A = 1/20, C = 1/80 (D = 10) | 2 | 192 | 697 = 17·41; 16441 = 41·401; 23377 = 97·241 |

Every N below 10^9 that attains the maximum after the screens is a Carmichael number with three prime factors:

| procedure | N | factorisation | s |
|---|---:|---|---:|
| S7 | 1024651 | 19·199·271 | 1 |
| S7 | 1152271 | 43·127·211 | 1 |
| S7 | 5481451 | 31·151·1171 | 1 |
| S7 | 10267951 | 67·331·463 | 1 |
| S7 | 64377991 | 163·487·811 | 1 |
| S7 | 139952671 | 131·571·1871 | 1 |
| S7 | 178482151 | 151·331·3571 | 1 |
| S7 | 395044651 | 199·859·2311 | 1 |
| S7 | 612816751 | 251·751·3251 | 1 |
| S7 | 652969351 | 271·811·2971 | 1 |
| S7 | 743404663 | 103·1123·6427 | 1 |
| Phi4 | 29341 | 13·37·61 | 2 |
| Phi4 | 15247621 | 61·181·1381 | 2 |
| Phi4 | 36765901 | 37·613·1621 | 2 |
| Phi4 | 133800661 | 109·541·2269 | 2 |
| Phi4 | 299736181 | 181·541·3061 | 2 |
| Phi4 | 579606301 | 109·541·9829 | 2 |
| Phi4 | 702683101 | 421·701·2381 | 2 |
| Phi4 | 739444021 | 277·1381·1933 | 2 |
| Phi4 | 775368901 | 373·1117·1861 | 2 |
| Phi8 | 410041 | 41·73·137 | 3 |
| Phi8 | 188516329 | 89·617·3433 | 3 |
| Phi8 | 532758241 | 97·673·8161 | 5 |
| Phi8 | 620169409 | 193·577·5569 | 6 |
| Phi8 | 625482001 | 241·1201·2161 | 4 |

What the screens remove among the composites with acceptance at least 10^-7: the 8N+1 screen removes 189 (S7), 84 (Phi4, largest 2^-11 at 2701 = 37·73) and 96 (Phi8, largest 2^-10 at 18721 = 97·193) composites; the 16N+9 screen removes 125 more in the Phi8 branch (largest 2^-13 at 31417 = 89·353).

Carmichael numbers below 10^9, by branch (acceptance of the applicable procedure after the screens):

| branch | r | count | rejected by a polygonal screen | largest acceptance among the rest |
|---|---:|---:|---:|---:|
| S7 | 3 | 15 | 4 | 4^-7 |
| Phi4 | 3 | 30 | 1 | 2^-14 |
| Phi4 | 4, 5, 6 | 59, 13, 2 | 1, 0, 0 | 0 |
| Phi8 | 3 | 127 | 14 | 2^-14 |
| Phi8 | 4, 5, 6 | 255, 133, 12 | 8, 2, 1 | 0 |

(For a Carmichael number t_i <= s for every i, so the first anchored round can pass only if all t_i = s, which needs r odd by Lemma 1.3(b); below 10^9 no Carmichael number with five prime factors has this property.)

### 5.4 Structured families beyond the sweeps

Output: `results/families.md`. Every listed example was evaluated by `struct_stats` and compared with the closed formulas; "crt" marks those also evaluated by the CRT brute force.

**Carmichael numbers with three prime factors, all above 997.** `carm3.c` lists all Carmichael numbers pqr whose smallest prime factor lies in [1009, 19997]: 15,220 numbers, the smallest 5781222721 = 1033·1549·3613 (`results/carm3_p1009_20000.txt.gz`). Of these:

| branch | count | rejected by a polygonal screen | eligible and attaining the bound 4^-7 |
|---|---:|---:|---:|
| S7 | 1314 | 145 | 1169 (all that survive) |
| Phi4 | 2300 | 120 | 587 |
| Phi8 | 11606 | 471 | 485 |

Smallest eligible composites attaining the bound, and examples above 2^64:

| branch | N | factorisation | s | acceptance | per-round data | checked by |
|---|---:|---|---:|---:|---|---|
| S7 | 13946829751 | 1531·2551·3571 | 1 | 4^-7 | L/phi = 1/4 | struct, crt |
| S7 | 16157879263 | 1667·2143·4523 | 1 | 4^-7 | L/phi = 1/4 | struct, crt |
| S7 | 18482222789491348291 | 18671·728131·1359493391 | 1 | 4^-7 | L/phi = 1/4 | struct |
| Phi4 | 23224518901 | 1901·3301·3701 | 2 | 2^-14 | A = 1/4, B = 1/16 | struct, crt |
| Phi4 | 72725349421 | 1693·5077·8461 | 2 | 2^-14 | A = 1/4, B = 1/16 | struct, crt |
| Phi4 | 18545653312514070157 | 7573·2127733·1150951573 | 2 | 2^-14 | A = 1/4, B = 1/16 | struct |
| Phi8 | 149992092361 | 1657·4969·18217 | 3 | 2^-14 | A = 1/4, C = 1/64 | struct, crt |
| Phi8 | 220448273401 | 1433·4297·35801 | 3 | 2^-14 | A = 1/4, C = 1/64 | struct, crt |
| Phi8 | 20174599212058811521 | 18049·703873·1588025473 | 7 | 2^-14 | A = 1/4, C = 1/64 | struct |

Because the list is complete for smallest prime factors up to 19997, the first row of each branch is the smallest composite without prime factor below 1009 that attains the bound for that procedure.

**The family N = (x+1)(3x+1)(5x+1).** Here N - 1 = x(9 + 23x + 15x^2). If 3 | x, x = 2 (mod 5) and the three factors are prime, each p_i - 1 divides N - 1, so N is a Carmichael number; and if x = 2^s · (odd), all three p_i - 1 and N - 1 have 2-adic valuation exactly s. So every member is extremal for its branch (s = 1: S7; s = 2: Phi4; s >= 3: Phi8). The first eligible member and the first member above 2^64 (x > 1.1·10^6) in several residue classes:

| branch | condition on x | x | N | bits | s | acceptance | checked by |
|---|---|---:|---:|---:|---:|---:|---|
| S7 | 42 (mod 60) | 1482 | 48874811311 | 36 | 1 | 4^-7 | struct, crt |
| S7 | 42 (mod 60) | 1106922 | 20344307803442527951 | 65 | 1 | 4^-7 | struct, crt |
| Phi4 | 12 (mod 120) | 1692 | 72725349421 | 37 | 2 | 2^-14 | struct, crt |
| Phi4 | 12 (mod 120) | 1104612 | 20217205827290597941 | 65 | 2 | 2^-14 | struct, crt |
| Phi8 | 72 (mod 240) | 8232 | 8369282635561 | 43 | 3 | 2^-14 | struct, crt |
| Phi8 | 72 (mod 240) | 1117032 | 20906854617133152361 | 65 | 3 | 2^-14 | struct, crt |
| Phi8 | 432 (mod 480) | 25872 | 259780773344401 | 48 | 4 | 2^-14 | struct, crt |
| Phi8 | 432 (mod 480) | 1137552 | 22080333032238059281 | 65 | 4 | 2^-14 | struct |
| Phi8 | 192 (mod 1920) | 13632 | 38003083824961 | 46 | 6 | 2^-14 | struct, crt |
| Phi8 | 192 (mod 1920) | 1142592 | 22375120289306368321 | 65 | 6 | 2^-14 | struct |

For the three 65-bit numbers marked "crt" (one per branch) the count was repeated by brute force over every residue modulo each of the three prime factors (up to 5.6·10^6), so the statement "the bound 4^-7 is attained inside the short-base domain" rests on two independent computations for each procedure. This note does not claim that infinitely many such numbers exist (for this family it would follow from Dickson's conjecture on simultaneous prime values of linear forms, which is open); the statement about the supremum does not need it.

**Products of two primes.** There is no N = pq with p - 1 | N - 1 and q - 1 | N - 1 (proof of Theorem 2.1(c)); the dangerous semiprimes are those with a(q - 1) = c(p - 1) for small coprime a, c (Proposition 3.2(b), Corollary 2.2(b)). First examples with both primes above 997, and one example with p > 2^32 (N > 2^64) which has the same exact value:

| family | square test | branch | example | acceptance | per-round data | rejected by a SPEC screen | example above 2^64 |
|---|---|---|---|---:|---|---|---|
| q = 2p - 1 | 8N+1 | S7 | 2741311 = 1171·2341 | (1/4)^7 | L/phi = 1/4 | yes | 4294967311·8589934621 |
| q = 2p - 1 | 8N+1 | Phi4 | 2284453 = 1069·2137 | 2^-11 | A = 1/4, B = 1/8 | yes | 4294969117·8589938233 |
| q = 2p - 1 | 8N+1 | Phi8 | 3363121 = 1297·2593 | 2^-10 | A = 1/4, C = 1/16 | yes | 4294969177·8589938353 |
| q = 4p - 3 | 16N+9 | S7 | 4150387 = 1019·4073 | (1/8)^7 | L/phi = 1/8 | no (not applied) | 4294968283·17179873129 |
| q = 4p - 3 | 16N+9 | Phi4 | 4101637 = 1013·4049 | 2^-15 | A = 1/8, B = 1/16 | no (not applied) | 4294968101·17179872401 |
| q = 4p - 3 | 16N+9 | Phi8 | 4265257 = 1033·4129 | 2^-13 | A = 1/8, C = 1/32 | yes | 4294967569·17179870273 |
| q = 6p - 5 | 24N+25 | S7 | 6471931 = 1039·6229 | (1/12)^7 | L/phi = 1/12 | no | 4294967867·25769807197 |
| q = 6p - 5 | 24N+25 | Phi4 | 6151949 = 1013·6073 | 1/165888 | A = 1/12, B = 1/24 | no | 4294967477·25769804857 |
| q = 6p - 5 | 24N+25 | Phi8 | 7214969 = 1097·6577 | 1/27648 | A = 1/12, C = 1/48 | no | 4294967513·25769805073 |
| 3q = 2p + 1 | 24N+1 | S7 | 1563151 = 1531·1021 | (1/12)^7 | L/phi = 1/12 | no | 4294967563·2863311709 |
| 3q = 2p + 1 | 24N+1 | Phi4 | 1600117 = 1549·1033 | 1/165888 | A = 1/12, B = 1/24 | no | 4294970749·2863313833 |
| 3q = 2p + 1 | 24N+1 | Phi8 | 2163001 = 1801·1201 | 1/27648 | A = 1/12, C = 1/48 | no | 4294968409·2863312273 |
| q = 8p - 7 | 32N+49 | S7 | 9444943 = 1087·8689 | (1/16)^7 | L/phi = 1/16 | no | 4294968187·34359745489 |
| q = 8p - 7 | 32N+49 | Phi4 | 8332381 = 1021·8161 | 2^-19 | A = 1/16, B = 1/32 | no | 4294967701·34359741601 |
| q = 8p - 7 | 32N+49 | Phi8 | 11530801 = 1201·9601 | 2^-16 | A = 1/16, C = 1/64 | no | 4294968697·34359749569 |
| q = 3p - 2 | 12N+4 | Phi4 | 3387781 = 1063·3187 | 0 | first round cannot pass | no | 4294968127·12884904379 |
| q = 3p - 2 | 12N+4 | Phi8 | 3076481 = 1013·3037 | 0 | first round cannot pass | no | 4294967497·12884902489 |

The last family is the one with strong-liar density 1/6 (both primes 3 mod 4, so N = 1 mod 4); the anchored procedures reject it in the first round. The table shows the second-largest values of each procedure after the screens: (1/8)^7 for S7, 2^-15 for Phi4 and 1/27648 for Phi8.

**Prime powers and non-squarefree numbers.** (`results/families.md`, section 4.)

| N | branch | acceptance | per-round data |
|---|---|---:|---|
| 27 = 3^3 | S7 | 9^-7 | L/phi = 1/9 |
| 125 = 5^3 | Phi4 | 25^-4 = 2.56·10^-6 | A = B = 1/25 |
| 4913 = 17^3 | Phi8 | 289^-3 = 4.1·10^-8 | A = C = 1/289 |
| 325 = 5^2·13 | Phi4 | 1/80000 (but 8N+1 = 51^2, rejected) | A = 1/10, B = 1/20 |
| 1009^3 | Phi8 | 9.5·10^-19 | A = C = 1009^-2 |
| 1013^3 | Phi4 | 9.0·10^-25 | A = B = 1013^-2 |
| 1019^3 | S7 | 7.7·10^-43 | L/phi = 1019^-2 |
| 1009^2·1129 | Phi8 | 9.9·10^-22 | A = 1/3983532, C = A/4 |
| 1013^2·1021 | Phi4 | 3.5·10^-32 | A = 1/43569130, B = A/2 |
| 1019^2·1031 | S7 | 6.3·10^-57 | L/phi = 1/106846226 |
| 1009^2, 1013^2 | Phi8 | rejected by the square screen; no unit has Jacobi symbol -1 | L/phi = 1/p |

125 and 4913 are the smallest prime powers in the two anchored branches. The value 25^-3 = 6.4·10^-5 of the Phi8 table in SPEC 2.5 would need a prime power 5^3 in the branch N = 1 (mod 8), but 5^e = 5 (mod 8) for odd e.

**General level k.** For nine N with s between 4 and 12 (among them 164737 = 257·641 with s = 7, 9450241 = 769·12289 with s = 8, 503369729 = 12289·40961 with s = 12, and three extremal Carmichael numbers) the later-round acceptance c_k/M was computed for k = 2, ..., min(s, 8) (k <= 4 for three prime factors) by both Python methods; in every case it is the same for all anchors and equals 2^{k(1-r)} / D (`results/families.md`, section 5).

Every prime factor quoted in this section and in section 7.1 was certified prime by trial division up to its square root (`trialdiv.c`, `results/prime_certification.txt`, 168 numbers), independently of the Miller-Rabin routines used in the searches.

## 6. Transfer to a non-uniform base law

Let mu be a probability measure on G and delta >= 0 such that |E_mu chi| <= delta for every nontrivial character chi of G (equivalently, every nonprincipal Dirichlet character modulo N, evaluated on units).

**Theorem 6.1 (cosets).** Let K be a subgroup of G of index h and gK a coset. Then |mu(gK) - 1/h| <= (1 - 1/h) delta. In particular mu(H) <= 1/h + (1 - 1/h) delta for a subgroup H of index h: claim (i) is true.

*Proof.* The characters of G that are trivial on K are the characters of G/K; there are h of them and they sum to h on K and to 0 on every other coset. Hence 1_{gK}(a) = (1/h) sum_{chi trivial on K} conj(chi(g)) chi(a). Integrating against mu, the principal character contributes 1/h and each of the other h - 1 terms has modulus at most delta/h. ∎

**Theorem 6.2 (cosets inside the half J = -1).** Let N be a non-square, delta < 1, and let E = gK be a coset of a subgroup K of index h such that E is contained in G^-. Let x = |E| / |G^-| = 2/h. Then

    mu(E | G^-) <= x + 2(1 - x) delta / (1 - E_mu J) <= f(x),   f(x) = x + 2(1 - x) delta / (1 - delta).

Claim (ii) is true.

*Proof.* For k in K, J(gk) = J(g) = -1, so J(k) = 1: J is one of the h characters trivial on K, and conj(J(g)) = -1. In the expansion of Theorem 6.1 the principal character and J contribute (1 - E_mu J)/h, and the remaining h - 2 characters contribute at most (h - 2) delta / h in total. So mu(E) <= (1 - E_mu J)/h + (1 - 2/h) delta. Since J takes the values +1, -1 on G, mu(G^-) = (1 - E_mu J)/2, which is at least (1 - delta)/2 > 0. Divide. ∎

**Proposition 6.3 (both bounds are best possible).** Let delta <= 1/3. (a) For a subgroup H of index h, the density (1 - delta + delta h 1_H)/|G| defines a probability measure with |E_mu chi| <= delta for all nontrivial chi and mu(H) = 1/h + (1 - 1/h) delta. (b) For E = gK inside G^- as in Theorem 6.2 with G^- not equal to E, the density (1 - delta + 2 delta J + delta h 1_E)/|G| defines a probability measure with max |E_mu chi| = delta, E_mu J = delta, and mu(E | G^-) = f(x).

*Proof.* (a) E_mu chi is delta for the nontrivial characters trivial on H and 0 for the others; mu(H) = (1 - delta + delta h)/h. (b) The density is non-negative (its minimum is (1 - 3 delta)/|G| on G^- minus E) and has total mass 1 because sum J = 0 and sum 1_E = |G|/h. E_mu J = 2 delta - delta = delta; E_mu chi = delta chi(g) for the other characters trivial on K; E_mu chi = 0 otherwise. mu(E) = (1 - 3 delta + delta h)/h and mu(G^-) = (1 - delta)/2, whose quotient is f(2/h). ∎

`transfer_check.py` confirms Theorems 6.1, 6.2 on 300 random laws for each of 13 moduli (with the full character table), for the subgroup H and for every accepting set of every anchor, and reproduces the extremal laws of Proposition 6.3 numerically (`results/transfer_check.txt`). So no better constants can be derived from the hypothesis "all character biases are at most delta" alone.

**Theorem 6.4 (the three procedures under a biased law).** Let mu_0 be the law of one drawn base (a prime, SPEC 2.3), pi_0 = mu_0(p divides N) < 1, and let mu be mu_0 conditioned on p not dividing N, regarded as a law on G. Assume |E_mu chi| <= delta <= 1/3 for all nontrivial chi. Draws are independent.

(a) S7 with m rounds accepts an odd composite N != 9 with probability ((1 - pi_0) mu(liars))^m <= (1/4 + (3/4) delta)^m.

(b) Let N be a non-square with N = 1 (mod 2^k). Phi(k, m), run as in SPEC 2.4 (draw until the Jacobi symbol is -1; a base dividing N ends the run with "composite"), accepts with probability at most f(A) f(C_k)^{m-1}, with A, C_k as in Theorem 3.1.

(c) Consequently: S7 <= (1/4 + (3/4) delta)^7; Phi4 <= max of f(A) f(B)^3 over the rows of Corollary 3.3; Phi8 <= max of f(A) f(C)^2 over the rows of Corollary 3.4. For delta = i/100000, 0 <= i <= 1000, the maxima are f(1/4) f(1/16)^3 and f(1/4) f(1/64)^2 (the rows r = 3; checked in `transfer_check.py`).

*Proof.* (a) A round is passed only if the base is a unit and a strong liar; liars lie in H with [G:H] >= 4 (Theorem 2.1), and 1/h + (1 - 1/h) delta is decreasing in h. Rounds are independent. (b) Each draw is, independently, a divisor of N (probability pi_0), discarded (J = +1) or retained (J = -1). mu_0(J = -1) = (1 - pi_0) mu(G^-) > 0, so retained bases keep coming unless a divisor is drawn first; the j-th retained base has law nu = mu(· | G^-) and the retained bases are independent. Acceptance requires m retained bases a_1, ..., a_m before any divisor, a_1 in E_1 and a_j in E(psi(a_1)) for j >= 2. Hence

    P(accept) <= sum_{a_1 in E_1} nu(a_1) · nu(E(psi(a_1)))^{m-1} <= nu(E_1) · max over anchors z_1 of nu(E(z_1))^{m-1}.

By Theorem 3.1, E_1 and every E(z_1) are single cosets contained in G^-, of uniform conditional mass A and C_k; Theorem 6.2 bounds their nu-mass by f(A) and f(C_k). The bound on nu(E(z_1)) is uniform in the anchor, which is what the middle step needs. (c) f is increasing for delta <= 1/3, so each row of Corollaries 3.3, 3.4 may be evaluated at its maximal pair. ∎

Remarks on the points raised in the task.

- *Single cosets.* First round: E_1 is a fibre of the endomorphism a -> a^{(N-1)/2}. Later rounds: for every anchor z_1 the target {z_1^i : i odd} is the coset z_1 <z_1^2> of a subgroup contained in the image of a -> a^{(N-1)/2^k}, so its preimage is one coset of Lambda(z_1). The subgroup Lambda(z_1) depends on the anchor when k >= 3 (for k = 3 the groups <z_1^2> = {1, i, -1, -i} are indexed by the 2^{r-1} pairs {i, -i} of square roots of -1), but its index does not, and Theorem 6.2 only uses the index. Verified set by set in section 5.1.
- *Independence.* The first base fixes the anchor; conditionally on it, the later bases are independent of it and of each other, and the same bound f(C_k) holds for every anchor. Nothing else is used. The schedules of SPEC 2.6 do not change the joint law of the bases, only the order of evaluation.
- *Conditioning on p not dividing N.* A base dividing N ends the run with the correct verdict, so P(accept) is the conditional acceptance probability times a factor at most 1. The same holds for Phi4 and Phi8 with the factor (mu_0(J = -1) / (mu_0(J = -1) + pi_0))^m.
- *Wide bases.* For a uniform on [2, N-2] and N = 1 (mod 4), J(1) = J(-1) = 1, so a retained base is exactly uniform on G^- and Theorem 3.1 applies with delta = 0. The acceptance probability of the procedure itself is rho^m · A · C_k^{m-1} with rho = M/(M + Z), M = phi/2, Z = N - 1 - phi the number of non-units: slightly below the value of Theorem 3.1, because a base sharing a factor with N ends the run. `simulate.py` runs the procedures as worded in SPEC 2.4 on eleven small cases (400,000 trials each) and agrees with these exact values (`results/simulate.txt`; largest deviation 2.0 standard deviations).

Numerical values (exact rational arithmetic, `results/transfer_check.txt`):

| bound | delta = 0 | delta = 4·10^-4 | delta = 0.000807 | delta = 0.005 |
|---|---:|---:|---:|---:|
| S7, (1/4 + delta)^7 (SPEC) | 6.1035·10^-5 | 6.1722·10^-5 | 6.2428·10^-5 | 7.0110·10^-5 |
| S7, (1/4 + (3/4) delta)^7 | 6.1035·10^-5 | 6.1550·10^-5 | 6.2077·10^-5 | 6.7740·10^-5 |
| Phi4, f(1/4) f(1/16)^3 | 6.1035·10^-5 | 6.3412·10^-5 | 6.5898·10^-5 | 9.5814·10^-5 |
| Phi8, f(1/4) f(1/64)^2 (r >= 3) | 6.1035·10^-5 | 6.7507·10^-5 | 7.4449·10^-5 | 1.6770·10^-4 |
| Phi8, f(1/12) f(1/48)^2 (r = 2, true class) | 3.6169·10^-5 | 3.9284·10^-5 | 4.2613·10^-5 | 8.7077·10^-5 |
| Phi8, f(1/25)^3 (class that cannot occur) | 6.4000·10^-5 | 6.7759·10^-5 | 7.1736·10^-5 | 1.2238·10^-4 |
| Phi8, f(1/10) f(1/40)^2 (class that cannot occur) | 6.2500·10^-5 | 6.6941·10^-5 | 7.1649·10^-5 | 1.3205·10^-4 |

At delta = 4·10^-4 the maximum over the SPEC's three pairs is 6.7759·10^-5, coming from the pair (1/25, 1/25); with the true classes it is 6.7507·10^-5. Both are below 7·10^-5, so the sentence "all three are below 7·10^-5 if delta <= 4·10^-4" of SPEC 2.5 is correct.

## 7. Limits

### 7.1 N = 3 (mod 4): seven rounds cannot be reduced

By Corollary 2.2 the strong-liar density is exactly 1/4 for every Carmichael number with three prime factors in this class. The Carmichael numbers below 10^9 all of whose prime factors are 3 (mod 4) (from the sweep; the first three and 1773289 were also confirmed by brute force over all units):

| N | factorisation | r | N mod 4 | liars L | phi | L/phi | 8N+1 square |
|---:|---|---:|---:|---:|---:|---:|---|
| 8911 | 7·19·67 | 3 | 3 | 1782 | 7128 | 1/4 | yes: 267^2, rejected by screen 3 |
| 1024651 | 19·199·271 | 3 | 3 | 240570 | 962280 | 1/4 | no |
| 1152271 | 43·127·211 | 3 | 3 | 277830 | 1111320 | 1/4 | no |
| 1773289 | 7·19·67·199 | 4 | 1 | 176418 | 1411344 | 1/8 | no |
| 5481451 | 31·151·1171 | 3 | 3 | 1316250 | 5265000 | 1/4 | no |
| 8830801 | 7·19·67·991 | 4 | 1 | 882090 | 7056720 | 1/8 | no |
| 9585541 | 7·31·163·271 | 4 | 1 | 984150 | 7873200 | 1/8 | no |
| 10267951 | 67·331·463 | 3 | 3 | 2515590 | 10062360 | 1/4 | no |
| 14913991 | 43·127·2731 | 3 | 3 | 3611790 | 14447160 | 1/4 | yes |
| 15888313 | 7·19·67·1783 | 4 | 1 | 1587762 | 12702096 | 1/8 | no |

The full list (35 numbers: 15 with three prime factors, all of density 1/4 and N = 3 mod 4, four of them triangular; 20 with four prime factors, density 1/8, N = 1 mod 4 and therefore handled by Phi4 or Phi8, which reject them in the first round because t_i = 1 < s) is in `results/structsweep_lt1e9/tables.md`. The smallest such number that survives the pre-screens of SPEC 2.2 apart from trial division is 1024651; the smallest that also survives trial division up to 997 is 13946829751 = 1531·2551·3571; an example in the short-base domain is N_0 = 18482222789491348291 = 18671·728131·1359493391 > 2^64.

**Proposition 7.1.** Let N = 3 (mod 4) be a Carmichael number with three prime factors and consider m independent rounds of the strong test.

(a) Bases uniform on G: acceptance probability exactly 4^-m.

(b) Bases uniform on [2, N-2]: exactly ((phi/4 - 2)/(N - 3))^m.

(c) Bases from a law as in Theorem 6.4: at least ((1 - pi_0)(1/4 - (3/4) delta))^m and at most (1/4 + (3/4) delta)^m.

Since 4^-6 = 2.44·10^-4 > 10^-4 > 4^-7, seven rounds are necessary and sufficient for the target 10^-4 in all three models (in (c) for delta = 4·10^-4 and negligible pi_0: (0.2497)^6 = 2.42·10^-4).

*Proof.* The liars are the subgroup H of index 4 (Corollary 2.2); (c) is Theorem 6.1 with h = 4. ∎

The statement is about tests built from independent strong tests to integer bases. Two remarks on what else could be tried inside the same family.

- *Jacobi symbols and anchoring carry nothing for N = 3 (mod 4).* For a in H, a^{(N-1)/2} = J(a), exactly as for a prime: if a^{(N-1)/2} = -1 then J(a) = -1 by the proof of Theorem 3.1(a), which does not use k >= 2; if a^{(N-1)/2} = 1 then, (N-1)/2 being odd and every n_i even, every local exponent k_i is even and J(a) = 1. And the values +1, -1 of different bases cannot be compared, because for a prime both occur.
- *Roots of unity of odd order.* If an odd prime q divides N - 1 one can also inspect a^{(N-1)/(2 q^w)}. For a Carmichael number this gives information only if q divides some p_i - 1: if q divides no p_i - 1 then p_i - 1 divides (N-1)/q^w for every q^w | N - 1, hence a^{(N-1)/q^w} = 1 and a^{(N-1)/(2 q^w)} = a^{(N-1)/2} for every unit a. For N = 8911 = 7·19·67 (N - 1 = 2·3^4·5·11): q = 5 divides no p_i - 1 and shows nothing; q = 3 divides every p_i - 1, but v3(p_i - 1) <= 2 < 4 = v3(N - 1), so the exponent (N-1)/(2·3) still gives a^{(N-1)/2} for every unit; q = 11 divides 67 - 1, and a^{(N-1)/22} takes 22 values on the liars (`limit_check.py`, part (d)). An eligible input for which no odd prime below 1000 shows anything (`rough_carmichael.py`, `results/rough_carmichael.txt`): N_1 = 3035587040062730345446023790720233628588045268459 = 14309780967673979 · 14479966667983283 · 14650152368292587 (162 bits) is a Carmichael number with all prime factors 3 (mod 4), strong-liar density exactly 1/4, 8N+1 not a square, and no odd prime below 1000 divides any (p_i - 1)/2. For N_1, a^{(N-1)/q^w} = 1 and a^{(N-1)/(2 q^w)} = a^{(N-1)/2} for every unit a and every odd prime power q^w | N - 1 with q < 1000 (the only such prime is 7). So a test that also examines roots of unity of odd prime order below 1000 sees, for each of the phi/4 liars, only values that a prime modulus can produce as well. This is a statement about that family of checks, not a lower bound for all conceivable tests.

### 7.2 Anchoring at level k

Theorem 3.1 and Proposition 3.2 give for the m-round test at level k (N = 1 mod 2^k, any 2 <= k <= s) the exact acceptance probability 2^{(1-r)(1+k(m-1))} / D^m under uniform bases. Its classes are

- r >= 3: at most 2^{-2(1+k(m-1))}, attained for three-prime Carmichael numbers with all t_i = s;
- r = 2 squarefree: 2^{-(1+k(m-1))} / D^m with D = ac even; excluding D < D_0 costs one square test per pair (a, c) with ac < D_0: 4acN + (c-a)^2 a square with root = a + c (mod 2ac) proves N composite. The pairs are (1,2): 8N+1; (1,4): 16N+9; (1,6): 24N+25 and (3,2): 24N+1; (1,8): 32N+49; (1,10): 40N+81 and (5,2): 40N+9; and so on;
- r = 2 not squarefree, r = 1: negligible (D >= 2^k + 1, D >= (2^k + 1)^2).

One round is never enough (A = 1/4 occurs). Least number of rounds for a worst-case bound of 10^-4 (`limit_check.py`, part (c)):

| k | N = 1 mod | uniform bases: rounds | values of D to screen | bound | delta = 4·10^-4: rounds | values of D to screen | bound |
|---:|---:|---:|---|---:|---:|---|---:|
| 2 | 4 | 4 | 2 | 6.10·10^-5 | 4 | 2 | 6.34·10^-5 |
| 3 | 8 | 3 | 2, 4 | 6.10·10^-5 | 3 | 2, 4 | 6.75·10^-5 |
| 4 | 16 | 3 | 2 | 3.05·10^-5 | 3 | 2 | 3.39·10^-5 |
| 5 | 32 | 3 | none | 6.10·10^-5 | 3 | none | 6.75·10^-5 |
| 6 | 64 | 2 | 2, 4, 6, 8 | 7.81·10^-5 | 3 | none | 1.86·10^-5 |
| 7 | 128 | 2 | 2, 4, 6 | 6.10·10^-5 | 3 | none | 5.54·10^-6 |
| 8 | 256 | 2 | 2, 4 | 5.43·10^-5 | 3 | none | 1.90·10^-6 |
| 9 | 512 | 2 | 2 | 6.10·10^-5 | 3 | none | 7.9·10^-7 |
| 10 | 1024 | 2 | 2 | 3.05·10^-5 | 3 | none | 4.2·10^-7 |
| >= 11 | 2048 | 2 | none | <= 6.10·10^-5 | 3 | none | <= 2.7·10^-7 |

So with wide (uniform) bases two rounds suffice once N = 1 (mod 64), at the price of up to five square tests; for N = 1 (mod 16) three rounds at level 4 need only the 8N+1 screen and have bound 2^-15, and for N = 1 (mod 32) three rounds at level 5 need no polygonal screen at all.

With short bases two rounds cannot be certified by the transfer argument for any k: f(C) >= 2 delta/(1 - delta), so the bound is at least f(1/4) · 2 delta/(1 - delta) = 2.0·10^-4 at delta = 4·10^-4. Two rounds would need delta below 2.0·10^-4 at best (the limit of large k; below 7.8·10^-5 for k = 6), or a wide base in the second round (then the bound is f(A) · C_k, which is at most 7.9·10^-5 for k = 6 after the screens of the table). These are consequences of the theorems above, not recommendations; the later rounds at level k compare against 2^{k-1} residues.

Levels k <= 6 of the formula were checked in the sweep to 10^9 (32,067,051 levels) and levels up to 10 in the brute force below 500,000.

### 7.3 Is the exponent lower bound of `limit.md` correct?

Yes, as stated, in the model it states. Checked line by line:

1. *Full-width form.* For a prime p = 1 (mod 4), g = gcd(t, p-1), h = (p-1)/g: the fibres of x -> x^t have g elements, so if all (p-1)/2 non-residues must land in a set of at most m values then (p-1)/2 <= mg, h <= 2m, and t >= g >= (p-1)/(2m). Correct. (All non-residues lie in [2, p-2] because p = 1 mod 4, so "uniform full-width bases" does hit all of them.)
2. *Short-base form.* mu(coset of index h) <= 1/h + (1 - 1/h) delta is Theorem 6.1; with mu(J = -1) >= (1 - delta)/2 this gives (1 - delta)/2 <= m(1/h + delta). The numbers 0.401614 and 0.4995965 are right; the inequality fails exactly for h >= 5 when m = 2, so h <= 4 and t >= (p-1)/4. The criterion delta < 1/(2m+1)^2 is right and holds for m <= 17 at delta = 0.000807, as stated (for delta = 4·10^-4: m <= 24).
3. *More output values.* The image of the non-residues is a coset of a group of order H = h/gcd(2, h) (checked exhaustively for all primes p = 1 mod 4 below 400 and all 13,792 exponents 1 <= t <= 2(p-1)). The Fourier coefficients of the conditioned law are bounded by eta = 2 delta/(1 - delta), the Parseval and Cauchy-Schwarz steps are right, and (H - m)/(m(H - 1)) >= 1/m^2 for H >= m + 1 is right. So m eta < 1 implies H <= m, hence h <= 2m and t >= (p-1)/(2m); m <= 619 at delta = 0.000807 as stated (m <= 1249 at delta = 4·10^-4).
4. *Circuit depth.* The formal exponent after d layers is at most 2^d in absolute value; correct.

Three clarifications, none of which changes a conclusion:

- The first paragraph's counting inequality (p-1)/2 <= mg is necessary but not sufficient: the exact condition is H <= m, which the note derives two paragraphs later. Example: p = 13, t = 4 has h = 3 <= 4 but the non-residues take three values, so m = 2 is impossible.
- The note restricts to positive exponents, while its circuit model allows division, i.e. negative formal exponents. The argument covers them: for any non-zero integer t, |t| >= gcd(|t|, p-1) >= (p-1)/(2m).
- The bound concerns tests that raise the base to one fixed power and compare the result with at most m values fixed beforehand. It is used in SPEC section 1 for the sentence "the theorem does not reduce the roughly log2(N) sequential modular squarings of one witness"; in that model the sentence is justified, and the short-base form needs the delta lemma for prime moduli.

The sections of `limit.md` after "From exponent size to a dependency bound" (CRT representations, elliptic curves, prime counting, reciprocity) were not audited.

## 8. Discrepancies with the audited notes and with SPEC.md

None of the following invalidates a claimed bound.

1. **`phi8/README.md` and SPEC 2.5, Phi8 class table.** The rows (A, C) <= (1/25, 1/25) for prime powers and (1/10, 1/40) for two prime factors are valid inequalities but describe composites that do not exist in the branch N = 1 (mod 8): every prime factor is 1 (mod 8) when the first round can pass, so prime powers have A = C <= 1/289, non-squarefree N with two prime factors have D >= 17, and squarefree semiprimes have D >= 6, i.e. (A, C) <= (1/12, 1/48) (the README derives D >= 6 and then weakens it to 1/10). Consequences: the uniform-base bound "0.000064" should read 4^-7 = 0.0000610352, and it is attained; in SPEC 2.5 the maximum at delta = 4·10^-4 is 6.7507·10^-5 (from (1/4, 1/64)) instead of 6.7759·10^-5 (from (1/25, 1/25)). The README's headline short-base number 0.000074449 is unaffected, because at delta = 0.000807 the row (1/4, 1/64) is already the largest.
2. **SPEC 2.5, S7.** (1/4 + delta)^7 is valid; the proof gives (1/4 + (3/4) delta)^7. `character_bound.md` has the correct per-round expression 1/h + (1 - 1/h) delta.
3. **SPEC 2.2, item 1.** "The proofs need the bound to be at least 97": none of the counting proofs needs any trial division (finding 5). If the remark refers to the delta lemma it should say so; that lemma is outside this audit.
4. **SPEC 2.2, item 4.** The implication "16N+9 a square implies N = j(4j+3) or j(4j-3)" does not need N = 1 (mod 8); restricting the screen to that branch is a design choice (Phi4 and S7 do not need it), not a mathematical condition.
5. **`anchor.md`.** All statements checked are correct: the exact probability A B^3, A = 2^{1-r}/D, B = A 2^{1-r}, the worst cases, attainment at 29341 (confirmed by brute force), the transfer formula and the numbers 0.000095814 and 0.000065898. Minor: "D >= 5 because 2 and 3 were screened" needs no screening (t_i >= s >= 2 forces p_i >= 5).
6. **`character_bound.md`, section 2.** Correct. Minor gap: for two prime factors the note excludes index 2 but does not say why index 3 is impossible (the index is 2^{r-1} times an integer, hence even). The number 0.251^7 < 0.000063 is right (6.2765·10^-5).
7. **`limit.md`.** Correct as stated; see the three clarifications in section 7.3.
8. **SPEC section 1,** "For N = 3 (mod 4), Carmichael-type composites reach liar density 1/4 ... so 7 rounds stay necessary": correct (Proposition 7.1). Worth knowing: the smallest such number, 8911, is itself rejected by the 8N+1 screen, so tests of an implementation should use 1024651 or the eligible examples of section 5.4.
9. **Evidence item 5.4 of SPEC** ("exhaustive: exact acceptance probabilities ... compared with section 2.5") is covered by section 5 of this note for uniform bases. It cannot be covered below 10^6 for inputs that pass trial division up to 997, because there are none; the eligible extremal examples are in section 5.4.

## 9. External statements quoted

Nothing in sections 1 to 7 depends on an external theorem beyond the cyclicity of (Z/p^e)^* and the orthogonality of characters of a finite abelian group. For comparison with the literature:

- E. Bach and A. Shallue, "Counting composites with two strong liars", arXiv:1308.0880 (2013), https://arxiv.org/abs/1308.0880. Proposition 2.1 there, attributed to Monier, reads: with n' the odd part of n - 1, r the number of distinct prime divisors of n and v = min over p | n of ord_2(p - 1), |S(n)| = (1 + (2^{rv} - 1)/(2^r - 1)) prod_{p | n} gcd(n', p'). It is followed by "It quickly follows that |S(n)| <= phi(n)/4 when n > 9 is odd and composite", and after Theorem 2.2 by the statement that the n with |S(n)| = phi(n)/4 are exactly the numbers (m+1)(2m+1) with m+1, 2m+1 prime and 2 exactly dividing m, and the Carmichael numbers with three prime factors that are all 3 modulo 4. Checked against the arXiv text (HTML rendering) on 27 Nov 2026; the wording of the last statement is paraphrased. These agree with Theorem 2.1(a), (c) and Corollary 2.2(a) above. The journal version (Math. Comp. 84 (2015)) was not consulted.
- L. Monier, "Evaluation and comparison of two efficient probabilistic primality testing algorithms", Theoret. Comput. Sci. 12 (1980) 97-108, doi:10.1016/0304-3975(80)90007-9, and M. O. Rabin, "Probabilistic algorithm for testing primality", J. Number Theory 12 (1980) 128-138, doi:10.1016/0022-314X(80)90084-0: the original sources of the formula and of the bound 1/4. UNVERIFIED: neither paper was consulted; the statements are taken from the secondary source above and re-proved here.
- Korselt's criterion (N is a Carmichael number iff N is squarefree and p - 1 | N - 1 for every prime p | N) is used only as the definition of "Carmichael number". UNVERIFIED against a source; no proof here depends on it.

Web access was available; it was used only to read the Bach-Shallue preprint. The prior-work statements of the audited notes (Davenport, Narayanan, and others) were not checked.

## 10. Files and reproduction

In `notes/anchor_audit/`:

| file | content |
|---|---|
| `brute.c`, `run_brute.sh` | brute force over all units; driver for at most 4 processes |
| `naive_check.py` | naive reference and coset checks |
| `structsweep.c`, `postprocess.py` | group-structure sweep and its tables |
| `phi_exact.py` | Python counting, CRT brute force, closed formulas |
| `carm3.c`, `families.py`, `rough_carmichael.py` | structured families |
| `transfer_check.py` | transfer inequalities and extremal laws |
| `simulate.py` | Monte Carlo run of the procedures as worded in SPEC 2.4 |
| `limit_check.py`, `brute_summary.py` | constants of section 7, rounds table, maxima from the brute-force tallies |
| `trialdiv.c` | primality certificates by trial division for the prime factors quoted |
| `results/` | raw outputs (see `README.md` there for the line formats) |

Build: `cc -O2 -o brute brute.c`, `cc -O2 -o structsweep structsweep.c -lm`, `cc -O2 -o carm3 carm3.c`, `cc -O2 -o trialdiv trialdiv.c`. Python 3.11 with numpy (only `transfer_check.py` needs numpy).

What was cut short, on a machine with load average 140 to 200:

- Brute force over all units stops at 500,000 (the task asked for at least 200,000). Extending it to 10^6 would have cost about 40 more CPU-minutes and was not done; seven individual N up to 3.7·10^7 were added instead.
- The group-structure sweep stops at 10^9 (the task asked for at least 10^7). Anchor levels above k = 6 are not examined in the sweep (none was skipped for size).
- The CRT brute force is run only when every prime factor is below 300,000 (below 6·10^6 for three examples above 2^64).
- The three-prime Carmichael search is complete only for smallest prime factors in [1009, 19997].
- All computations used at most 4 processes at a time, apart from short periods in which one or two single-threaded Python jobs overlapped with the four brute-force processes. No process of another user or job was touched.
