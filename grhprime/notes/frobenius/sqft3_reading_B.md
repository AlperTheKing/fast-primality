# SQFT and SQFT3: reading B

Second reader, 27 Nov 2026 (resumed run). Companion file: `sqft3_B_check.py` in this directory.

## 0. Status: what was read

1. **The ePrint paper itself (IACR ePrint 2005/462) was NOT read.** Its PDF address returns HTTP 403 with a Cloudflare "Verify you are human" check, which I am not allowed to pass. Also, the browser pane cannot display PDF files at all: any PDF it reaches (tested today on an arXiv PDF) turns into a file download. So even a cleared check would not give a rendering here. The abstract and metadata on the record page were read again. Details are in section 1.
2. **What WAS read from rendered pages:** the German patent application **DE 10 2004 044 453 A1**, "Probabilistischer Primzahltest und probabilistische Primzahlermittlung". Inventor Martin Seysen, applicant Giesecke & Devrient. Filed 14 Sep 2004, published 30 Mar 2006, now withdrawn. I read it at https://patents.google.com/patent/DE102004044453A1/de, the full description and claims, and all 45 formula and pseudocode images, each viewed at native resolution in the browser pane. The superscripts and subscripts of the running text were read from the page's own HTML markup.
   - The patent defines the same procedures under the same names as the paper: **MR2, SQFT_RND, SQFT, SQFT3_RND, SQFT3**.
   - It states the same constants that the survey reports for the paper: worst-case error 2^(-12t) for SQFT and 2^4 * 24^(-4t) for SQFT3; trial division by primes below 20 and 200; running time (2t+1) log2 n (1 + o(1)) multiplications in Z_n; and the average-case figure 2^(-134) for 500 bits and t = 2, which also appears in the ePrint abstract.
   - It contains **pseudocode, but no proofs** and no numbered lemmas.
3. **Everything in section 3 is the patent's algorithm, restated in my notation.** It is labelled [PATENT]. It is not a transcription of the paper. The paper is 15 months later than the patent and may differ in details. Section 9 lists what only the paper can confirm.
4. The worst-case analysis (section 6) is my own mathematics, labelled [DERIVED]. It was checked numerically, labelled [CHECKED] (section 7).

**This file replaces the earlier version of `sqft3_reading_B.md`.** That version was a reconstruction made without any source. Its SQFT3 differs from the patent's SQFT3 (section 8), so its SQFT3 section must not be used.

Labels:

| Label | Meaning |
|---|---|
| [PATENT] | read today in the rendered pages and formula images of DE 10 2004 044 453 A1 |
| [PAGE] | read today on the ePrint record page https://eprint.iacr.org/2005/462 (abstract, metadata) |
| [SURVEY] | taken from `notes/literature.md` (another agent's text extraction of the paper's PostScript file); not checked by me |
| [DERIVED] | my own mathematics, proved or sketched here |
| [CHECKED] | confirmed by `sqft3_B_check.py`, results in section 7 |
| UNVERIFIED | recollection or inference that I could not check |

## 1. Access log (today, resumed run)

- **The PDF.** https://eprint.iacr.org/2005/462.pdf, opened with `preview_start`, returned HTTP 403: "Performing security verification", then a "Verify you are human" checkbox. I did not touch it.
- **The record page.** https://eprint.iacr.org/2005/462 loads normally. Its paper links are `/2005/462.pdf` (the same challenge) and `/2005/462.ps`. I did not open the PostScript file, because the pane can only download it.
- **PDF display test.** Navigating the pane to https://arxiv.org/pdf/1903.06823 (Grantham's paper, relevant to this project) produced a file download. The earlier run and the literature survey saw the same behaviour, so the pane cannot render any PDF.
- **Semantic Scholar.** The search page rendered empty in the pane, and the API answered HTTP 429. Not pursued.
- **The patent.** A web search for a patent by the author found two:
  - EP 1 564 649 A2 (same inventor). It is about staged error budgets in prime search, not about SQFT. I read its rendered text; nothing used from it.
  - **DE 10 2004 044 453 A1**, read in full as described in section 0.
- **How the images were read.** The pane was hidden, so clicks were impossible. I used JavaScript in the pane only to list the image addresses, to show each image at native size and scroll it, and to re-request the patent page's own HTML (same origin) to read the sup and sub markup. Nothing was sent anywhere else.
- **Earlier run, still valid.** The PDF viewer tool got 403 for the ePrint PDF. A navigation to the Wayback Machine and an in-memory read of the PostScript file were refused by the session's permission system. Wikipedia's "Frobenius pseudoprime" quotes 1/4096^t for SQFT and 16/336442^t for SQFT3. The patent has 2^4 * 24^(-4t) = 16/331776^t, so Wikipedia's 336442 is most likely a typo.

## 2. Notation

- n is the odd integer under test. For a unit c modulo n, R(n, c) = Z[x]/(n, x^2 - c). An element is a + b x with 0 <= a, b < n.
  - The patent writes elements as A x + B. I write the constant term first.
- Conjugation: conj(a + b x) = a - b x. It is a ring automorphism. The patent's OCR'd definition line is garbled ("z = ax - b"); the pseudocode images show an overline, and only x -> -x is an automorphism. See U2.
- Norm: N(a + b x) = a^2 - c b^2. Jacobi symbol: (k/n).
- Cyclotomic polynomials: Phi_3(w) = w^2 + w + 1 and Phi_8(w) = w^4 + 1.
- v_p(m) is the exponent of the prime p in m.

[DERIVED] Facts for a prime n with (c/n) = -1, used throughout:
- R(n, c) is the field with n^2 elements.
- For every z: z^n = conj(z), z^(n+1) = N(z), and z^((n^2-1)/2) = (N(z)/n) for z != 0.

## 3. The algorithms [PATENT]

### 3.1 MR2 (start-up; one exponentiation in Z_n)

Input: odd n. Output: "n is composite", or a pair (c, eps) with (c/n) = -1 and eps in R(n, c) with eps^4 = -1. The patent calls it a Miller-Rabin test with base 2 or a small non-residue.

| n mod 8 | exponentiation | composite if | c | eps |
|---|---|---|---|---|
| 3 or 7 | alpha = 2^((n-3)/4) mod n | 2 alpha^2 is neither +1 nor -1 mod n | -1 | alpha + alpha x |
| 5 | alpha = 2^((n-1)/4) mod n | alpha^2 != -1 mod n | 2 | (1/2 + alpha/2) x, halves taken mod n |
| 1 | first: if n is a perfect square, composite. Then pick a **small random c with (c/n) = -1** and compute alpha = c^((n-1)/8) mod n | alpha^4 != -1 mod n | that c | alpha (lies in Z_n) |

- The patent explains the base: 2 when n != 1 (mod 8), and c when n = 1 (mod 8).
- It says eps is a primitive 8th root of unity in R(n, c). For n = 1 (mod 8) this follows from eps^4 = -1. For the other cases, it says to check with the representation (+-1 +- sqrt(-1))/sqrt(2).

[DERIVED] Notes for implementers:

- **eps^4 = -1 holds in every accepted case.**
  - n = 3 (mod 4): eps^2 = 2 alpha^2 x = s x with s = +-1, so eps^4 = s^2 x^2 = -1.
  - n = 5 (mod 8): eps^2 = 2 (1 + alpha)^2 / 4 = alpha, because alpha^2 = -1. So eps^4 = alpha^2 = -1.
- **The check for n = 3 (mod 4) accepts both signs**, i.e. 2^((n-1)/2) = +-1. It does not demand the Euler sign (2/n).
  - Suppose the sign is wrong (2^((n-1)/2) = -(2/n)). Then eps^n = -conj(eps), and no element of {+-eps, +-eps^3} satisfies e^n = conj(e). So no round can ever accept.
  - Hence demanding the exact sign rejects earlier without changing the final verdict, and either choice is safe.
- **"Small random c"** has no stated range. The reference implementation draws c uniformly from [2, min(n, 2^16)). If (c/n) = 0, then 1 < gcd(c, n) < n and n is composite.
- For prime n the start-up always passes. By Euler's criterion 2^((n-1)/2) = (2/n) and c^((n-1)/2) = -1, and a non-residue c exists because n is not a square.

### 3.2 SQFT_RND (one round of SQFT)

Input: n, c, eps (from MR2).

1. Choose a random z in R(n, c) with (N(z)/n) = -1.
2. If z^n != conj(z): composite.
3. If z^((n^2-1)/8) is not in {eps, -eps, eps^3, -eps^3}: composite.
4. Otherwise "possibly prime".

### 3.3 SQFT (driver)

Input: integer n > 20, number of rounds t.

1. If n is divisible by a prime p < 20: composite.
2. Run MR2 on n.
3. If MR2 says composite: composite. Otherwise keep (c, eps).
4. For i = 1, ..., t: run SQFT_RND(n, c, eps). If it says composite: composite.
5. Otherwise "probably prime".

Carried between rounds: c and eps only.

### 3.4 SQFT3_RND (one round of SQFT3)

Input:
- odd n with gcd(n, 6) = 1;
- small c with (c/n) = -1;
- eps with eps^4 = -1;
- eps3 in R(n, c) with **either eps3 = 1 or Phi_3(eps3) = 0**.

Output: composite, or "possibly prime" together with a value eps3' with eps3'^3 = 1. If eps3 != 1, then also eps3' is eps3 or eps3^(-1).

1. Choose a random z in R(n, c) with (N(z)/n) = -1.
2. If z^n != conj(z): composite.
3. If z^((n^2-1)/8) is not in {+-eps, +-eps^3}: composite.
4. Set u = v_3(n^2 - 1) and r = (n^2 - 1)/3^u.
5. Set i = min{ j : 0 <= j <= u, z^(3^j r) = 1 }. This exists because z^(3^u r) = z^(n^2-1) = 1 once step 2 has passed; the patent shows this as an image.
6. If i = 0: "possibly prime", output eps3' = eps3.
7. Set eps3' = z^(3^(i-1) r). It is a cube root of unity other than 1.
8. If eps3 = 1 and Phi_3(eps3') != 0: composite.
9. If eps3 != 1 and eps3' is neither eps3 nor eps3^(-1): composite.
10. Otherwise "possibly prime", output eps3'.

This is a Miller-Rabin-type chain for the prime 3. Steps 8 and 9 compare the last value before 1 with Phi_3, or with the cube root found in an earlier round.

### 3.5 SQFT3 (driver)

Input: odd n > 200, number of rounds t.

1. If n is divisible by a prime p < 200: composite.
2. Run MR2 on n.
3. If MR2 says composite: composite. Otherwise keep (c, eps) and set eps3 = 1.
4. For i = 1, ..., t: run SQFT3_RND(n, c, eps, eps3). If it says composite: composite. Otherwise set eps3 = eps3' (the value it returned).
5. Otherwise "probably prime".

Carried between rounds: c, eps, and eps3.
- eps3 stays 1 as long as every round had i = 0.
- After the first round with i >= 1, eps3 is a root of Phi_3, and the set {eps3, eps3^(-1)} is fixed from then on.

[DERIVED] Primes always pass, which the patent states for SQFT.
- Step 2 is the Frobenius map.
- Step 3: v = z^((n^2-1)/8) satisfies v^4 = (N(z)/n) = -1. The four roots of X^4 + 1 in a field are +-eps and +-eps^3.
- Step 7: eps3' has order 3, so Phi_3(eps3') = 0.
- Step 9: a field has exactly two roots of Phi_3, namely eps3 and eps3^(-1).

### 3.6 Optional variants in the patent (section 9 there)

These are not used in the reference implementation or in my analysis.

- **SQFT_SUBS**, to replace SQFT_RND from round 2 on:
  1. z is random in R(n, c), with **no Jacobi condition**.
  2. If z^n != conj(z): composite.
  3. If z^((n^2-1)/8) is not in {+-1, +-eps, +-eps^2, +-eps^3}: composite.

  Notes:
  - The patent says this saves one Jacobi symbol per round, and that the error estimates of SQFT and SQFT3 also hold for this modification.
  - It says SQFT3_RND "can be modified in a corresponding manner" but does not spell that version out.
  - [DERIVED] z = 0 must be excluded: it passes step 2 and fails step 3, even for a prime.
- **Shortcut for i.** Suppose some round's z satisfies Phi_3(z^((n^2-1)/3)) = 0, which implies i = v_3(n^2-1). Then later rounds may skip computing i and only check z^((n^2-1)/3) in {1, eps3, eps3^(-1)}.
  - The patent does not say whether the bound covers this shortcut. Its sentence "the estimates also hold" comes before this paragraph.
  - [DERIVED] Once the shortcut has been triggered, every component has b_l = u (notation of section 6). The 3-part then accepts with probability exactly 3^(1-w).
    - This is at least the full test's factor 3^(-B)(1 + 2S), with equality only when u = 1.
    - It equals the generic worst-case factor used in section 6(a), so the generic bound survives.
    - The exact formulas of section 6 do not cover the shortcut.

### 3.7 Computing the powers

**Reference implementation [DERIVED].** It uses two long powers per SQFT3 round and one per SQFT round.

- **The Frobenius and eighth-root tests.** Let m = n mod 8 and U = z^floor(n/8).
  - z^n = U^8 z^m.
  - Once z^n = conj(z): z^((n^2-1)/8) = conj(U) U^m z^((m^2-1)/8).
  - This holds because (n^2-1)/8 = floor(n/8) (n + m) + (m^2-1)/8.
- **The 3-part y = z^r.** Let s = (n - 1)/3^u if n = 1 (mod 3), and s = (n + 1)/3^u if n = 2 (mod 3).
  - n = 1 (mod 3): y = N(z^s), an element of Z_n. Here r = (n+1) s.
  - n = 2 (mod 3): y = conj(z^s) / z^s. Here r = (n-1) s; one inversion via the norm.
  - Then y, y^3, y^9, ...: i is the first j with y^(3^j) = 1, and eps3' = y^(3^(i-1)).

**The patent's route [PATENT, section 8 there].** It needs one long power per round in both tests. It is built from three rules.

- **Floor rule.** With e_a = a mod q, e_b = b mod q and e_ab = ab mod q:

      z^floor(ab/q) = (z^floor(b/q))^a * (z^floor(a/q))^(e_b) * z^((e_a e_b - e_ab)/q).

- **Splitting u.** Write u = e f + g with e, f > 0, 0 <= g <= f, and e, f, g = O(sqrt(log_3 n)).
- **The chain, case n = 2 (mod 3)**, with n + 1 = 3^u s and tau(j) = max(0, (j-1) f + g):
  - t_j = z^floor(3^tau(j) s / 8) for j = 0, ..., e+1, so that t_{e+1} = z^floor((n+1)/8).
  - Cost: log2 n (1 + o(1)) squarings and o(log2 n) multiplications in R(n, c).
  - z^(-1) is also computed, and z^n follows from t_{e+1}.
  - With m = (n+1) mod 8: z^((n^2-1)/8) = conj(t_{e+1}) t_{e+1}^(m-1) z^(m(m-2)/8).
  - The test i = 0, i.e. z^r = 1, is equivalent to conj(z^s) = z^s.
  - With t'_j = z^(3^tau(j) s): z^(3^tau(j) r) = 1 is equivalent to conj(t'_j) = t'_j.
  - Let J = min{ j : 1 <= j <= e+1, z^(3^tau(j) r) = 1 }. Then tau(J-1) <= i - 1 <= tau(J) - 1.
  - z^(3^tau(J-1) r) = conj(t'_{J-1}) / t'_{J-1}. Cubing it at most f - 1 times gives eps3' ("backtracking").
- **The chain, case n = 1 (mod 3)**, with n - 1 = 3^u s:
  - The same chain ends at t_{e+1} = z^floor((n-1)/8).
  - With m = (n-1) mod 8: z^((n^2-1)/8) = N(t_{e+1}) t_{e+1}^m z^(m(m+2)/8).
  - z^(3^tau(j) r) = N(z^(3^tau(j) s)).

  I checked these identities algebraically.

### 3.8 Arithmetic in R(n, c) [PATENT]

For z = A_z x + B_z and w = A_w x + B_w:

    z w = (m1 + m2) x + (c A_z + B_z)(A_w + B_w) - c m1 - m2,   with m1 = A_z B_w, m2 = B_z A_w.

- A product costs 3 multiplications in Z_n, plus multiplications by the small constant c, plus additions.
- A square (m1 = m2) costs 2 multiplications.
- [CHECKED] The reference implementation uses exactly these formulas.

## 4. Statements of results [PATENT]

The patent's error estimates have no proofs and no numbering.

- **SQFT.** beta_{1,t}(n) is the probability that SQFT with t rounds declares a composite n "probably prime". The patent says it "can be bounded by at most 2^(-12t)" in the worst case.
- **SQFT3.** beta_{3,t}(n) is the same probability for SQFT3. The bound is "at most 2^4 * 24^(-4t) ≈ 2^(4 - 18,36 t)". The exact value is 4 log2 24 = 18.34; the 18,36 is the patent's rounding.
  - For t = 1: 16/331776 = 4.82e-5.
- **Average case** for search over random odd k-bit n [PATENT table]. The entries are -log2 of the error probability:

| k | t = 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| 300 | 48 | 100 | 124 | 143 | 160 |
| 400 | 57 | 118 | 146 | 169 | 189 |
| 500 | 65 | 134 | 166 | 192 | 214 |
| 600 | 72 | 148 | 184 | 212 | 237 |
| 1000 | 96 | 197 | 243 | 281 | 314 |

  The patent says the same estimate holds for SQFT3. The value 134 for 500 bits and t = 2 is also in the ePrint abstract [PAGE].
- **Running time.** SQFT3 with t rounds "can be implemented with an expected running time of (2t + 1) log2 n (1 + o(1)) multiplications in Z_n", that is, 2t + 1 Miller-Rabin tests asymptotically. The same holds for SQFT, which has less overhead.
- **Comparison values quoted by the patent.**
  - Grantham's QFT: about 7710^(-t), at about 3 Miller-Rabin tests per round.
  - EQFTwc: about 256 * 576^(-2t), at about 2 Miller-Rabin tests per round, plus a precomputation worth 2 Miller-Rabin tests.
  - EQFTac: does not always reach 2 Miller-Rabin tests per round.
- **Hypotheses visible in the patent.**
  - SQFT: input n > 20 and trial division by every prime p < 20.
  - SQFT3: odd input n > 200 and trial division by every prime p < 200.
  - Both: z uniform among the elements with (N(z)/n) = -1. The probability is over z, and for n = 1 (mod 8) also over c.

  The patent states no condition beyond these. Whether the paper's Propositions 19 and 20 have further hypotheses cannot be checked (U9).
- **Survey numbering.** The survey's Lemma 14, Proposition 17, Theorem 18 and Propositions 19 and 20 [SURVEY] match these contents:
  - Lemma 14 and Proposition 17: two multiplications per squaring in R(n, c);
  - Theorem 18: (2t + 1) log2 n (1 + o(1));
  - Propositions 19 and 20: the two bounds and the limits 20 and 200.

  The numbering itself is UNVERIFIED. The patent does not mention ERH; the survey says the paper uses it for the running time only (UNVERIFIED).

## 5. Cost model

**[PATENT]** The unit is multiplications in Z_n, squarings included.
- MR2: one exponentiation in Z_n with base 2 or a small c, that is log2 n (1 + o(1)) squarings. The multiplications by the small base are cheap.
- Each round: one long power in R(n, c), that is log2 n (1 + o(1)) squarings in R at 2 multiplications each, plus o(log2 n) products in R at 3 multiplications each (sliding window).
- Total: (2t + 1) log2 n (1 + o(1)), which is 1 unit for MR2 plus 2 units per round.

**Per exponent bit [DERIVED from the above]:**
- 1 multiplication in Z_n in MR2;
- 2 multiplications per bit in each round, plus the window products, which cost about 3 / (k + 1) multiplications per bit for a window of width k;
- the patent's 3-chain overhead: O(sqrt(log n)) operations;
- outside the count: about 2 Jacobi symbols per round (the choice of z), and 1 inversion per round when n = 2 (mod 3).

**For one SQFT3 round (t = 1):** 3 log2 n multiplications. This is the "3 selfridges" of the survey.

**The reference implementation is not cost-optimal.** Per SQFT3 round it takes two long powers (z^floor(n/8) and z^s), which is 4 log2 n multiplications.

## 6. Exact acceptance probabilities and worst cases [DERIVED, CHECKED]

The patent has no proofs, and I could not read the paper's proofs. **The worst cases below are my analysis, not the paper's.** Section 9 says what the paper's proof must cover.

**Setting.**
- n = p_1^(e_1) ... p_w^(e_w), odd and composite, with w distinct primes and gcd(n, 6) = 1 (for SQFT3).
- (c/n) = -1, and the anchor satisfies eps^n = conj(eps). This holds whenever MR2 accepts: check by cases using eps^8 = 1. If the anchor violates it, no round ever accepts.
- A prime p_l is **inert** if c is a non-residue mod p_l, and **split** otherwise.
- e2 = v_2(n^2 - 1). For each l:
  - inert: g_l = gcd(n - p_l, p_l^2 - 1) and U_l = (p_l^2 - 1) p_l^(2(e_l - 1));
  - split: g_l = gcd(n^2 - 1, p_l - 1) and U_l = (p_l - 1)^2 p_l^(2(e_l - 1));
  - rho_l = g_l / U_l and b_l = v_3(g_l).
- B = sum of the b_l, b_min = min b_l, and S = sum over k = 1..b_min of 3^(w(k-1)).

**Conditions.**
- (C1) v_2(g_l) = e2 for every l.
- (C3) The number of inert p_l with e_l odd and v_2(p_l^2 - 1) = e2 is odd.

**Results.** If (C1) or (C3) fails, no round ever accepts. Otherwise:

- **SQFT**, one round: P8 = 8^(1-w) rho_1 ... rho_w. For t rounds the probability is P8^t.
- **SQFT3.** Put A0 = P8 3^(-B), F1 = 2^w S A0 and G1 = 2 S A0.
  - One round with eps3 = 1 accepts with probability A0 + F1 = P8 3^(-B) (1 + 2^w S).
  - Once a root of Phi_3 is known, one round accepts with probability A0 + G1 = P8 3^(-B) (1 + 2S). This is the per-round **rate**.
  - For t rounds:

        P_t = A0^t + sum_{m=1..t} A0^(m-1) F1 (A0 + G1)^(t-m)
            = 2^(w-1) (A0 + G1)^t - (2^(w-1) - 1) A0^t      (if b_min >= 1;  P_t = A0^t if b_min = 0).

**Proof sketch.**
- By the Chinese remainder theorem, R is the product of local rings R_l. H = {z unit : z^n = conj(z)} is a subgroup.
  - Inert components: conjugation acts on the Teichmueller part as t -> t^(p_l), and on the 1-units H is trivial because p_l^(e_l - 1) divides n. So H_l is cyclic of order gcd(n - p_l, p_l^2 - 1).
  - Split components: R_l is Z/p^e x Z/p^e, conjugation swaps the factors, and H_l = {(a, a^n) : a^(n^2-1) = 1} is cyclic of order gcd(n^2 - 1, p_l - 1).
  - The sample space Omega is half of the units.
- On H, z^(n^2) = z.
- **The eighth-root condition.** The map z -> z^((n^2-1)/8) depends only on the 2-part of z. On H_l its image has order 8 exactly when (C1) holds. An accepted z hits eps^j with the same odd j in every component, which gives 4 times prod (g_l/8) elements.
- **The Jacobi condition** is constant on these elements and equals (C3).
- **The 3-part y_l of z_l** is uniform on the cyclic group of order 3^(b_l), independently of the 2-part and of the other components.
  - The chain step accepts iff all y_l have the same order 3^k. For k = 0 the probability is 3^(-B); for each k >= 1 it is 2^w 3^(w(k-1)) 3^(-B).
  - Once eps3 is known, the matching probability is 2 / 2^w.
- **The t-round formula.** Rounds with i = 0 leave the state at 1. The first round with i >= 1 fixes {eps3, eps3^(-1)}. Summing over the round in which that happens gives the formula.

**Consequences.**

**(a) The stated constants are the generic bounds at w = 5.**
- Since rho_l <= 1, P8 <= 8^(1-w). At w = 5 this is 2^(-12) per round, the SQFT bound.
- If b_min >= 1, then 3^(-B) (1 + 2S) <= 3^(1-w) (equality at B = w, b_l = 1). So rate <= 24^(1-w) prod rho_l, and P_t <= 2^(w-1) rate^t. At w = 5 this is **exactly 2^4 * 24^(-4t)**, the SQFT3 bound. For w >= 5 the bound follows for every t.
- If b_min = 0, the factor 3^(-B) appears instead. If moreover B = 0, every inert p_l has v_3(g_l) < v_3(p_l^2 - 1), so rho_l <= 1/3, and every split p_l has rho_l <= 1/(p_l - 1). So the 3 reappears through the rho_l.
- The worst case is five inert primes with p^2 - 1 dividing n - p and b_l = 1. Such numbers are hypothetical; I know no example, so this case cannot be targeted numerically.

**(b) Two primes: the real worst case, which explains the trial-division limits.**
- If (c/n) = -1 with n = p q, exactly one prime is inert; call it p.
- With G = gcd(p^2 - 1, q - 1), we have g_p = g_q = G and P8 = G^2 / (8 (p^2 - 1) (q - 1)^2) <= 1/(8 (p^2 - 1)). Equality holds iff (q - 1) divides (p^2 - 1) and (C1), (C3) hold.
- For SQFT3, b = v_3(G) is the same in both components:
  - b = 0, e.g. q = 2 (mod 3): the 3-test is vacuous and P_t = P8^t;
  - b >= 1: one round accepts with probability P8 (9^b + 1)/(2 * 9^b), and the rate is P8 (9^b + 3)/(4 * 9^b).
- So the per-round worst case is 1/(8 (p^2 - 1)) with p the smallest inert prime.
  - SQFT: 1/(8 (p^2 - 1)) <= 2^-12 iff p >= 23, so all primes up to 19 must be removed. This matches "p < 20".
  - SQFT3: for the bound to hold for all t one needs 1/(8 (p^2 - 1)) <= 24^-4, i.e. p >= 204. So all primes up to 199 must be removed. This matches "p < 200".
  - With p = 199 the value is 1/316800 > 1/331776; with p = 211 it is 1/356160.
- Real examples (section 7):
  - 1189 = 29 * 41: SQFT 1/6720 per round;
  - **59291 = 211 * 281: 1/356160 per round for both tests, 0.932 times 24^(-4).** MR2 rejects it with c = -1, so this uses a compatible anchor.
  - 104653 = 229 * 457, where MR2 accepts: SQFT 1/419520; SQFT3 one round 1/755136, rate 1/1258560.

**(c) Other shapes.**
- **p^e** with p inert and e odd >= 3: P8 = rho <= p^(-4).
- **Non-squarefree n with w >= 2:** at most 1/(8 p^2) for the repeated prime p.
- **Four primes.** Four inert primes would give (c/n) = +1, so at least one prime q is split, and P8 <= 1/(512 (q - 1)) <= 2^-12.
  - For SQFT3, every inert prime contributes a further factor 1/3: either through 3^(-b_l) with b_l >= 1, or, if b_l = 0, through rho_l <= 1/3.
  - So the rate is at most 24^(-3)/(q - 1) < 24^(-4) for q >= 211.
- **Three primes, one inert:** P8 <= 1/(64 (q1 - 1)(q2 - 1)), with q1, q2 the split primes.
- **Three inert primes:** P8 = rho_1 rho_2 rho_3 / 64.
  - If b_min >= 1, the rate is at most P8/9.
  - If some b_l = 0, the rate is P8 3^(-B), and each inert p_l with b_l = 0 has rho_l <= 1/3.
  - Here the formulas alone are not enough. The bounds need rho_1 rho_2 rho_3 <= 1/64 for SQFT and, when b_min >= 1, <= 1/576 for SQFT3. I have no proof of either. This must be one of the paper's lemmas.
  - The scans find far smaller values (section 7).

**Shapes a validation should target.**
- (1) Family (b) with p just above the trial-division limit and b = 0. This is the only family that comes close to the bound.
- (2) Family (b) with b >= 1, which exercises the 3-chain.
- (3) Small three-prime and prime-power composites, where every z can be enumerated.

**Random composites are useless for this:** MR2 rejects almost all of them, and the Frobenius condition almost never holds (section 7).

## 7. Numerical validation of section 3 [CHECKED]

Script: `sqft3_B_check.py`, a direct transcription of section 3 with Python integers. Run on 27 Nov 2026 as two single-threaded processes on the loaded machine:

- `--only primes,random` (seed 20261127): 289 s;
- `--only tiny,formula,exact,scan,sample` (seed 777).

Both ended with "RESULT: all checks passed".

**Two code paths.** Every round can be computed in two ways:
- "fast": the formulas of 3.7, with one or two long powers;
- "literal": z^n, z^((n^2-1)/8) and z^r computed by plain exponentiation.

Products use the three-multiplication formula of 3.8.

**Formula checks.** In 7.3 to 7.5 every enumerated probability is compared with the closed formulas of section 6 as exact fractions.

### 7.1 Primes

- **Sample.** 22080 random primes: 60 for each of the 46 bit lengths 20, 24, ..., 200, in each of the 8 classes 1, 5, 7, 11, 13, 17, 19, 23 mod 24 (2760 per class).
- **Tests run.** Each prime got SQFT with t = 2 and SQFT3 with t = 3. MR2 drew c at random for n = 1 (mod 8).
- **Result: every prime was accepted by both tests.** All 44160 SQFT rounds and 66240 SQFT3 rounds passed.
- **Fast versus literal.** For every 25th prime, three more rounds were computed both ways with the same z and the same state: 3312 rounds. Status and eps3' were identical in all of them.
- **Check of the 3-chain statistics.** All three SQFT3 rounds had i = 0 for 548 of 22080 primes (0.0248). For a prime, P(i = 0) = 3^(-v_3(n^2-1)) per round, and the average of 3^(-3 v_3) over primes is about 0.025.

### 7.2 Random composites without prime factors below 200

- **Families.** Four families of 150000 trials each: products of 2 or 3 distinct primes, drawn either from the primes in [211, 1500] or from a pool of about 1270 primes of 8 to 64 bits.
- **Runs.** Each trial ran one complete SQFT and one complete SQFT3, both with t = 1, so there were 600000 runs of each test.

| family | MR2 passed (SQFT / SQFT3) | Frobenius test passed | accepted (SQFT / SQFT3) |
|---|---|---|---|
| 2 primes in [211, 1500] | 43 / 38 | 0 / 0 | 0 / 0 |
| 2 primes of 8..64 bits | 2 / 2 | 0 / 0 | 0 / 0 |
| 3 primes in [211, 1500] | 0 / 0 | 0 / 0 | 0 / 0 |
| 3 primes of 8..64 bits | 0 / 0 | 0 / 0 | 0 / 0 |

**Observed acceptance rate: 0 in 1.2 million complete runs.** Per family and test, 0 of 150000 gives a 95 % upper limit of 2.0e-5. As section 6 predicts, random composites almost never get past MR2 and never past the Frobenius test. So this part confirms only that nothing is grossly wrong. Sections 7.3 to 7.6 test the worst cases.

### 7.3 Every z, small composites

**Method.** For each n:
- every z of Omega was enumerated;
- the Frobenius test was computed literally for every z;
- the fast Frobenius test was computed for every z, or for 40000 random z when Omega is larger.

Then, for every compatible anchor class, one SQFT round and one and two SQFT3 rounds were run on every z, both fast and literal.

**Results.** These n have small prime factors; this tests the round functions and the formulas, not the bounds.

| n | factors | c | w; b_l | SQFT, 1 round | SQFT3, 1 round | SQFT3, 2 rounds |
|---|---|---|---|---|---|---|
| 85 | 5 * 17 | 2 | 2; 0,0 | 1/768 | 1/768 | 1.695e-6 |
| 119 | 7 * 17 | -1 | 2; 0,0 | 1/384 | 1/384 | 6.782e-6 |
| 125 | 5^3 | 2 | 1; 1 | 1/625 | 1/625 | 2.560e-6 |
| 325 | 5^2 * 13 | 2 | 2; 0,1 | 1/4200 | 1/12600 | 6.299e-9 |
| 365 | 5 * 73 | 2 | 2; 1,1 | 1/1728 | 5/15552 | 7.029e-8 |
| 679 | 7 * 97 | -1 | 2; 1,1 | 1/1536 | 5/13824 | 8.896e-8 |
| 845 | 5 * 13^2 | 2 | 2; 1,0 | 1/28392 | 1/85176 | 1.378e-10 |
| 1127 | 7^2 * 23 | -1 | 2; 0,1 | 1/12936 | 1/38808 | 6.640e-10 |
| 1387 | 19 * 73 | -1 | 2; 2,2 | 1/2880 | 41/233280 | 1.619e-8 |
| 1885 | 5 * 13 * 29 | 2 | 3; 0,1,0 | 1/141120 | 1/423360 | 5.579e-12 |

**Every enumerated value equals the formula exactly, for every anchor class.** There are 4 classes for the two-prime n, 16 for 1885, and 1 for 125. The fast and literal computations agreed on every z.

### 7.4 Three primes with a 3-part in every component

**Method.** The round functions were run on every element of the Frobenius subgroup H. The enumeration of H is itself checked against the brute force of 7.3.

| n | b_l | MR2 | SQFT, 1 round | SQFT3, 1 round | SQFT3, 2 rounds |
|---|---|---|---|---|---|
| 7685 = 5 * 29 * 53 | 1,1,2 | rejects (compatible anchor) | 1/87360 | 1/786240 | 6.59e-13 |
| 14645 = 5 * 29 * 101 | 1,1,1 | rejects (compatible anchor) | 1/136000 | 1/408000 | 2.45e-12 |
| 45845 = 5 * 53 * 173 | 1,3,1 | rejects (compatible anchor) | 1/1037504 | 1/28012608 | 5.19e-16 |
| 29341 = 13 * 37 * 61 | 1,2,1 | accepts | 1/263872 | 1/2374848 | 7.22e-14 |

**All four rows equal the formulas exactly.** For example, for 7685 the SQFT3 one-round value is P8 3^(-4) (1 + 8) = P8/9.

### 7.5 Worst-case shaped composites: exact acceptance probabilities

**Method.**
- The round functions were run on every element of H.
- The one-round probability is exact. The two-round SQFT3 probability is computed exactly from the eps3' outputs of the first round.
- Every value equals the formulas of section 6 exactly (MATCH).
- Where MR2 rejects the number with the c shown, a compatible anchor was used instead. This is the worst case for the rounds.
- c is MR2's choice; for n = 1 (mod 8) it is fixed to the least prime non-residue.

**SQFT targets** (no prime factor below 20):

| n | n mod 24 | c | g_l; b_l | MR2 | SQFT, 1 round | ratio to 2^-12 |
|---|---|---|---|---|---|---|
| 1189 = 29 * 41 | 13 | 2 | 40, 40; 0, 0 | rejects | 1/6720 | 0.610 |
| 5983 = 31 * 193 | 7 | -1 | 192, 192; 1, 1 | rejects | 1/7680 | 0.533 |
| 2231 = 23 * 97 | 23 | -1 | 48, 48; 1, 1 | rejects | 1/16896 | 0.242 |
| 3277 = 29 * 113 | 13 | 2 | 56, 56; 0, 0 | accepts | 1/26880 | 0.152 |

**SQFT3 targets** (no prime factor below 200).
- Ratios are to the claimed bound 16 * 24^(-4t).
- "Rate" is the per-round factor A0 + G1 (or A0 when b = 0). The claim for all t needs rate <= 24^(-4).

| n | n mod 24 | c | g_l; b_l | MR2 | SQFT, 1 round | SQFT3, 1 round (ratio) | SQFT3, 2 rounds (ratio) | rate (ratio to 24^-4) |
|---|---|---|---|---|---|---|---|---|
| 59291 = 211 * 281 | 11 | -1 | 280; 0 | rejects | 1/356160 | 1/356160 (0.058) | 7.88e-12 (0.054) | 1/356160 (**0.932**) |
| 70531 = 251 * 281 | 19 | -1 | 280; 0 | rejects | 1/504000 | 1/504000 (0.041) | 3.94e-12 (0.027) | 1/504000 (0.658) |
| 103739 = 227 * 457 | 11 | -1 | 456; 1 | rejects | 1/412224 | 1/742003 (0.028) | 1.24e-12 (0.0085) | 1/1236672 (0.268) |
| 104653 = 229 * 457 | 13 | 2 | 456; 1 | accepts | 1/419520 | 1/755136 (0.028) | 1.19e-12 (0.0082) | 1/1258560 (0.264) |
| 216457 = 233 * 929 | 1 | 5 | 464; 0 | accepts | 1/1737216 | 1/1737216 (0.012) | 3.31e-13 (0.0023) | 1/1737216 (0.191) |
| 67721 = 241 * 281 | 17 | 3 | 240; 1 | rejects | 1/631680 | 1/1137024 (0.018) | 5.26e-13 (0.0036) | 1/1895040 (0.175) |
| 491209 = 409 * 1201 | 1 | 7 | 240; 1 | accepts | 1/33456000 | 1/60220800 (0.0003) | 1.88e-16 | 1/100368000 (0.003) |

**The closest real approach to the claimed SQFT3 bound** is the asymptotic per-round factor of 59291 = 211 * 281: 1/356160 = 0.932 times 24^(-4). It belongs to family 6(b) with b = 0, and MR2 rejects it.

### 7.6 Scan of the closed formulas

**Coverage.** Every product of two or three distinct primes in the ranges below, with every inert/split pattern that has an odd number of inert primes. These are all the patterns some c could produce.

**SQFT** (primes >= 23; two primes up to 2000, which is 43365 pairs; three primes up to 400, which is 54740 triples):
- two primes: maximum 1/6720 per round, at 1189 = 29 (inert) * 41 (split), 0.61 times 2^-12;
- three primes: maximum 1/725696 = 1.38e-6, at 1308761 = 41 * 137 * 233, all three inert;
- no product exceeds 2^-12.

**SQFT3** (primes >= 211; two primes up to 6000, which is 271216 pairs; three primes up to 700, which is 79079 triples):
- two primes: maximum one-round value and maximum rate are both 1/356160, at 59291 = 211 (inert) * 281 (split);
- three primes: maximum 1/710922240 = 1.41e-9, at 44718059 = 233 (split) * 281 (split) * 683 (inert);
- no product has rate > 24^(-4) or one-round value > 16 * 24^(-4). For w <= 5 these two conditions imply P_t <= 16 * 24^(-4t) for every t (section 6).

### 7.7 Sampling z over all of Omega (one round, eps3 = 1)

| test, n | samples | Frobenius test passed (expected) | accepted (expected) |
|---|---|---|---|
| SQFT, 1189 | 1,000,000 | 1172 (1190.5) | 147 (148.8) |
| SQFT, 3277 | 2,000,000 | 592 (595.2) | 83 (74.4) |
| SQFT3, 59291 | 2,000,000 | 49 (44.9) | 4 (5.6) |
| SQFT3, 104653 | 2,000,000 | 27 (38.1) | 6 (2.65) |
| SQFT3, 104653, rerun with seeds 4242 and 9191 | 2 x 2,000,000 | 35 + 35 (76.3) | 1 + 0 (5.3) |
| SQFT3, 104653, all three runs | 6,000,000 | 97 (114.4) | 7 (7.9) |

All counts are consistent with the exact values.

The first 104653 row was the largest deviation: 6 acceptances among 27 Frobenius passes. The exact conditional rate is 7220/103968 = 0.069, so that outcome has a probability of about 1 %. The rerun with fresh seeds brought the total to 7 against 7.9 expected. The exact enumeration of 7.5 is what decides; sampling only checks that z is drawn uniformly over Omega.

## 8. What changed against the earlier reconstruction in this file

| Item | Earlier reconstruction (superseded) | Patent |
|---|---|---|
| MR2, n = 3 (mod 4) | required 2^((n-1)/2) = (2/n) | accepts +-1. Same final verdict, see 3.1 |
| MR2, n = 1 (mod 8) | least prime non-residue c | small random c |
| SQFT_RND | (F) z^n = conj(z), (E8) z^((n^2-1)/8) in {+-eps, +-eps^3} | identical |
| SQFT3_RND, 3-part | fixed exponent: w = z^((n^2-1)/3) in {1, xi^(+-1)}, xi learned from the first w != 1, with no check of lower 3-levels | Miller-Rabin-type 3-chain (steps 4 to 9 of 3.4) |
| SQFT3 bound | earlier note found a hypothetical gap (vacuous 3-test with w >= 5) | the chain closes it: the generic bound is exactly 2^4 * 24^(-4t), section 6(a) |

In practice the fixed-exponent version accepts a superset of the patent's SQFT3 in every round before the shortcut of 3.6 is triggered. Example: 104653 = 229 * 457. Its first round accepts with probability 1/419520 under the old version and 1/755136 under the patent's.

## 9. Uncertain points and alternatives

- **U1. Paper and patent may differ.** The paper (Dec 2005) is not the patent (Sep 2004).
  - Confirmed by both [SURVEY and PATENT]:
    - MR2 for n = 1 (mod 8), and base 2 for the other classes;
    - the eighth-root set {+-eps, +-eps^3} with the Jacobi condition;
    - the bounds 2^(-12t) and 2^4 * 24^(-4t);
    - the limits 20 and 200;
    - the cost (2t+1) log2 n (1 + o(1));
    - Table 1's 576 and 64. These follow from the bounds with effort e = 2t + 1: 64^(1-e) = 2^(-12t) and 16 * 576^(1-e) = 2^4 * 24^(-4t).
  - **Seen only in the patent:**
    - the Frobenius test z^n = conj(z);
    - MR2 for n = 3 (mod 4) and n = 5 (mod 8) in detail;
    - the +-1 in MR2;
    - the whole 3-chain of SQFT3_RND.

  A reader of the paper must compare these with the paper's Algorithm boxes. If the paper's SQFT3 uses a fixed exponent instead of the chain, its bound needs an argument for the case of section 8.
- **U2. Conjugation.** Step 2 is read as conjugation, because the images show an overline over z. The OCR'd definition line "z = ax – b" is garbled. Only a x + b -> -a x + b is an automorphism, so there is no real alternative.
- **U3. Range of "small random c"** (n = 1 mod 8): not stated.
  - Under GRH a non-residue below 2 (ln n)^2 exists. This is Bach's bound, UNVERIFIED (memory).
  - A random c from a fixed small range succeeds with probability about 1/2 per try for most n.
  - For the error bound only (c/n) = -1 matters, but the inert/split pattern, and hence the exact acceptance probability, depends on c.
- **U4. Distribution of z.** Read as uniform over the elements with (N(z)/n) = -1. The patent says only "random", and the analysis assumes uniform.
- **U5. The 18,36 in "2^(4-18,36t)".** It is a rounding in the patent; 4 log2 24 = 18.34. Immaterial.
- **U6. Wikipedia's 16/336442^t.** The patent's 2^4 * 24^(-4t) = 16/331776^t settles it, assuming the paper agrees.
- **U7. SQFT_SUBS and the shortcut of 3.6.** The patent claims its bounds for SQFT_SUBS. The modified SQFT3_RND and the shortcut's coverage are not spelled out. I recommend not using either in the baseline.
- **U8. The survey's numbering** (Lemma 14, Proposition 17, Theorem 18, Propositions 19 and 20) and the ERH remark: UNVERIFIED.
- **U9. Further hypotheses of Propositions 19 and 20** beyond n > 20 or 200 and the trial division: unknown. Examples: a quantifier over c, or exclusions of special n.
- **U10. Where the paper's proof puts its worst cases** (task item 4): unread. Section 6 gives where they must lie if the algorithm is as in section 3.
- **U11. Rendering accuracy.** All pseudocode images were read at native resolution. No exponent or relation sign was ambiguous in them. The running text's exponents came from the HTML sup/sub markup. The definition line of the norm and conjugation is plain OCR text without markup, hence U2.

## 10. Checklist for whoever reads the ePrint paper

1. The MR2 table of 3.1, including the +-1 for n = 3 (mod 4) and the range of c.
2. Whether SQFT_RND has the Frobenius test (step 2).
3. SQFT3_RND: the 3-chain (steps 4 to 10) versus any fixed-exponent form; how eps3 is carried.
4. Propositions 19 and 20: hypotheses and constants. Theorem 18: whether "expected" refers to the choice of z and c, and where ERH enters.
5. The proof's worst cases: whether they are the w = 5 generic case and the two-prime family of section 6(b), and which lemma bounds three inert primes. Four inert primes cannot occur, because then (c/n) = +1.
