# Reading A of "A simplified quadratic Frobenius primality test" (IACR ePrint 2005/462)

27 Nov 2026. First independent reading, by text extraction. Companion file: `sqft3_A_check.py` (reference implementation and tests, same folder).

Paper: M. Seysen, "A Simplified Quadratic Frobenius Primality Test", IACR ePrint 2005/462, dated December 20, 2005, https://eprint.iacr.org/2005/462 . The record page states licence CC BY, "published elsewhere, unknown where", received 2005-12-31.

## 0. What was read, and how

- **File read.** https://eprint.iacr.org/2005/462.ps (404 022 bytes; dvips 5.86e output of `QFT.dvi`, TeX date 2005.12.20; 31 pages; 600 dpi bitmap fonts). All 31 pages were read: abstract (p. 1), sections 1 to 10 (pp. 2 to 30), references (pp. 30 to 31).
- **File not read.** The PDF link https://eprint.iacr.org/2005/462.pdf answered HTTP 403 with a bot challenge (checked again in the resumed run: status 403, header cf-mitigated: challenge). I did not try to get around it.
- **Resumed run.** The first attempt at this reading was cut off by an account limit before its tests were finished. In the resumed run I reviewed the interpreter's code, extracted all 31 pages again from the PostScript stream (HTTP 200, 404 022 bytes; header: dvips(k) 5.86e, title QFT.dvi, 31 pages, 600 dpi, "TeX output 2005.12.20"), and re-read every statement marked READ below against that extraction. I found no misreading. Changed in the resumed run: the sentence on the other residue classes at the end of 2.9; the evidence for the 2/3 remark in 2.8; a caution added to 2.8 and section 8 (do not mix the two round variants); the remark on Lemma 12 in 7.2 (now checked directly); section 6.4 (maxima now certified over the searched ranges); one remark of section 8 removed; section 9 (every test rerun with the final script).
- **Nothing was saved.** The PostScript stream was piped into a small interpreter of the dvips positioning operators that I wrote for this task (it lives in the session scratch folder, not in the project). It reconstructs, for every glyph, the page position and the font. No copy of the file and no rendering of its pages was written to disk.
- **Why exponents and relation signs are not guessed here.** The earlier survey read only the text strings. This reading also uses:
  - the vertical position of every glyph, which separates baseline, superscript, second-level superscript and subscript;
  - the font of every glyph. The dvips comments name the TeX font of each bitmap font (ecrm, ecti, ecbx, ectt, cmr, cmmi, cmsy, cmex, msbm, lasy), so the character codes map to symbols through the standard TeX encoding tables. For example cmsy code 0 is the minus sign, code 54 is the negation slash, code 50 is "element of";
  - the rule operators with their coordinates, which give fraction bars, conjugation bars and root signs.
- **What this method cannot see** is listed in section 7. No page image was looked at; that is the job of the second reading.
- **The encoding tables were typed from memory** (UNVERIFIED against a reference copy of the TeX font tables). They are confirmed by the sense of the text: the running text comes out as correct English, accented names included; "0 <= a, b < n", "p >= 23 > 8^(3/2)", "p1 < p2 < p3" come out with the right relation signs; code 8 of cmr reads as Phi in "Phi_3(z) = z^2 + z + 1"; the Greek letters read as pi(x) for the prime count, zeta(s)^2/zeta(2s) in the Euler product of Lemma 25, omega for the number of prime factors; and the algorithms as read accept 22 272 primes and attain the paper's own bounds exactly (section 9).
- **Status words used below.** READ: read at glyph level in the source. DERIVED: my own derivation, not in the paper. CHECKED: confirmed numerically by `sqft3_A_check.py` (section 9).
- The mathematics is restated in my own words and notation. One letter is renamed: the paper uses the letter epsilon both for the anchor (an 8th root of unity) and, inside one proof, for a residue modulo 8; the residue is called delta here.

Section and statement numbers of the paper: 1 Introduction; 2 Outline (Definitions 1, 2; algorithms MR2, SQFT_round, SQFT); 3 Bound for the fraction of liars (Definition 3, Proposition 4, Lemmas 5 to 10); 4 Third roots (algorithms SQFT3_round, SQFT3; Definition 11, Lemma 12, Proposition 13); 5 Implementation (Lemmas 14, 15, 16, Proposition 17, Theorem 18; 5.2 Optimisations with algorithm SQFT_subs); 6 Worst case (Propositions 19, 20); 7 Average case (Proposition 21, Table 2); 8 Incremental search (Lemma 22, Proposition 23, Table 3); 9 Technical lemmata (Lemmas 24, 25, 26); 10 Summary. The numbering agrees with the survey's.

## 1. Notation (READ, section 2 of the paper)

- n: the odd integer under test. (k/n): Jacobi symbol. (a, b): greatest common divisor. v_p(m): exponent of the prime p in m. P(n): set of primes dividing n. omega = |P(n)|; Omega = number of prime factors with multiplicity.
- Phi_3(z) = z^2 + z + 1, Phi_8(z) = z^4 + 1.
- **The ring.** For odd n and a unit c modulo n, R(n,c) = Z[x]/(n, x^2 - c). Elements are z = a x + b with 0 <= a, b < n. R(n,c)^* is its unit group.
- **Conjugation and norm.** For z = a x + b: conj(z) = b - a x, and N(z) = conj(z) z = b^2 - c a^2 in Z/n. Both are multiplicative; conjugation is a ring automorphism.
- All congruences are written with "=" and "(mod n)" in the paper.

## 2. The algorithms (READ; normative for the implementation)

Every "return COMPOSITE" is a certain verdict. A prime is never rejected (the paper says this is easy to check; DERIVED in 2.7; CHECKED).

### 2.1 MR2: the start-up, one exponentiation in Z/n (paper pp. 5 to 6)

Input: an odd integer n. Output: COMPOSITE, or an integer c with (c/n) = -1 and an element eps of R(n,c) with eps^4 = -1.

1. If n = 3 (mod 4):
   - alpha := 2^((n-3)/4) mod n.
   - If 2 alpha^2 is neither +1 nor -1 modulo n: return COMPOSITE.
   - Otherwise return c := -1 and eps := alpha + alpha x.
2. If n = 5 (mod 8):
   - alpha := 2^((n-1)/4) mod n.
   - If alpha^2 is not -1 modulo n: return COMPOSITE.
   - Otherwise return c := 2 and eps := ((1 + alpha)/2) x. The division by 2 is modulo n; x is outside the fraction.
3. If n = 1 (mod 8):
   - If n is a perfect square: return COMPOSITE.
   - Choose a "small random value" c with (c/n) = -1.
   - alpha := c^((n-1)/8) mod n.
   - If alpha^4 is not -1 modulo n: return COMPOSITE.
   - Otherwise return c and eps := alpha (an element of Z/n).

Facts about MR2.

- **What "small" means** (READ, section 5.1 and proof of Theorem 18): c is drawn among random integers with 2 < c <= c1 (log n log log n)^2, where c1 is the unspecified constant of Lemma 15. Under ERH the expected number of Jacobi symbols computed is at most 3.
- **The distribution of c does not enter the error bound** (READ, Definitions 3 and 11): the bounds are stated for every fixed c with (c/n) = -1, and the bound for n is the maximum over c. A deterministic rule, for example the least odd prime c with (c/n) = -1, is therefore covered. Smallness of c matters for speed only: the ring multiplications multiply by c.
- **Why eps^4 = -1** (DERIVED; the paper says only that it is easy to verify from the form (+-1 +- sqrt(-1))/sqrt(2) of the primitive 8th roots; CHECKED):
  - Case 1, x^2 = -1: eps^2 = alpha^2 (1 + x)^2 = 2 alpha^2 x = +-x, so eps^4 = x^2 = -1.
  - Case 2, x^2 = 2 and alpha^2 = -1: eps^2 = (1 + alpha)^2 / 2 = alpha, so eps^4 = alpha^2 = -1.
  - Case 3: eps^4 = alpha^4 = -1.
- **Why a prime passes** (DERIVED): 2 alpha^2 = 2^((n-1)/2) = (2/n) = +-1 in case 1; alpha^2 = 2^((n-1)/2) = (2/n) = -1 in case 2; alpha^4 = c^((n-1)/2) = (c/n) = -1 in case 3.
- The paper describes MR2 as a Miller-Rabin test to base 2 if n is not 1 (mod 8), and to base c otherwise. Precisely, it is the branch of the strong test that the known Jacobi symbol forces.
- **Perfect squares.** The square test appears only in case 3. That covers all squares, because every odd square is 1 (mod 8). Without it the search for c would not end, and the proofs need n not to be a square.

### 2.2 SQFT_round: one round without third roots (paper p. 6)

Input: odd n; small c with (c/n) = -1; eps in R(n,c) with eps^4 = -1.

1. Select a random z in R(n,c) with (N(z)/n) = -1.
2. If z^n is not conj(z): return COMPOSITE.
3. If z^((n^2-1)/8) is not one of eps, -eps, eps^3, -eps^3: return COMPOSITE.
4. Return "possibly prime".

### 2.3 SQFT (paper pp. 6 to 7)

Input: an integer n > 20 and a number t of rounds.

1. If a prime p < 20 divides n: return COMPOSITE.
2. Run MR2 on n. If it returns COMPOSITE, stop with COMPOSITE.
3. Let c, eps be the output of MR2.
4. Repeat t times: run SQFT_round(n, c, eps); if it returns COMPOSITE, stop with COMPOSITE.
5. Return "probably prime".

Nothing changes from round to round; c and eps are the only state.

### 2.4 SQFT3_round: one round with the third-root test (paper p. 11)

Input: n with gcd(n, 6) = 1; small c with (c/n) = -1; eps in R(n,c) with eps^4 = -1; eps3 in R(n,c) with either eps3 = 1 or Phi_3(eps3) = 0.

Output: COMPOSITE, or "possibly prime" together with a value eps3' that is 1 or a root of Phi_3. If the input eps3 is not 1, the output eps3' is eps3 or eps3^(-1).

1. Select a random z in R(n,c) with (N(z)/n) = -1.
2. If z^n is not conj(z): return COMPOSITE.
3. If z^((n^2-1)/8) is not one of eps, -eps, eps^3, -eps^3: return COMPOSITE.
4. Put u := v_3(n^2 - 1) and r := (n^2 - 1)/3^u.
5. Put i := min{ j : 0 <= j <= u and z^(3^j r) = 1 }. The minimum exists because step 3 implies z^(n^2-1) = 1.
6. If i = 0: return "possibly prime" with eps3' := eps3.
7. Put eps3' := z^(3^(i-1) r). It is not 1 and its cube is 1.
8. If eps3 = 1 and Phi_3(eps3') is not 0: return COMPOSITE.
9. If eps3 is not 1 and eps3' is neither eps3 nor eps3^(-1): return COMPOSITE.
10. Return "possibly prime" with eps3'.

Remarks (DERIVED). For a root eps3 of Phi_3 the inverse is eps3^2. In a ring that is not a field, an element of order 3 need not be a root of Phi_3; step 8 is exactly the test that detects this.

### 2.5 SQFT3 (paper pp. 11 to 12)

Input: an odd integer n > 200 and a number t of rounds.

1. If a prime p < 200 divides n: return COMPOSITE.
2. Run MR2 on n. If it returns COMPOSITE, stop with COMPOSITE.
3. Let c, eps be the output of MR2. Put eps3 := 1.
4. Repeat t times: run SQFT3_round(n, c, eps, eps3); if it returns COMPOSITE, stop with COMPOSITE; otherwise put eps3 := eps3'.
5. Return "probably prime".

State carried between rounds: c and eps (fixed), and eps3 (updated). For t = 1 nothing is carried: the round runs with eps3 = 1, so step 9 never applies.

Consequences of the input conditions.

- Step 1 rejects every prime below 200, so the test is defined for n > 200 only (for SQFT: n > 20). The trial-division limits 20 and 200 are used in the proofs of the bounds (section 6).
- After step 1, gcd(n, 6) = 1, as SQFT3_round requires.

### 2.6 The random element z (READ, proof of Theorem 18; details DERIVED)

- The paper's implementation draws z from the nonzero elements of R(n,c) and keeps it when (N(z)/n) is not +1; if (N(z)/n) = 0 a factor of n has been found.
- Written out: draw a and b uniformly in [0, n), not both 0; compute J = Jacobi symbol of b^2 - c a^2 modulo n; if J = +1 draw again; if J = 0 return COMPOSITE; if J = -1 use z = a x + b. For prime n and (c/n) = -1 the norm of a nonzero z is never 0 modulo n, so J = 0 never rejects a prime.
- The error bounds are for z uniform on the set U_-1(n,c) of all z with (N(z)/n) = -1. Half of the units have this property (Lemma 6), so about two draws are needed. Restricting z to a special shape (for example a = 1) is not covered by the proofs.

### 2.7 Why primes pass every round (DERIVED; CHECKED)

For prime n and (c/n) = -1, R(n,c) is the field with n^2 elements, conjugation is the Frobenius map, so step 2 holds. Write z = g^k with a generator g. N(z) = g^(k(n+1)) is a non-residue exactly when k is odd; then z^((n^2-1)/8) is a primitive 8th root of unity, and the four of them are eps, -eps, eps^3, -eps^3. In step 7, eps3' has order 3 in a field, so it is a root of Phi_3, and the only two such roots are eps3 and eps3^(-1).

### 2.8 Optional variants from section 5.2 of the paper (READ)

They do not change the bounds according to the paper; none is needed for t = 1.

- **SQFT_subs**, allowed in the rounds after the first: z is any random unit of R(n,c) (no Jacobi symbol); step 2 unchanged; step 3 accepts all eight values +-1, +-eps, +-eps^2, +-eps^3. The paper states that Proposition 4 also holds for SQFT with this modification, because the first round has already shown that an element of the right 2-power order exists. It says a similar change is possible for SQFT3_round, without writing it out.
- **Caution (DERIVED).** The two changes of SQFT_subs belong together. Keeping the restriction (N(z)/n) = -1 while accepting all eight powers of eps is not covered: the accepting set is then contained in eight cosets of G_{8,1} intersected with U_-1, which only gives 16 |G_{8,1}| / |R(n,c)^*|, twice the bound of Lemma 8. (The extra acceptances need N(z)^((n-1)/2) = 1 although (N(z)/n) = -1. In an exhaustive count over all composite n < 1600 with gcd(n, 6) = 1, two values of c each, the mixed variant stayed within the Proposition 4 bound, ratio at most 1.0, in all 215 anchor classes. So this is a gap in the argument, not a demonstrated failure; scratch computation, not part of `sqft3_A_check.py`.)
- **Skipping the minimum in step 5.** If in some round Phi_3(z^((n^2-1)/3)) = 0 (then i = u), later rounds may replace steps 4 to 9 by the single test that z^((n^2-1)/3) is one of 1, eps3, eps3^(-1). The paper says that for prime n this condition holds with probability 1/3 per round; the correct value is 2/3, the proportion of non-cubes in a cyclic group of order divisible by 3 (DERIVED; CHECKED: the condition held in 14 853 of the 22 272 first rounds on the test primes of 9.2, a fraction of 0.667).
- The paper also states that SQFT_round can be implemented without any inversion in R(n,c).

### 2.9 The whole test for n = 3 (mod 4) and one round, written out (DERIVED from 2.1 to 2.5 and 3.4; CHECKED)

This is the case the project may route here. It is what `sqft3(n, 1, rng, fast=True)` executes.

1. Preconditions: n odd, n > 200. If a prime below 200 divides n: COMPOSITE.
2. alpha := 2^((n-3)/4) mod n. If 2 alpha^2 mod n is neither 1 nor n - 1: COMPOSITE. The ring is Z/n[x]/(x^2 + 1); a ring squaring is (A x + B)^2 = 2AB x + (B - A)(B + A).
3. Draw a, b uniformly in [0, n), not both 0. J := Jacobi symbol of a^2 + b^2 modulo n. If J = +1 draw again; if J = 0: COMPOSITE; if J = -1 put z := a x + b.
4. sigma := +1 if n = 1 (mod 3), else -1. m := n - sigma = 3^u s with 3 not dividing s. delta := m mod 8.
5. T_0 := z^floor(s/8). T := T_0; then for j = 0, ..., u - 1: T := T^3 z^k with k = floor(3 ((3^j s) mod 8)/8), which is 0, 1 or 2.
6. Frobenius check. If sigma = +1: T^8 z^(delta+1) must equal -a x + b. If sigma = -1: T^8 z^delta must equal the element a^2 + b^2 of Z/n. Otherwise COMPOSITE.
7. w := N(T) T^delta z^(delta(delta+2)/8) if sigma = +1; w := conj(T) T^(delta-1) z^(delta(delta-2)/8) if sigma = -1 (for delta = 0: conj(T)^2 / N(T)).
8. If w is not one of the four elements (+-alpha) x + (+-alpha): COMPOSITE. (For c = -1 the set eps, -eps, eps^3, -eps^3 is exactly this set, because eps^3 = 2 alpha^3 (x - 1) and 2 alpha^2 = +-1.)
9. W_0 := T_0^8 z^(s mod 8). V := N(W_0) if sigma = +1; V := conj(W_0)^2 / N(W_0) if sigma = -1.
10. If V = 1: PROBABLY PRIME. Otherwise cube V until 1 appears (at most u cubings), and let E be the last value before 1. If E^2 + E + 1 = 0: PROBABLY PRIME; otherwise COMPOSITE.

For the other classes the ring parameter changes (c = 2 for n = 5 (mod 8); the c chosen by MR2 for n = 1 (mod 8)), and with it the ring squaring, (A x + B)^2 = 2AB x + (B^2 + c A^2), and the norm b^2 - c a^2 used in steps 3 and 6. Step 2 becomes the MR2 branch of 2.1. The targets of step 8 become: for n = 5 (mod 8), +-eps and +-alpha eps with eps = ((1 + alpha)/2) x, that is the four elements a x with a in {+-(1 + alpha)/2, +-(alpha - 1)/2}; for n = 1 (mod 8), the four elements +-alpha and +-alpha^3 of Z/n.

## 3. One long exponentiation per round (Proposition 17 and its proof)

### 3.1 Statement (READ, p. 16)

For z in R(n,c), the following can be done together with log2(n) (1 + o(1)) squarings, o(log2 n) multiplications and O(1) inversions in R(n,c):

- computing z^n;
- checking that z is invertible and that conj(z) = z^n (if one of the two fails, z is called bad);
- computing z^((n^2-1)/8), if z is not bad;
- checking whether z^r = 1, where n^2 - 1 = 3^u r and u = v_3(n^2 - 1), if z is not bad;
- computing z^(3^(i-1) r) for i = min{ j : 1 <= j <= u, z^(3^j r) = 1 }, or proving that the minimum does not exist, if z is not bad.

### 3.2 The identities behind it (READ in the proof, pp. 16 to 17; re-derived and CHECKED)

Everything rests on one fact, valid in R(n,c) for every n, prime or not: **if z^n = conj(z), then every power w of z satisfies w^n = conj(w)**, hence w^(n+1) = N(w), and w^(n-1) = conj(w)/w when z is a unit.

Write m for the one of n - 1, n + 1 that is divisible by 3, so m = 3^u s with 3 not dividing s. Put delta = m mod 8 (delta is 0, 2, 4 or 6) and T = z^((m - delta)/8) = z^floor(m/8).

Case n = 1 (mod 3). Here m = n - 1 and r = s (n + 1).

- z^n = T^8 z^(delta+1). No inversion is needed.
- z^((n^2-1)/8) = N(T) T^delta z^(delta(delta+2)/8).
- z^(3^j r) = N(z^(3^j s)). So all third-root quantities are norms and lie in Z/n.

Case n = 2 (mod 3). Here m = n + 1 and r = s (n - 1).

- z^n = T^8 z^(delta-1); the paper computes z^(-1) once for this (one inversion in R(n,c)).
- z^((n^2-1)/8) = conj(T) T^(delta-1) z^(delta(delta-2)/8).
- z^(3^j r) = conj(w)/w with w = z^(3^j s). In particular z^(3^j r) = 1 exactly when conj(w) = w.

The exponent identities, verified by hand: (n+1+delta)(n-1-delta) + delta(delta+2) = n^2 - 1 and (n+delta-1)(n+1-delta) + delta(delta-2) = n^2 - 1. In the second case the first factor of the product carries a conjugation bar in the source (a rule above "t_{e+1}"); without the bar the exponents do not add up.

### 3.3 The chain of the paper (READ)

The paper wants the cost of the third-root search to be O(sqrt(log n)) operations even when u is large. It chooses integers e, f > 0 and 0 <= g <= f with u = e f + g, all of size O(sqrt(log_3 n)), and computes

- t_0 = z^floor(s/8), t_1 = z^floor(3^g s/8), t_2 = z^floor(3^(f+g) s/8), ..., t_(e+1) = z^floor(3^(ef+g) s/8) = z^floor(m/8) = T.

With tau(j) = max{0, (j-1) f + g}, t_j = z^floor(3^tau(j) s/8). Each step uses Lemma 16 (section 4.1 below). Then:

- t'_j = z^(3^tau(j) s) is obtained from t_j with O(1) operations (DERIVED: t'_j = t_j^8 z^((3^tau(j) s) mod 8)).
- J := the least j in 1..e+1 with z^(3^tau(j) r) = 1; this is tested as conj(t'_j) = t'_j (case n = 2 mod 3) or N(t'_j) = 1 (case n = 1 mod 3).
- Then tau(J-1) <= i - 1 <= tau(J) - 1, and z^(3^(i-1) r) is found by cubing z^(3^tau(J-1) r) at most f - 1 times ("backtracing").

Cost claimed: log2 n + O(e + f) squarings, o(log2 n) + O(e + f) multiplications, O(1) inversions (none for n = 1 mod 3).

### 3.4 The chain used in the reference implementation (DERIVED; CHECKED equal to the literal round)

`sqft3_round_fast` uses the paper's scheme with f = 1, g = 0, e = u, which needs no backtracing:

1. T_0 := z^floor(s/8). This is the only long exponentiation; the exponent has about log2(n) - 3 - 1.585 u bits.
2. For j = 0, ..., u-1: T_(j+1) := T_j^3 z^k with k = floor(3 ((3^j s) mod 8) / 8), which is 0, 1 or 2. Then T_u = T.
3. Frobenius check. For n = 1 (mod 3): T^8 z^(delta+1) = conj(z). For n = 2 (mod 3): T^8 z^delta = N(z), which is equivalent to z^n = conj(z) because z is a unit; this avoids the inversion of z.
4. w := z^((n^2-1)/8) by the formula of 3.2. For n = 2 (mod 3) and delta = 0, conj(T)/T is computed as conj(T)^2 / N(T), one inversion modulo n.
5. Test w against eps, -eps, eps^3, -eps^3.
6. W_0 := z^s = T_0^8 z^(s mod 8). V := z^r = N(W_0) for n = 1 (mod 3), or conj(W_0)^2 / N(W_0) for n = 2 (mod 3).
7. Cube V until it is 1; i is the number of cubings; eps3' is the last value before 1. Then steps 6 to 10 of 2.4.

Cost: one exponentiation with a (log2 n - 3 - 1.585 u)-bit exponent, u cubings (one squaring and one or two multiplications each), and O(1) further operations. For random n the mean of u is 1.5 (DERIVED: P(u >= k) = 3^(1-k)), so the chain is negligible. For special n with large u (n = +-1 modulo a high power of 3) each factor 3 costs about 5 to 8 multiplications modulo n instead of 3.2; that is the case the paper's e, f, g scheme is designed for.

For SQFT (no third roots) the reference function `sqft_round_fast` uses T = z^floor((n-1)/8) and the formulas of the case "n = 1 (mod 3)", which are valid for every n and need no inversion.

**Equivalence.** Because the identities of 3.2 are exact ring identities once step 2 has passed, the one-exponentiation round returns exactly what the literal round returns, for composite n as well. CHECKED on every element of small rings (section 9).

## 4. Statements of the results (READ)

### 4.1 Arithmetic and running time

**Lemma 14** (p. 15; it is Lemma 4 of Damgard-Frandsen). For w = A_w x + B_w and z = A_z x + B_z in R(n,c), the product needs 3 multiplications and O(log c) additions in Z/n:

- m1 = A_z B_w, m2 = B_z A_w,
- z w = (m1 + m2) x + (c A_z + B_z)(A_w + B_w) - c m1 - m2.

For w = z one multiplication is saved because m1 = m2. Written out (DERIVED): with m = A B, z^2 = 2 m x + (c A + B)(A + B) - (c + 1) m, two multiplications modulo n.

**Lemma 15** (p. 15; from Damgard-Frandsen). Let n be an odd composite number that is not a perfect square, pi_-(x, n) the number of primes p <= x with (p/n) = -1, pi(x) the number of primes up to x. Assuming ERH there is a constant c1, independent of n, with pi_-(x, n)/pi(x) > 1/3 for all x >= c1 (log n log log n)^2.

**Fact used for powers** (p. 15): z^a can be computed with ceil(log2 a) squarings and o(log2 a) multiplications.

**Lemma 16** (p. 15). Let R be a ring, z in R, q a constant natural number. For natural numbers a, b, the power z^floor(ab/q) can be computed with log2(a) + O(1) squarings and o(log2 a) multiplications from z^floor(a/q) and z^floor(b/q). Identity used, with ea = a mod q, eb = b mod q, eab = ab mod q:

- z^floor(ab/q) = (z^floor(b/q))^a (z^floor(a/q))^eb z^((ea eb - eab)/q), and 0 <= ea eb - eab < q^2.

**Proposition 17**: see 3.1.

**Theorem 18** (p. 18). Assuming ERH, there are implementations of SQFT and SQFT3 with expected running time equivalent to (2t + 1) log2(n) (1 + o(1)) multiplications in Z/n, where t is the number of rounds.

Accounting in its proof:

- trial division: O(1) multiplications;
- square root of n (when needed): O(log log n) multiplications;
- Jacobi symbols for random c in (2, c1 (log n log log n)^2]: at most 3 expected, O(log log n) multiplications;
- the MR2 exponentiation: log2 n + O(1) squarings and o(log n) multiplications in Z/n;
- the output eps: O(1) additions and multiplications;
- so steps 1 to 4 of SQFT3 cost log n (1 + o(1)) multiplications;
- per round: selection of z with O(1) Jacobi symbols, poly(log log n) multiplications; then Proposition 17 with Lemma 14: log n (2 + o(1)) multiplications in Z/n.

ERH is used for the running time only (existence of a small c). The error bounds are unconditional.

### 4.2 Error bounds for fixed n and c

Definitions (pp. 7, 12). beta_{1,t}(n): probability that SQFT with t rounds accepts the composite n. beta_{1,t}(n, c): the same, conditional on MR2 accepting n with output c; it is 0 if MR2 never outputs c. Likewise beta_{3,t} for SQFT3. Then beta_{.,t}(n) <= max over c with (c/n) = -1 of beta_{.,t}(n, c).

**Proposition 4** (p. 8). beta_{1,t}(n, c) <= beta_1(n, c)^t with

- beta_1(n, c) = 8^(1 - omega) * product over p | n with (c/p) = -1 of p^(2 - 2 v_p(n)) (n/p - 1, p^2 - 1)/(p^2 - 1) * product over p | n with (c/p) = +1 of p^(2 - 2 v_p(n)) (n^2/p^2 - 1, p - 1)/(p - 1)^2.

Ingredients of the proof that an implementation can be checked against:

- Sets: U_nu(n, c) = units z with (N(z)/n) = nu; G_{q,e}(n, c) = units z with conj(z) = z^n and z^((n^2-1)/q) = e.
- One round accepts with probability at most the maximum over eps with eps^4 = -1 of |(G_{8,eps} u G_{8,-eps} u G_{8,eps^3} u G_{8,-eps^3}) n U_-1| / |U_-1| (equation 3).
- Lemma 5 (structure, from Damgard-Frandsen): R(n,c)^* is the product of the R(p^m, c)^*; R(p^m, c)^* = Z_{p^(m-1)} x Z_{p^(m-1)} x R(p, c)^*; R(p, c)^* is cyclic of order p^2 - 1 with conj(z) = z^p if (c/p) = -1, and is Z_{p-1} x Z_{p-1} with conjugation swapping the coordinates if (c/p) = +1.
- Lemma 6: |U_1| = |U_-1| = |R(n,c)^*| / 2.
- Lemma 8: beta_{1,1}(n, c) <= 8 * product over p | n of p^(2 - 2 v_p(n)) |phi_{n,p}(G_{8,1})| / |R(p,c)^*|, where phi_{n,p} is reduction modulo p.
- Lemma 9: the image of G_{q,1} modulo p is cyclic, of order dividing gcd(n/p - 1, p^2 - 1, (n^2-1)/q) if (c/p) = -1 and gcd(p - 1, (n^2-1)/q) if (c/p) = +1.
- Lemma 10: if some G_{8,eps} with eps^4 = -1 is not empty, the image of G_{8,1} modulo p has order dividing gcd(n/p - 1, p^2 - 1)/8 if (c/p) = -1 and gcd(n^2/p^2 - 1, p - 1)/8 if (c/p) = +1.

**Lemma 12** (p. 12). Let S_3 be the 3-Sylow subgroup of G_{1,1}(n, c). Condition on the round having passed steps 1 to 5. Let PR_3(eps3) be the probability that the round then declares n prime (the statement prints "composite"; the proof shows "prime" is meant, see section 7), and PR_31 the probability that it outputs eps3' = 1. Then:

- PR_3 <= 1/|S_3| if Phi_3 has no root in G_{1,1}(n, c) (the proof gives equality);
- PR_3 <= 3^(-omega) (1 + 2^omega) if Phi_3 has a root in G_{1,1}(n, c) and eps3 = 1; in this case also PR_31 <= 3^(-omega);
- PR_3 <= 3^(1 - omega) if Phi_3 has a root in G_{1,1}(n, c) and eps3 is not 1.
- |S_3| = product over p | n of 3^(a_p), with a_p = v_3 of the order of the image of G_{1,1} modulo p.

**Proposition 13** (p. 13). beta_{3,t}(n, c) <= 2^(omega - 1) * beta_3(n, c, 3)^t, where

- beta_3(n, c, kappa) = 24^(1 - omega) * product over p | n with (c/p) = -1 of p^(2 - 2 v_p(n)) (n/p - 1, (p^2-1)/kappa)/((p^2-1)/kappa) * product over p | n with (c/p) = +1 of p^(2 - 2 v_p(n)) kappa (n^2/p^2 - 1, p - 1)/(p - 1)^2.

"One of the following two improvements is possible (but not both)": the factor 2^(omega - 1) may be replaced by 3^(-t), or kappa may be set to 1.

- How the proof assigns them: its case 1 (Phi_3 has no root) gives beta_{3,t} <= 3^(-t) beta_3(n, c, 3)^t; its case 2 (Phi_3 has a root) gives beta_{3,t} <= 2^(omega - 1) beta_3(n, c, 1)^t.
- The proof states the case distinction for roots "in R(n, c)", while Lemma 12 distinguishes roots "in G_{1,1}(n, c)". The case-1 computation is valid whenever Lemma 12 gives PR_3 = 1/|S_3|, so the consistent reading is: improvement one if Phi_3 has no root in G_{1,1}(n, c), improvement two otherwise (DERIVED). Either way beta_{3,t} <= max of the two improved bounds. CHECKED in both forms (section 9).

### 4.3 The worst-case bounds

**Proposition 19** (p. 20). The probability that SQFT declares a composite n prime after t rounds is at most 2^(-12 t).

**Proposition 20** (p. 20). The probability that SQFT3 declares a composite n prime after t rounds is at most 2^4 * 24^(-4t). The paper adds "approximately 2^(4 - 18.36 t)"; the exact exponent is 4 log2(24) = 18.34.

Hypotheses, taken from the algorithms: n > 20 respectively n > 200 and odd; the trial divisions and MR2 are part of the test; z uniform with (N(z)/n) = -1 and independent between rounds.

Numbers: 2^-12 = 2.441e-4. 24^-4 = 1/331776. One round of SQFT3: 16/331776 = 1/20736 = 4.823e-5. Two rounds: 16/331776^2 = 1.45e-10.

**Lemma 24** (p. 28; first proved by Grantham, also in Damgard-Frandsen). For n = p1 p2 p3 with primes 2 <= p1 < p2 < p3: product over i of gcd(n/p_i - 1, p_i^2 - 1)/(p_i^2 - 1) < 1/(p1^2 - 1).

**Table 1** of the paper (p. 4): error as a function of the total effort e, in Miller-Rabin units.

| test | error at effort e | precomputation | per round |
|---|---|---|---|
| Miller-Rabin | 4^(-e) | 0 | 1 |
| Grantham | O(19.8^(-e)) | | 3 |
| Mueller | O(50.8^(-e)) | | 3 |
| EQFTwc | about 256 * 576^(2-e) | about 2 | 2 |
| SQFT | about 64^(1-e) | about 1 | 2 |
| SQFT3 | about 16 * 576^(1-e) | about 1 | 2 |

Consistency (DERIVED): with (e - 1)/2 rounds, 2^(-12 (e-1)/2) = 64^(1-e) and 16 * 24^(-4 (e-1)/2) = 16 * 576^(1-e). So the abstract, Table 1 and Propositions 19 and 20 agree. 19.8 = 7710^(1/3) and 50.8 = 131040^(1/3).

### 4.4 Average case (READ; not needed for the per-input bound)

For random odd k-bit candidates tested until one passes SQFT with t rounds, Table 2 gives lower bounds for -log2 of the error: k = 300: 48, 100, 124, 143, 160 for t = 1..5; k = 400: 57, 118, 146, 169, 189; k = 500: 65, 134, 166, 192, 214; k = 600: 72, 148, 184, 212, 237; k = 1000: 96, 197, 243, 281, 314. The paper states that the same numbers are valid for SQFT3. Section 8 treats incremental search (Table 3).

## 5. Cost model, as the paper counts (READ; the last block is my remark)

- **Unit.** Multiplications in Z/n. Squarings in Z/n are counted as multiplications. One Miller-Rabin test = log2 n such operations.
- **MR2.** One squaring in Z/n per exponent bit, exponent length log2(n) - 2 or - 3; plus o(log n) multiplications by the base (the base is 2 or the small c). Total log2 n (1 + o(1)).
- **A round.** One squaring in R(n,c) per exponent bit, exponent length about log2(n) - 3. One ring squaring = 2 multiplications in Z/n plus O(log c) additions (the products by c and c + 1 and the doublings). Plus o(log2 n) general ring multiplications at 3 multiplications each (windowing), plus O(1) ring inversions and O(1) Jacobi symbols. Total 2 log2 n (1 + o(1)).
- **Whole test.** (2t + 1) log2 n (1 + o(1)). For t = 1: 3 log2 n, the "3 selfridges" of the survey.

Remark (mine, for the benchmark design). The two multiplications of a ring squaring are general multiplications, (c A + B)(A + B) and A B, not squarings. If a modular squaring costs sigma times a modular multiplication, one SQFT3 pass costs (sigma + 2)/sigma Miller-Rabin exponentiations: 3.5 for sigma = 0.8, 4 for sigma = 2/3. The base z of the ring exponentiation is a random full-size element, so there is no short-base saving in the rounds; MR2 has one (base 2, or small c).

## 6. Where the proofs put the worst cases (READ, section 6; evaluation DERIVED)

### 6.1 The general estimate

From Proposition 13, bounding every factor of a prime with (c/p) = -1 by 1, every factor of a prime with (c/p) = +1 by 3/(p - 1), and using p > 200 > 24^(3/2):

- (4): beta_{3,t}(n) <= max over c of 2^(omega - 1) * 24^(t (1 + 2 omega - 3 Omega - nu)), with nu = number of primes p | n with (c/p) = +1.

Since (c/n) = -1: nu is not 0 if Omega is even, and for squarefree n the parities of omega and nu differ.

Evaluating (4) (DERIVED):

| shape of n | nu | bound from (4) | enough for 16 * 24^(-4t)? |
|---|---|---|---|
| p1 p2 | 1 | 2 * 24^(-2t) | no: case 1 below |
| p1 p2 p3 | 2 | 4 * 24^(-4t) | yes |
| p1 p2 p3 | 0 | 4 * 24^(-2t) | no: case 2 below |
| 4 distinct primes | 1 or 3 | at most 8 * 24^(-4t) | yes |
| **5 distinct primes** | **0** | **16 * 24^(-4t)** | **yes, with equality: this is where the constant 2^4 comes from** |
| 5 distinct primes | 2 or 4 | at most 16 * 24^(-6t) | yes |
| 6 or more distinct primes | | 2^(omega-1) * 24^(-t (omega - 1 + nu)), at most 32 * 24^(-6t) for omega = 6 and 64 * 24^(-6t) for omega = 7 | yes |
| p^m, m >= 3 odd | 0 | at most 24^(-6t) | yes |
| not squarefree, omega >= 2 | | at most 2 * 24^(-4t) | yes |

### 6.2 The two cases treated separately

- **Case 1, n = p1 p2 with (c/p1) = -1, (c/p2) = +1.** beta_{3,t}(n, c) <= 2 * 3^t * 24^(-t) * gcd(p1^2 - 1, p2 - 1)^t / ((p1^2 - 1)^t (p2 - 1)^t) <= 2 * 3^t * 24^(-t) / (p1^2 - 1)^t <= 2 * 24^(-4t) for p1 >= 211. The extremal shape is **(p2 - 1) divides (p1^2 - 1) with p1 the smallest admissible prime**. The paper tells the reader to check both improvements of Proposition 13 here. The last step needs p1^2 - 1 >= 3 * 24^3 = 41472, that is p1 >= 204: this is the reason for trial division up to 200.
- **Case 2, n = p1 p2 p3 with all (c/p_i) = -1.** beta_{3,t}(n, c) <= 2 * 3^(2t) * 24^(-2t) * product over i of (gcd(n/p_i - 1, p_i^2 - 1)/(p_i^2 - 1))^t <= 2 * 3^(2t) * 24^(-2t) / (p1^2 - 1)^t by Lemma 24, which is at most 2 * 24^(-4t) for p1 > 200. The extremal shape is **three primes that are all inert in the ring, with each p_i^2 - 1 sharing a large factor with n/p_i - 1** (the quadratic analogue of a three-factor Carmichael number).
- **Case 3, prime powers p^m.** Squares are rejected by MR2, so m >= 3 and (4) suffices.

### 6.3 SQFT

The sketch for Proposition 19 runs the same way from Proposition 4 with 8 in place of 24 and p >= 23 > 8^(3/2):

- n = p1 p2 with (c/p1) = -1, (c/p2) = +1: beta_{1,t}(n, c) <= 8^(-t) gcd(p1^2 - 1, p2 - 1)^t / ((p1^2 - 1)^t (p2 - 1)^t) <= 8^(-t)/(p1^2 - 1)^t <= 2^(-12t) for p1 >= 23. With p1 = 23 the middle term is 1/4224 against the bound 1/4096, so this case is nearly tight in the formula, and it is the reason for trial division up to 20.
- The display of the general estimate in the sketch carries a factor 2^(omega - 1) that Proposition 4 does not contain. With that factor the display would not give 2^(-12t) for five inert primes; without it the argument goes through (DERIVED). I read this as a slip in the paper, not as a misreading: the glyphs are unambiguous.

### 6.4 What this means for a validation (DERIVED; the numbers are CHECKED in section 9)

- The constant 16 * 24^(-4t) is reached only by the crude estimate for products of five primes that are all inert, each satisfying p^2 - 1 | n/p - 1. No such number is exhibited in the paper.
- **Two primes, q inert and p split.** By Proposition 4 one round accepts with probability at most gcd(p - 1, q^2 - 1)^2 / (8 (q^2 - 1)(p - 1)^2) <= 1/(8 (q^2 - 1)). Equality needs (p - 1) | (q^2 - 1), the same power of 2 in p - 1 and q^2 - 1, an anchor for which all four admissible values occur, and, for SQFT3, that 3 does not divide p - 1 (then the third-root test is vacuous). So:
  - SQFT (q >= 23): the formula allows 1/4224 for q = 23, but the conditions then force p = 17, which is below the trial-division limit (16 must divide p - 1 and p - 1 must divide 528). The largest value that occurs is 1/6720 = 1.488e-4, at 1189 = 29 * 41 and 8149 = 29 * 281. This is the maximum over all products of two primes in [23, 1500] and of three primes in [23, 160], every admissible sign pattern and every anchor class (certified in 9.5).
  - SQFT3 (q >= 211): at most 1/356160 = 2.808e-6, attained at 59291 = 211 * 281 and 626459 = 211 * 2969. This is a factor 17 below the proved 4.82e-5. It is the maximum over the searched range of 9.5 (two primes, the smaller in [211, 600]; three primes in [211, 420]), certified there.
- **With MR2 included** the composite must also be a pseudoprime of the MR2 kind. Largest exact acceptance probabilities found among the candidates on which MR2 passes (for the least c of each sign pattern): SQFT, one round: 1/26880 = 3.72e-5 at 3277 = 29 * 113; SQFT3, one round: 7220/5452081920 = 1.324e-6 at 104653 = 229 * 457. These are the largest values found, not certified maxima.
- Shapes to target, in this order: (a) q p with p - 1 | q^2 - 1, equal powers of 2 in p - 1 and q^2 - 1, q just above the trial-division limit, q inert and p split; (b) p1 p2 p3 all inert with large gcd(n/p_i - 1, p_i^2 - 1); (c) p1 p2 p3 with one inert and two split primes, p - 1 | n^2 - 1 for the split ones; (d) products of five or more inert primes; (e) all of these with MR2 passing.
- Which primes are inert is fixed by MR2: for n = 3 (mod 4), c = -1, so p is inert exactly when p = 3 (mod 4); for n = 5 (mod 8), c = 2, so p is inert exactly when p = 3 or 5 (mod 8); for n = 1 (mod 8) it depends on the c chosen, and every pattern with an odd number of inert prime factors (counted with multiplicity) can occur.

## 7. Uncertain readings, and slips that are in the source

### 7.1 Limits of the extraction (each resolved, with the alternative)

1. **Conjugation bars.** A bar over a single letter is an accent glyph and was read directly. A bar over a group is a rule; it was assigned to the glyphs lying under it by coordinates. This matters in five formulas on pp. 16 to 17: the bar over the first t_{e+1} in the formula for z^((n^2-1)/8) (case n = 2 mod 3); "conj(z^s) = z^s"; "conj(z^s) = z^(ns) = z^(r+s)"; "conj(z^(3^tau(j) s)) = z^(3^tau(j) s)"; and conj(t'_{J-1}) (t'_{J-1})^(-1). Alternative: no bar. Then the exponent identities fail, and the formulas do not reproduce the literal powers. Resolved by the exponent arithmetic of 3.2 and CHECKED numerically.
2. **The fraction in eps for n = 5 (mod 8).** Numerator "1 + alpha", denominator "2", then x on the baseline to the right of the bar. Alternative: (1 + alpha)/(2x). Only ((1 + alpha)/2) x gives eps^4 = -1. CHECKED.
3. **"Not equal" and "not in".** Typeset as a negation slash over "=" or over the membership sign; read as such from the character codes. No alternative fits the algorithms.
4. **Stacked sub- and superscripts**, for example eps3^(+-1), eps3' and p_i^2 - 1: the attachment is by position. Read as (eps3)^(+-1), (eps3)', (p_i)^2 - 1.
5. **Exponents in Table 1** ("2 - t", "1 - t"; in that table t is the effort, called e in 4.3): all three glyphs are raised; read as 576^(2-t), 64^(1-t), 576^(1-t). The alternative 576^2 - t makes no sense and contradicts the introduction, which gives 256 * 576^(-2t) for t rounds of EQFTwc.
6. **Numerators and denominators** of the displayed fractions in Propositions 4 and 13 and in section 6 were paired with their bars by coordinates. The pairing is confirmed by Lemmas 8 to 10 (Proposition 4) and by the estimate (4) (Proposition 13).
7. **Glyph identity rests on the font tables**, not on a picture. A wrong table would show up as nonsense text; none was seen. Variant letter shapes (the two forms of epsilon, for instance) cannot be told apart and do not matter.
8. **Large delimiters, braces of case distinctions and table rules** were not reconstructed as graphics; the case lists of Lemmas 9, 10 and 12 were read from the row positions.

### 7.2 Slips and gaps that are in the paper itself (READ as printed; judgement mine)

1. Lemma 12 defines PR_3 as the probability that the round "declares n composite"; its proof computes the probability of declaring n prime. The algorithm name is misspelt there ("SQWT3"), "Phi(z)" lacks the index 3, and "PR_3(eps)" should have the argument eps3.
2. Proof of Proposition 13: "PR_X", described as the probability of declaring n composite in any of the following t - 1 tests, is used as the probability of acceptance in all of them; "beta(n, c)" there is beta_{1,1}(n, c). The case distinction says "root in R(n, c)" where Lemma 12 says "root in G_{1,1}(n, c)" (see 4.2).
3. Proof of Lemma 12: the claim that a fixed root z0 is produced with probability at most 3^(-omega) is not exact when all cyclic factors of S_3 have order at least 9. The proof counts only the y of order 3^a, a = min over p of a_p, and omits the y of smaller order 3^i whose 3^(i-1)-th power is z0. The exact value (DERIVED) is (3^(a omega) - 1)/((3^omega - 1) |S_3|); for n = 1387 = 19 * 73, c = -1 (a_p = 2, 2) it is 10/81 > 1/9. The three bounds stated in the lemma still hold (DERIVED). With X = 3^omega and G = (X^a - 1)/(X - 1), the exact values are PR_3(1) = (1 + 2^omega G)/|S_3|, PR_31 = 1/|S_3| and PR_3(eps3 != 1) = (1 + 2G)/|S_3|. With |S_3| >= X^a, the bounds follow from (X - 1 - 2^omega) >= 0 and (X - 3) >= 0. The step of the proof of Proposition 13 that uses the claim, bounding PR_3(1) - PR_31 by 2^omega 3^(-omega), is repaired the same way: 2^(omega-1) PR_31 + (PR_3(1) - PR_31) <= 2^(omega-1) 3^(1-omega) holds with the exact values, so Proposition 13 stands. CHECKED: the exact formulas agree with the exact counts in every anchor class of 9.5 (575 class evaluations, 271 with a root of Phi_3, 40 with a >= 2), and no bound of Lemma 12 or Proposition 13 is exceeded.
4. Sketch for Proposition 19: spurious factor 2^(omega - 1) (see 6.3).
5. Proposition 20: "18.36" for 4 log2 24 = 18.34.
6. Proof of Proposition 17, case n = 1 (mod 3): "n + o(n) squarings and o(n) multiplications" must be log2 n + o(log n).
7. Section 5.2 writes "EFTCwc" for EQFTwc. The reference list gives the Damgard-Frandsen report as BRICS RS-03-8; the survey read it as RS-03-9. Table 1 uses Mueller's preliminary figure 131040.
8. The trial-division limit is "p < 200" in the algorithm and "p1 >= 211" in the proof; these agree, 211 being the first prime above 200.
9. Section 5.2 gives 1/3 for the probability that Phi_3(z^((n^2-1)/3)) = 0 for prime n; it is 2/3 (see 2.8). The glyphs "1/3" are unambiguous.
10. MR2 for n = 3 (mod 4) accepts both signs of 2 alpha^2, although for a prime the sign is determined by n modulo 8 (it equals (2/n)). This is how the algorithm is printed; requiring the right sign would be a harmless strengthening, but it is not the published test.

### 7.3 Left open by the paper (an implementation must decide)

- the constant c1 and the exact law of the "small random" c (irrelevant for the bound, see 2.1);
- how z is sampled and what to do when the norm is not coprime to n (2.6 gives the paper's hint, written out);
- the choice of e, f, g and all details of the chain (3.3; the reference uses 3.4);
- how the O(1) inversions are done;
- the SQFT3 analogue of SQFT_subs.

## 8. Remarks for the implementer (mine)

- **Scope of the 4.82e-5 claim.** One round of SQFT3 as in 2.5, including trial division by all primes below 200 and MR2 with its square test, z uniform on U_-1. The bound is for odd n > 200.
- **Do not weaken step 8 or the anchor test.** Accepting all eight powers of eps is allowed only from the second round on, and only together with dropping the Jacobi restriction on z (2.8). Accepting any element of order 3 instead of a root of Phi_3 voids Lemma 12.
- **For n = 3 (mod 4)** (the class the project may route here): c = -1, the ring is Z/n[i], MR2 is the power 2^((n-3)/4), and a ring squaring is (A x + B)^2 = 2AB x + (B - A)(B + A): two multiplications, no multiplication by c.
- **The check "z is a unit"** is implied by (N(z)/n) = -1.
- **Order of the checks in the fast round.** The identities of 3.2 presuppose z^n = conj(z); test that first.

## 9. Tests of this reading (`sqft3_A_check.py`)

All numbers below come from the resumed run of 27 Nov 2026, with the final version of the script. It uses Python 3 integers; numpy only pre-filters in the exhaustive mode, and every accepted element is judged again by the plain-integer rounds. Each job ran on one thread, at a machine load of 80 to 150. The logs stayed in the session scratch folder; the numbers are copied from them. Every mode is deterministic for its default seed. The code contains no person's name: the quadratic-residue symbol is the function `jsym`.

### 9.1 What the script implements

| function | what it is |
|---|---|
| `mr2` | MR2 of 2.1. For n = 1 (mod 8) the choice of c is a parameter: `pick_c_smallest` (least odd prime with (c/n) = -1) or `pick_c_random` (uniform in 2 < c <= max(64, 4 b^2), b the bit length of n, until (c/n) = -1) |
| `sample_z` | the sampling of z in 2.6 |
| `sqft_round_def`, `sqft3_round_def` | SQFT_round and SQFT3_round literally, every power computed as a power (2.2, 2.4) |
| `sqft_round_fast`, `sqft3_round_fast` | the one-exponentiation rounds of 3.4 |
| `sqft`, `sqft3` | the complete tests of 2.3 and 2.5 |
| `sqft_subs_def` | SQFT_subs of 2.8 |
| `formula_beta1`, `formula_beta3`, `bound13` | the right-hand sides of Proposition 4 and of Proposition 13 with both improvements |
| `check_lemma12` | the exact values of 7.2 item 3 and the bounds of Lemma 12 |

### 9.2 Test (i): every prime is accepted in every round

`python3 sqft3_A_check.py primes` (913 s).

- **22 272 primes**: 14 for every pair (bit size, class modulo 24), for every bit size from 20 to 200 and every class 1, 5, 7, 11, 13, 17, 19, 23 (20 272 primes). Plus 2 000 primes of the form k 2^a 3^b +- 1, with high powers of 2 and 3 in n^2 - 1 (largest v_3(n^2 - 1) = 44, so up to 44 cubings in a chain).
- By class: 1: 3479, 5: 2543, 7: 2557, 11: 2553, 13: 2560, 17: 2559, 19: 2541, 23: 3480. Classes 1 and 23 hold most of the stress primes.
- Primality of the test numbers:
  - 5 040 below 2^64, where sympy's isprime is deterministic according to its documentation (sympy 1.14.0, docstring read locally);
  - 7 616 proved by an N - 1 certificate (a proved prime factor q > sqrt(n) of n - 1 and a witness);
  - 7 616 probable primes only (sympy's strong probable-prime combination, which no known composite passes);
  - of the 2 000 stress primes, 817 proved.
- **Every prime passed MR2**, with (c/n) = -1 and eps^4 = -1. For n = 1 (mod 8), two primes in three used the least c and one in three a random c.
- **Every prime was accepted in every round** by each of the following:
  - the literal SQFT3 round: 66 816 rounds, 3 per prime, with eps3 carried;
  - the one-exponentiation round on the same z, which gave the same eps3' every time;
  - the literal and the fast SQFT round on the same z;
  - one SQFT_subs round with a fresh unit per round;
  - 89 088 complete one-round runs of SQFT3 and SQFT, literal and fast, 4 per prime.
- In 21 760 rounds a third root of unity was learned: eps3 went from 1 to a root of Phi_3.
- Phi_3(z^((n^2-1)/3)) = 0 held in 14 853 of 22 272 first rounds (0.667), not 1/3 (see 2.8).

No prime was rejected by any variant. This confirms, as far as primes can, the reading of all three branches of MR2, of the target set {+-eps, +-eps^3}, of the third-root steps 4 to 10, and of the identities of 3.2.

### 9.3 Test (ii): random composites without prime factors below 200

`python3 sqft3_A_check.py composites` (465 s). Each n is a product of 2 or 3 distinct primes drawn from a pool of 24 random primes per bit size from 8 to 100 bits, all > 200, with n of at most 200 bits. Each trial ran two rounds of SQFT3, literal in half of the trials and fast in the other half. The ring statistic in the last rows does not depend on MR2: one random z in the ring that MR2 would use.

| | products of 2 primes | products of 3 primes |
|---|---|---|
| trials | 200 000 | 200 000 |
| passed MR2 | 2 (rate 1.0e-5) | 0 |
| accepted after round 1 | 0 | 0 |
| accepted after round 2 | 0 | 0 |
| one random z with z^n = conj(z) | 0 | 0 |
| random z whose norm is not coprime to n (factor found) | 64 | 159 |

The observed acceptance rate is 0 in both groups; the 95 % upper confidence limit is 1.5e-5 per trial for each group. Random products of large primes are far from the worst case. The informative tests are the exact ones of 9.5.

### 9.4 The one-exponentiation round equals the literal round

- `equiv` (42 s). All 27 rings R(n,c) with composite n < 200, gcd(n, 6) = 1, and n = 385, 455, 481, with every admissible c (two for n = 1 mod 8). All 558 732 elements with (N(z)/n) = -1 went through both rounds; 588 of them satisfy z^n = conj(z), and both rounds reject all the others. On those 588, literal and fast rounds give identical outputs, for every anchor class that occurs and a dummy anchor, with eps3 = 1 and with every learned root of Phi_3 (132 accepting evaluations).
- `equivlift` (480 s). n = 3277, 8149, 59291, 104653, all sign patterns. Every solution of z^n = conj(z) with (N(z)/n) = -1 was assembled from the local solutions, and both rounds were run for every accepting anchor class, with eps3 = 1 and up to two learned roots. Result: 1 567 488 evaluations, 103 520 of them accepting, all identical between the two rounds. The acceptance counts equal those of the Chinese-remainder method.

### 9.5 Exact acceptance probabilities against the paper's statements

**Method.** For a ring R(n,c) and an anchor class {eps, -eps, eps^3, -eps^3}, the exact acceptance probability of a round is the number of z in U_-1 that the literal round accepts, divided by |U_-1|. Two rounds are counted exactly too, over all first-round outcomes eps3'. Two methods compute it:

- (a) enumeration of all n^2 elements, mode `exhaust`, for n < 2^20;
- (b) for squarefree n, the Chinese remainder theorem applied to the lists of local solutions of z^n = conj(z) in each R(p,c), mode `families`.

Three checks tie the methods together:

- `crtcheck` (49 s): the local lists of (b) agree with brute force in 315 cases (p < 90), and (b) agrees with (a) in 59 rings and 36 anchor classes;
- the leading rows of each table were recounted by lifting every global solution and judging it with the literal rounds (identical);
- `equivlift` (9.4).

Every anchor class with a nonzero acceptance set is examined, not only the class that MR2 outputs: the propositions bound every fixed (n, c) and anchor.

**Comparison with Propositions 4 and 13** (exact value divided by bound; for Proposition 13, by the larger of the two improved bounds):

| set | rings | anchor classes | Prop. 4 | Prop. 13, t = 1 | Prop. 13, t = 2 | violations |
|---|---|---|---|---|---|---|
| exhaust: all composite n < 1600 with gcd(n, 6) = 1 (311 s) | 335 | 215 | 1.000000 | 1.000000 | 1.000000 | 0 |
| exhaust: n = 2047, 2231, 2701, 3277, 3827, 3869, 4633 (118 s) | 8 | 24 | 1.000000 | 1.000000 | 1.000000 | 0 |
| families A: 2 primes in [23, 1500], 3 primes in [23, 160] | 51 | 84 | 1.000000 | 1.000000 | 1.000000 | 0 |
| families A2: candidates of A on which MR2 passes | 32 | 76 | 1.000000 | 1.000000 | 1.000000 | 0 |
| families B: 2 primes, the smaller in [211, 600], the larger up to 20000 or of the form (p1^2 - 1)/k + 1; 3 primes in [211, 420] | 52 | 64 | 1.000000 | 1.000000 | 1.000000 | 0 |
| families C: the candidates of B on which MR2 passes (33 of 144 166) | 48 | 112 | 1.000000 | 1.000000 | 1.000000 | 0 |

`families` ran 342 s in all. A ratio of 1.000000 means that the bound for fixed (n, c) is attained exactly. It happens first at n = 85 = 5 * 17, c = 2, and in the shapes of 6.4.

Also checked in every set, and never violated:

- the case-wise form of Proposition 13: improvement one when Phi_3 has no root in G_{1,1}, improvement two otherwise;
- Proposition 4 for a later round run as SQFT_subs: exhaust sets, ratio at most 1.000000;
- Lemma 6: |U_1| = |U_-1| = |R(n,c)^*|/2, no failure;
- Lemma 12, directly. In all 575 class evaluations, the exact PR_3(1), PR_31 and PR_3(eps3 != 1) equal the formulas of 7.2 item 3, and the lemma's bounds hold. In all 40 classes with a >= 2 the proof's per-root claim fails, as derived, with P(eps3' = z0) = 10/81 > 1/9 in every example (n = 1387, 2701, 665281, 973241, 6488549).

**Propositions 19 and 20**, where their trial-division hypotheses hold:

| test | domain | largest exact probability, any anchor class | largest exact probability, anchor output by MR2 | bound |
|---|---|---|---|---|
| SQFT, one round | no prime factor < 23 | 1/6720 = 1.4881e-4 at 1189 = 29 * 41 and 8149 = 29 * 281, c = 2 (MR2 rejects both) | 1/26880 = 3.7202e-5 at 3277 = 29 * 113, c = 2 | 2^-12 = 2.4414e-4 |
| SQFT3, one round | no prime factor < 211 | 1/356160 = 2.8077e-6 at 59291 = 211 * 281 and 626459 = 211 * 2969, c = -1 (MR2 rejects both) | 7220/5452081920 = 1.3243e-6 at 104653 = 229 * 457, c = 2 | 16/331776 = 4.8225e-5 |
| SQFT3, two rounds | no prime factor < 211 | 7.8833e-12 at 626459 | 1.1925e-12 at 104653 | 16/331776^2 = 1.4536e-10 |

**Certification of the maxima.**

- In A, the 40 values of n with the largest Proposition 4 values were examined. The next candidate's Proposition 4 value, 3.5920e-5, is below 1/6720. Since no exact value exceeds its bound, 1/6720 is the maximum over all 39 577 pairs (n, sign pattern) of A.
- In B, the 40 values of n with the largest Proposition 13 values were examined. The next value, 1.7275e-6, is below 1/356160, so 1/356160 is the maximum over all 183 445 pairs of B.
- The values for the anchor output by MR2 are the largest found, not certified maxima. For n = 1 (mod 8) the search used only the least c of each sign pattern.

The worst cases reach the bound for fixed (n, c) exactly, but stay below the constants of Propositions 19 and 20. For SQFT the largest value is 1/6720 against 1/4096, a factor 1.64; the formula's 1/4224 at p1 = 23 would need p = 17, which trial division removes (6.4). For SQFT3 it is 1/356160 against 1/20736, a factor 17.2. The constant 16 * 24^(-4t) itself comes from the general estimate (4) for five inert primes, a shape outside the searched ranges.

### 9.6 Monte Carlo

- `families`, part D: n = 8149, c = 2, the anchor class with the largest SQFT probability, 300 000 random z for each round type. SQFT round: 40 acceptances; SQFT3 round: 40 acceptances. The exact value 1/6720 predicts 44.6 +- 6.7.
- `mc n=3277 runs=1000000` (53 s): the complete algorithm on 3277 = 29 * 113. MR2 runs in every run (c = 2; it passes), then one round with a fresh z. Trial division is skipped, since 29 < 200. SQFT round and SQFT3 round, on the same z: 36 acceptances each in 10^6 runs, where the exact value 3.7202e-5 predicts 37.2 +- 6.1. Two SQFT3 rounds: 0 acceptances, predicted 0.0014.

### 9.7 Test vectors

`python3 sqft3_A_check.py vectors` (12 s). For one prime of each class modulo 24, one SQFT3 round with eps3 = 1 and z = x + b, b the least integer >= 2 with (N(z)/n) = -1. This z is fixed only to make the vectors reproducible; the bound needs uniform z. Elements are written (a, b) for a x + b. alpha is the MR2 power of 2.1, u = v_3(n^2 - 1), i is the minimum of step 5, and eps3' the output.

| n | n mod 24 | c | alpha | eps | z | w = z^((n^2-1)/8) | w is | u | i | eps3' |
|---|---|---|---|---|---|---|---|---|---|---|
| 241 | 1 | 7 | 30 | (0, 30) | (1, 7) | (0, 211) | -eps | 1 | 1 | (0, 15) |
| 269 | 5 | 2 | 187 | (94, 0) | (1, 2) | (94, 0) | eps | 3 | 1 | (43, 134) |
| 223 | 7 | -1 | 119 | (119, 119) | (1, 2) | (119, 104) | eps^3 | 1 | 1 | (0, 39) |
| 251 | 11 | -1 | 80 | (80, 80) | (1, 3) | (80, 171) | -eps^3 | 2 | 2 | (38, 125) |
| 229 | 13 | 2 | 122 | (176, 0) | (1, 2) | (176, 0) | eps | 1 | 0 | (0, 1) |
| 257 | 17 | 3 | 64 | (0, 64) | (1, 3) | (0, 64) | eps | 1 | 1 | (249, 128) |
| 211 | 19 | -1 | 59 | (59, 59) | (1, 3) | (59, 59) | eps | 1 | 1 | (0, 196) |
| 239 | 23 | -1 | 169 | (169, 169) | (1, 5) | (169, 70) | eps^3 | 1 | 0 | (0, 1) |

The table was recomputed by an independent scratch program, with schoolbook polynomial arithmetic, right-to-left powering and sympy's symbol, and agrees in every entry. The mode also prints two-round traces with random z for the least prime above 10^18 in each class.

It also prints composites:

- MR2 rejects 47053 = 211 * 223 and 2035153 = 1009 * 2017.
- MR2 passes 2047 = 23 * 89 (c = -1, alpha = 32), but no z is accepted.
- 104653 = 229 * 457 passes MR2 (c = 2, eps = 512 x), and 7220 of its 5 452 081 920 admissible z pass one SQFT3 round. Among them is z = x itself.

DERIVED: once MR2 has passed and n = 1 or 5 (mod 8), z = x is admissible and passes step 2. Its norm -c has symbol (-1/n)(c/n) = -1, and x^n = c^((n-1)/2) x = -x, by the check of MR2. (For n = 3 (mod 4), x has norm 1 and is not admissible.) So a fixed z, or a z of a special shape, must never replace the uniform choice.

### 9.8 How to rerun

`python3 sqft3_A_check.py MODE [key=value ...]`, with MODE one of:

- selftest (2 s)
- primes (15 min)
- composites (8 min)
- equiv (1 min)
- crtcheck (1 min)
- `exhaust max=1600` (5 min)
- `exhaust min=25 max=26 extra=2047,2231,2701,3277,3827,3869,4633` (2 min)
- families (6 min)
- equivlift (8 min)
- vectors (12 s)
- `mc n=3277 runs=1000000` (1 min)

The times are wall-clock times on the loaded machine. Every mode prints a final line `RESULT mode: PASS` (or DONE, for modes without a pass criterion); any violation is listed above that line.
