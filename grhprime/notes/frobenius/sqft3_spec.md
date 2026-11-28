# SQFT and SQFT3: specification for implementation

27 Nov 2026. This is the single authoritative specification of the two tests of M. Seysen, "A simplified quadratic Frobenius primality test", IACR ePrint 2005/462 (https://eprint.iacr.org/2005/462), for the optimized baselines of the project. It merges two independent readings (`sqft3_reading_A.md`, `sqft3_reading_B.md`) and my own look at the source, and it records how every difference was resolved.

Files in this folder that belong to it:

| file | content |
|---|---|
| `sqft3_spec.md` | this specification |
| `sqft3_ref.py` | reference implementation, Python integers, clarity first; every power is computed as a power |
| `sqft3_fast.c` | optimized evaluation with GMP (one long exponentiation per round, REDC-form arithmetic); same decisions |
| `sqft3_test.py` | test drivers (enumeration check of the formulas, agreement inputs, family screening, Monte Carlo campaign, test vectors) |
| `sqft3_vectors.jsonl` | test vectors for a differential test of the Rust implementation (section 9) |
| `sqft3_test_log.txt` | raw summaries of every test run quoted in section 8 |

Build: `cc -O2 -o sqft3_fast sqft3_fast.c $(pkg-config --cflags --libs gmp)`. Run `./sqft3_fast` without arguments for the list of modes; `python3 sqft3_ref.py selftest`; `python3 sqft3_test.py --bin ./sqft3_fast MODE ...`.

**Summary.**

- The two readings agree on every step of MR2, SQFT_round, SQFT3_round (with the chain for the prime 3) and the drivers. Their differences (section 1) are notation, the unstated law of c, and the handling of a zero symbol; all are resolved, by the paper's text where I could read it and by mathematics otherwise. I re-read the algorithm pages of the paper myself, at glyph level (no rendered page could be obtained).
- Normative algorithm: section 3. Evaluation with one long exponentiation per round: section 4. Stated bounds and hypotheses: section 5 (one SQFT3 round: 16/331776 = 4.82e-5 for every odd composite n > 200; SQFT: 2^-12 per round).
- Validation (section 8): 53 128 primes of 20 to 600 bits, all classes modulo 24, all accepted by both implementations with identical traces; about 168 000 inputs on which the Python reference and the C program agree exactly, and 27 000 round inputs on which three independent transcriptions (this reference and the two readings' scripts) agree; exact formulas confirmed by full enumeration of 276 rings; 164 137 structured composites (n, c) screened exactly, largest one-round acceptance 2.81e-6 = 1/356160 (17 times below the SQFT3 bound); a Monte Carlo campaign of 1.76e8 samples on 71 targets plus 2e6 random products finds no rate near either bound, and resolves SQFT's closest approach (0.61 of 2^-12 at n = 1189) clearly.
- Timing (section 10): one complete SQFT3 decision with t = 1 costs 3.3 to 4.1 full-width powerings x^((n-1)/2) mod n at 1024 to 4096 bits.
- Caveats (section 11): the bounds rest on the paper's proofs (not refereed as far as known); the shapes where they are tight (five inert primes with p^2 - 1 | n/p - 1) are not known to exist and could not be tested.

Labels used below: **[PAPER]** read in the paper; **[PATENT]** read in the patent DE 10 2004 044 453 A1 by reading B; **[DERIVED]** my own mathematics (proof sketched here); **[CHECKED]** confirmed numerically (section 8); **[DESIGN]** an implementation choice of this specification, not from the paper; **UNVERIFIED** statement from memory.

## 0. Sources and what each statement rests on

- **Reading A** read the paper itself: the PostScript file https://eprint.iacr.org/2005/462.ps (404 022 bytes, 31 pages), interpreted in memory at glyph level (positions, fonts, rules), nothing saved.
- **Reading B** could not read the paper (the PDF answers HTTP 403 with a bot challenge, and the browser pane turns PDF files into downloads). It read the author's patent application DE 10 2004 044 453 A1 (filed Sep 2004) on Google Patents, including all 45 formula and pseudocode images at native resolution. The patent contains MR2, SQFT_RND, SQFT, SQFT3_RND and SQFT3 as pseudocode with the same constants, and no proofs.
- **My own look at the source.** I could not render pages: the PDF is behind the bot challenge (not touched), and no PostScript renderer (ghostscript or similar) is installed. I re-read the PostScript file in memory with reading A's glyph interpreter (I reviewed its code; it reads standard input and prints text with sub- and superscript positions, it writes nothing). The fetch returned HTTP 200 and 404 022 bytes. I read pages 5 to 7 in full (Definitions 1 to 3, MR2, SQFT_round, SQFT) and pages 11 and 12 in full (SQFT3_round, SQFT3, Definition 11, Lemma 12), and on pages 15 to 20 the statements I needed (Lemma 15 and the size of c, Proposition 17, Theorem 18 and the bullets of its proof, the remarks of section 5.2, Propositions 19 and 20 and the first estimates of their proof). Everything in section 3 below agrees with what I read there, with reading A, and with the patent as read by B. This is extracted text with glyph positions, not a rendering; I say so in section 11.

## 1. The two readings compared, step by step

Both readings describe the same algorithms. The table lists every difference I found and how it is resolved.

| step | reading A (paper, glyph level) | reading B (patent, page images) | resolution |
|---|---|---|---|
| source | the paper | the patent (15 months earlier); the paper not read | both sources agree on every step; my own reading of the paper's algorithm pages agrees too |
| element notation | `a x + b`, pair (a, b) | `a + b x`, pair (a, b) | notation only. This specification writes (e0, e1) = e0 + e1 x |
| conjugation, norm | conj(ax + b) = b - ax, N = b^2 - c a^2 [PAPER, Def. 2, also read by me] | the patent's definition line is garbled OCR; read as conjugation from the images | same map x -> -x; the paper's definition is unambiguous |
| MR2, n = 3 (mod 4) | alpha = 2^((n-3)/4), accept if 2 alpha^2 = +1 or -1, c = -1, eps = alpha + alpha x | same | identical. Both accept both signs. A calls requiring the sign (2/n) a harmless strengthening; B shows that with the wrong sign no round can accept. I prove B's claim in 3.2, so the verdict is the same either way; the specification keeps the printed test |
| MR2, n = 5 (mod 8) | alpha = 2^((n-1)/4), accept if alpha^2 = -1, c = 2, eps = ((1 + alpha)/2) x | same, written (1/2 + alpha/2) x | identical. Only this reading of the fraction gives eps^4 = -1 |
| MR2, n = 1 (mod 8) | reject squares; "small random c" with (c/n) = -1, drawn among 2 < c <= c1 (log n log log n)^2 [PAPER, proof of Theorem 18; read by me]; alpha = c^((n-1)/8); accept if alpha^4 = -1; eps = alpha | same; range of c not stated in the patent (B's script draws from [2, 2^16)) | the law of c does not enter the bound, which is stated for every fixed c and maximized over c (Definitions 3 and 11, read by me). The specification fixes a rule (3.2) |
| (c/n) = 0 for a candidate c | A's script returns composite | B's note: composite | composite (then 1 < gcd(c, n) < n because c < n) |
| sampling z | draw z != 0, redraw while (N(z)/n) = +1, composite if 0 [PAPER, proof of Theorem 18; read by me] | z uniform with (N(z)/n) = -1 [PATENT: "random"]; B's script redraws when the symbol is 0 | same distribution of the z that is used. The rule "0 means composite" is the paper's; it never fires for a prime and can only lower the acceptance of a composite. Adopted |
| SQFT round, steps 1 to 4 | as in 3.4 | identical | none |
| SQFT3 round, steps 4 to 10 (the chain for the prime 3) | as in 3.5 | identical | none (two independent sources). B's earlier fixed-exponent reconstruction is superseded, as B says |
| drivers | trial division p < 20 and n > 20 (SQFT); p < 200 and odd n > 200 (SQFT3); state eps3 carried | identical | none |
| bounds | Propositions 19 and 20 with numbers and proofs; per-(n, c) Propositions 4 and 13; Lemma 12 | the same constants, unnumbered, no proofs | identical constants; the paper's statements are used (section 5) |
| cost | Theorem 18 (ERH used only for the expected number of symbols to find c), Lemma 14 (3 and 2 multiplications), Proposition 17 | the same statements, ERH not mentioned | identical; the paper is followed |
| one long exponentiation per round | the paper's chain with e, f, g and backtracking; A's reference uses f = 1 | the patent's chain, same structure; B's reference uses two long powers | the same identities in both; the specification uses f = 1 (section 4) and says when the paper's chain matters |
| exact acceptance probabilities | Lemma 12 made exact; Propositions 4 and 13 attained exactly in many classes | the closed formula P8 3^(-B) (1 + 2^w S) | the same formulas in two notations; I re-derived them (section 6) and checked them by full enumeration |
| worst cases found | 1/6720 at 1189 = 29 * 41 (SQFT); 1/356160 at 59291 = 211 * 281 (SQFT3); 104653: 7220/5452081920 | same values; 104653: 1/755136 | identical numbers (5452081920/7220 = 755136) |
| eps^n = conj(eps) after MR2 | not stated | stated "whenever MR2 accepts" | true except for n = 3 (mod 4) with the wrong sign, where eps^n = -conj(eps) and nothing is accepted (3.2); B's section 3.1 covers that case |
| slips in the source | Lemma 12 says "composite" for "prime"; the sketch of Proposition 19 carries a spurious 2^(omega-1); "18.36" for 18.34; section 5.2 says 1/3 where 2/3 is right | the patent's "18,36" | none of them touches the algorithm. I checked the 1/3: for prime n, z^((n^2-1)/3) is uniform on the cube roots of 1, so Phi_3 vanishes on it with probability 2/3 |
| optional variants | SQFT_subs, the shortcut for i, a caution not to mix them | the same two, not recommended | not part of this specification (3.8) |

## 2. Notation

- n is the odd integer under test, L its bit length. (k/n) is the quadratic-residue symbol (multiplicative in n). v_p(m) is the exponent of the prime p in m. omega (also w) is the number of distinct prime factors of n.
- R(n, c) = (Z/n)[x]/(x^2 - c) for a small integer c with gcd(c, n) = 1. An element is a pair (e0, e1) meaning e0 + e1 x with 0 <= e0, e1 < n. 1 = (1, 0).
- conj(e0 + e1 x) = e0 - e1 x (a ring automorphism); N(e0 + e1 x) = e0^2 - c e1^2 mod n, so N(z) = z conj(z), multiplicative.
- Product: (a0 + a1 x)(b0 + b1 x) = (a0 b0 + c a1 b1) + (a0 b1 + a1 b0) x.
- Phi_3(y) = y^2 + y + 1; Phi_8(y) = y^4 + 1.
- U_-1(n, c) = { z : (N(z)/n) = -1 } (all such z are units); H(n, c) = { z unit : z^n = conj(z) }, a subgroup.

## 3. The published algorithms (normative)

### 3.1 Domain and preconditions

- SQFT: input an integer n > 20 and a number t >= 1 of rounds.
- SQFT3: input an odd integer n > 200 and t >= 1.
- Randomness: uniform integers. The project's procedures (Z/N with random 64-bit prime bases) are a different test; nothing of them is reused here.
- For the project's sizes (N far above 200) the domain conditions always hold for odd N. An implementation should reject n outside the domain as an error, not return a verdict.

### 3.2 Start-up MR2 (one exponentiation in Z/n) [PAPER pp. 5-6, read by me; PATENT]

| n mod 8 | c | exponentiation | composite unless | anchor eps (element of R(n, c)) |
|---|---|---|---|---|
| 3 or 7 | -1 | alpha = 2^((n-3)/4) mod n | 2 alpha^2 = +1 or -1 (mod n) | alpha + alpha x |
| 5 | 2 | alpha = 2^((n-1)/4) mod n | alpha^2 = -1 | ((1 + alpha)/2) x, the halving mod n |
| 1 | chosen, see below | alpha = c^((n-1)/8) mod n | alpha^4 = -1 | alpha (scalar) |

For n = 1 (mod 8), in this order: if n is a perfect square, composite (reason `square`); then choose c; then the exponentiation. The paper takes "a small random value c with (c/n) = -1" and in the proof of Theorem 18 draws random integers 2 < c <= c1 (log n log log n)^2, c1 unspecified.

**Rule for c [DESIGN].** Default rule `least`: c = 3, 4, 5, ... until (c/n) != +1; if the symbol is 0, composite (reason `cgcd`); otherwise (c/n) = -1 and c is used. The first such c is an odd prime. Optional rule `random` (the paper's kind): up to 100 draws c = 3 + randbelow(C - 2) with C = max(64, L^2), stopping at the first c with (c/n) != +1 (0 gives `cgcd`); after 100 failures fall back to `least`. **Both rules are covered by the bounds**, because Propositions 4, 13, 19 and 20 bound the acceptance probability for every fixed c with (c/n) = -1, and Definitions 3 and 11 give beta(n) <= max over c of beta(n, c). The choice matters for speed only (the ring products multiply by c and c + 1). The default is deterministic, which makes vectors and differential tests reproducible.

Facts [DERIVED, CHECKED]:

- eps^4 = -1 whenever MR2 passes: for n = 3 (mod 4), eps^2 = alpha^2 (1 + x)^2 = 2 alpha^2 x = +-x, so eps^4 = x^2 = -1; for n = 5 (mod 8), eps^2 = ((1 + alpha)^2/4) x^2 = (2 alpha/4) 2 = alpha, so eps^4 = alpha^2 = -1; for n = 1 (mod 8), eps^4 = alpha^4 = -1.
- A prime always passes: 2 alpha^2 = 2^((n-1)/2) = (2/n); alpha^2 = 2^((n-1)/2) = (2/n) = -1 for n = 5 (mod 8); alpha^4 = c^((n-1)/2) = (c/n) = -1.
- **The accepted sign for n = 3 (mod 4) does not matter for the verdict.** Write s = 2 alpha^2 = 2^((n-1)/2) in {+1, -1}. Then 2^(n-1) = 1, so alpha^n = alpha; (1 + x)^n = (1 + x)(2x)^((n-1)/2) = s (-1)^((n-3)/4) (1 + x) x; hence eps^n = s (2/n) conj(eps), using -(-1)^((n-3)/4) = (2/n) for n = 3 (mod 4). If s = -(2/n), then eps^n = -conj(eps). Every power v of an element z with z^n = conj(z) satisfies v^n = conj(v), and -1 is such a power; so if z^((n^2-1)/8) = +-eps^j (j odd) then eps itself (an odd power of +-eps^j, since eps^8 = 1) would satisfy eps^n = conj(eps), contradicting eps^n = -conj(eps) (conj(eps) is a unit and n is odd). So with the wrong sign every round rejects and the final verdict is composite, as with the sign required. The printed test is kept, so that the reason codes and the consumption of random numbers stay those of the published algorithm.
- For n = 5 (mod 8) and n = 1 (mod 8), MR2's eps always satisfies eps^n = conj(eps) (checked by the same kind of computation: for n = 5 (mod 8), ((1 + alpha)/2)^(n-1) = 1).
- Perfect squares: every odd square is 1 (mod 8), so the square test in the last row covers all squares. It is needed: for a square no c with (c/n) = -1 exists.

### 3.3 The random element z [PAPER, proof of Theorem 18; read by me]

Draw e0 = randbelow(n), then e1 = randbelow(n); if both are 0, draw again. Compute J = ((e0^2 - c e1^2) mod n / n). If J = +1, draw again. If J = 0, return composite (reason `zgcd`; for prime n and (c/n) = -1 the norm of a nonzero element is never 0 mod n). If J = -1, use z = e0 + e1 x.

The bounds are for z uniform on U_-1(n, c), independent between rounds; this sampler produces exactly that. **A fixed z or a z of special shape is not covered** (reading A shows that z = x passes step 2 for every n = 1 or 5 (mod 8) that passes MR2).

### 3.4 One round of SQFT [PAPER p. 6, read by me]

Input n, c, eps from MR2.

1. Select z as in 3.3.
2. If z^n != conj(z): composite (reason `conj`).
3. If z^((n^2-1)/8) is not one of eps, -eps, eps^3, -eps^3: composite (reason `eighth`).
4. Otherwise "possibly prime".

### 3.5 The third-root test of SQFT3 and its state [PAPER pp. 11-12, read by me; PATENT]

Input n with gcd(n, 6) = 1, c, eps, and the state eps3, which is 1 or a root of Phi_3 in R(n, c).

1. to 3. as in 3.4.
4. u = v_3(n^2 - 1), r = (n^2 - 1)/3^u.
5. i = min { j : 0 <= j <= u, z^(3^j r) = 1 }. It exists because step 3 forces z^(n^2-1) = 1.
6. If i = 0: possibly prime, new state eps3' = eps3 (unchanged).
7. Otherwise eps3' = z^(3^(i-1) r) (an element of order 3).
8. If eps3 = 1 and Phi_3(eps3') != 0 (as an element of R(n, c)): composite (reason `phi3`).
9. If eps3 != 1 and eps3' is neither eps3 nor eps3^2 (= eps3^(-1)): composite (reason `eps3`).
10. Possibly prime, new state eps3'.

The state starts at 1 and stays 1 while every round has i = 0. After the first round with i >= 1 the state is a root of Phi_3, and the pair {eps3, eps3^2} is fixed from then on. With t = 1 nothing is carried: the round runs with eps3 = 1, step 9 never applies, and the new state is not needed.

Remark [DERIVED]: in a ring that is not a field an element of order 3 need not be a root of Phi_3; step 8 is exactly the test that detects this. Accepting any element of order 3 would void Lemma 12.

### 3.6 The complete tests and the verdict

**SQFT(n, t):** if a prime p < 20 divides n: composite (`trial`). Run MR2 (composite on `square`, `cgcd` or `mr2`). Then t rounds of 3.4, each with a fresh z; the first failure gives composite with its reason. Otherwise **probably prime**.

**SQFT3(n, t):** if a prime p < 200 divides n: composite (`trial`). Run MR2. Put eps3 = 1. Then t rounds of 3.5, each with a fresh z, setting eps3 = eps3' after each round. Otherwise probably prime.

State between rounds: c and eps (fixed), and eps3 (SQFT3 only). Order of the random draws: MR2's c (rule `random` only), then for each round e0, e1 as in 3.3. Every composite verdict is certain; probably prime has the error bounds of section 5.

### 3.7 Why a prime is never rejected [DERIVED, CHECKED]

For prime n and (c/n) = -1, R(n, c) is the field with n^2 elements and conj is its Frobenius map, so step 2 holds for every z. Write z = g^k for a generator g; N(z) = g^(k(n+1)) is a non-square exactly when k is odd, and then z^((n^2-1)/8) has order 8, i.e. it is one of the four roots of y^4 + 1, which are eps, -eps, eps^3, -eps^3. In step 7, eps3' has order 3 in a field, so it is a root of Phi_3, and a field has only the two roots eps3, eps3^2.

### 3.8 Not part of this specification

- SQFT_subs (from round 2 on: any unit z, all eight powers of eps accepted) and the "skip the computation of i" shortcut (both in section 5.2 of the paper and in the patent). Neither is needed for t = 1, the paper writes the SQFT3 analogue of SQFT_subs only in words, and reading A shows that mixing half of SQFT_subs with the original round is not covered by the proof. Do not implement them in the baseline.
- Requiring the sign (2/n) in MR2 for n = 3 (mod 4): same verdicts (3.2), not the published test.
- Fixed or special-shape z (3.3), and accepting any element of order 3 in step 8.

## 4. One long exponentiation per round (paper's Proposition 17; the chain used here)

The paper shows that z^n, the test z^n = conj(z), z^((n^2-1)/8) and the chain of step 5 can be obtained with log2 n (1 + o(1)) squarings in R(n, c), o(log n) multiplications and O(1) inversions [PAPER, Proposition 17]. Everything rests on one fact: if z^n = conj(z), then every power v of z satisfies v^n = conj(v), v^(n+1) = N(v) and (for units) v^(n-1) = conj(v)/v. The identities below are exact ring identities once step 2 has passed, so the evaluation returns exactly what the literal round returns, for composite n as well [CHECKED, section 8].

Parameters: sigma = +1 if n = 1 (mod 3), else -1; m = n - sigma (the one of n - 1, n + 1 divisible by 3); m = 3^u s with 3 not dividing s (then u = v_3(n^2 - 1) and r = s (n + sigma)); delta = m mod 8, which is 0, 2, 4 or 6; s is even.

| step | computation |
|---|---|
| A | T0 = z^floor(s/8): the only long exponentiation, about L - 3 - 1.585 u bits |
| B | rho = s mod 8; u times: T <- T^3 z^floor(3 rho/8), rho <- 3 rho mod 8 (start T = T0). Then T = z^floor(m/8). Identity: floor(3^(j+1) s/8) = 3 floor(3^j s/8) + floor(3 rho_j/8), and floor(3 rho/8) is 0, 1 or 2 |
| C (step 2) | sigma = +1: z^n = T^8 z^(delta+1); test T^8 z^(delta+1) = conj(z). sigma = -1: z^(n+1) = T^8 z^delta; test T^8 z^delta = N(z) (a scalar); for a unit z this is equivalent to z^n = conj(z) and needs no inversion |
| D (step 3) | sigma = +1: w = N(T) T^delta z^(delta(delta+2)/8). sigma = -1, delta > 0: w = conj(T) T^(delta-1) z^(delta(delta-2)/8). sigma = -1, delta = 0: w = conj(T)/T; compare conj(T)^2 with N(T) times each of the four targets (no inversion) |
| E (steps 4-10) | W0 = z^s = T0^8 z^(s mod 8). sigma = +1: z^(3^j r) = N(W0)^(3^j), a scalar; i = first j where it is 1; eps3' = N(W0)^(3^(i-1)); Phi_3 test e^2 + e + 1 = 0 mod n. sigma = -1: with W_j = W0^(3^j), z^(3^j r) = conj(W_j)/W_j, which is 1 exactly when the x-part of W_j is 0; i = first such j; eps3' = conj(W_(i-1))/W_(i-1); with W_(i-1) = a + b x, Phi_3(eps3') = 0 exactly when 3 a^2 + c b^2 = 0 mod n; the state comparison is conj(W) = eps3 W or conj(W) = eps3^2 W. eps3' itself (conj(W)^2 / N(W), one inversion mod n) is needed only to carry the state to a later round |

Exponent identities [DERIVED]: with m = 8q + delta, for sigma = +1, (n^2-1)/8 = q(n + 1) + q delta + delta(delta+2)/8; for sigma = -1, (n^2-1)/8 = q n + q(delta - 1) + delta(delta-2)/8. The small powers z^j (0 <= j <= 7) come from the window table of step A.

Cost beyond step A: u cubings (one ring square, one ring product, and a product by z or z^2 when floor(3 rho/8) > 0), about 15 ring operations for C and D, and u scalar or ring cubings in E. For random n the mean of u is 1.5 (P(u >= k) = 3^(1-k)), so the extra cost is negligible.

**When the paper's chain matters [DERIVED].** One factor 3 costs about 5 to 8 multiplications mod n in this chain, against 2 log2 3 = 3.17 in the plain exponent. For an adversarial n = +-1 modulo a large power of 3 (u up to about 0.63 L) the round becomes up to about 2.5 times slower. The paper's choice u = e f + g with e, f, g = O(sqrt(log n)) and backtracking keeps the overhead at O(sqrt(log n)) operations. Running time does not affect the error bound; implement the paper's chain only if adversarial running time matters.

## 5. The stated bounds and cost, with their hypotheses [PAPER]

The probability is over the random choices of the algorithm (z in each round, and c for n = 1 (mod 8) when it is random), for one fixed composite n.

- **Definitions 3 and 11** (read by me): beta_{1,t}(n), beta_{3,t}(n) is the probability that SQFT, SQFT3 with t rounds declares the composite n prime; beta_{.,t}(n, c) the same conditional on MR2 passing with output c (0 if MR2 never outputs c). Then beta_{.,t}(n) <= max over c with (c/n) = -1 of beta_{.,t}(n, c).
- **Proposition 19** (read by me): beta_{1,t}(n) <= 2^(-12 t) for every composite n. Hypotheses: the complete algorithm SQFT of 3.6 (n > 20, trial division by all primes below 20, MR2), z as in 3.3, independent rounds.
- **Proposition 20** (read by me): beta_{3,t}(n) <= 2^4 * 24^(-4 t) (printed "approximately 2^(4 - 18.36 t)"; the exponent is 4 log2 24 = 18.34). Hypotheses: SQFT3 of 3.6 (odd n > 200, trial division by all primes below 200, MR2), z as in 3.3. Values: t = 1: 16/331776 = 1/20736 = 4.8225e-5; t = 2: 1.4536e-10.
- **Per (n, c)** [PAPER, read by reading A]: Proposition 4, beta_{1,t}(n, c) <= beta_1(n, c)^t with beta_1(n, c) = 8^(1-omega) prod_{(c/p)=-1} p^(2-2 v_p(n)) gcd(n/p - 1, p^2 - 1)/(p^2 - 1) prod_{(c/p)=+1} p^(2-2 v_p(n)) gcd(n^2/p^2 - 1, p - 1)/(p - 1)^2. Proposition 13, beta_{3,t}(n, c) <= 2^(omega-1) beta_3(n, c, 3)^t, where beta_3(n, c, kappa) replaces 8 by 24, (p^2 - 1) by (p^2 - 1)/kappa for (c/p) = -1 and adds a factor kappa for (c/p) = +1; one of two improvements may be used: 2^(omega-1) replaced by 3^(-t), or kappa = 1.
- **These per-(n, c) statements hold for every anchor eps with eps^4 = -1**, not only for the one MR2 outputs: the proof of Proposition 4 bounds the acceptance by the maximum over such eps (its equation (3), read by reading A). This is why the Monte Carlo campaign of section 8 tests the round with every anchor class, which is a stronger test than the complete algorithm.
- **Where the proofs put the worst cases** (read by reading A in section 6 of the paper; the first matches my derivation in section 6): n = p1 p2 with p1 inert, p2 split and p2 - 1 dividing p1^2 - 1, with p1 the smallest admissible prime (this is what forces trial division up to 20 and 200: 1/(8 (p1^2 - 1)) <= 2^-12 needs p1 >= 23, and <= 24^-4 needs p1 >= 204); three primes all inert, handled with a lemma of Grantham (product of gcd(n/p_i - 1, p_i^2 - 1)/(p_i^2 - 1) < 1/(p1^2 - 1)); and the general estimate, whose maximum 2^4 24^(-4t) comes from five primes all inert.
- **Cost, Theorem 18** (read by me): assuming ERH, there are implementations with expected running time equivalent to (2t + 1) log2 n (1 + o(1)) multiplications in Z/n. ERH is used only for the expected number (at most 3) of symbols needed to find a small c; the error bounds are unconditional. Accounting: MR2 is log2 n + O(1) squarings and o(log n) multiplications by the short base; each round is log2 n squarings in R(n, c) at 2 multiplications each (Lemma 14: a general product costs 3 multiplications, a square 2), plus o(log n) products and O(1) symbols. For t = 1: 3 log2 n multiplications ("3 selfridges"). The unit counts a modular squaring and a modular multiplication alike; see section 7 for what that hides.

## 6. Exact acceptance probabilities [DERIVED; CHECKED]

These formulas are mine (they agree with reading A's exact form of Lemma 12 and with reading B's closed formula). They are not needed to implement the test; they make the bound check of section 8 precise and pick the targets of the Monte Carlo campaign. They are implemented in `sqft3_ref.exact_round` and `exact_t_rounds`.

### 6.1 Structure

Let n = prod p^e with gcd(n, 6c) = 1 and (c/n) = -1. Call p **inert** if (c/p) = -1 and **split** if (c/p) = +1. By the Chinese remainder theorem H = H(n, c) is the product of local parts H_p:

- inert p: R(p^e, c) is local with residue field F_(p^2), and conj reduces to the field's Frobenius. The roots of unity of order prime to p are mapped by conj to their p-th powers, and H meets the group of units congruent to 1 mod p trivially (that group has exponent dividing p^(e-1), which divides n). So H_p is cyclic of order **g_p = gcd(n - p, p^2 - 1)**. Unit count U_p = (p^2 - 1) p^(2(e-1)).
- split p: R(p^e, c) = Z/p^e x Z/p^e with conj swapping the factors, and H_p = { (a, a^n) : a^(n^2-1) = 1 }, cyclic of order **g_p = gcd(n^2 - 1, p - 1)**. U_p = (p - 1)^2 p^(2(e-1)).
- |U_-1| = prod U_p / 2. On H, z^(n^2) = z, so H has exponent dividing n^2 - 1.

### 6.2 One round

Let e2 = v_2(n^2 - 1), b_p = v_3(g_p), B = sum of b_p, b = min b_p, S = sum_{k=1..b} 3^(w(k-1)), w = number of distinct primes.

- An anchor eps (eps^4 = -1) is **compatible** if eps^n = conj(eps), i.e. eps lies in H; MR2's eps always is, except in the wrong-sign case of 3.2. The anchor classes { eps^j : j odd } of compatible anchors number 4^(w-1), and **all of them have the same acceptance probability**.
- (C1) v_2(g_p) = e2 for every p; (C3) the number of inert p with e odd and v_2(p^2 - 1) = e2 is odd. If (C1) or (C3) fails, no round accepts.
- Otherwise, for a compatible anchor:
  - one SQFT round accepts with probability **P8 = 8^(1-w) prod g_p/U_p** (this is Proposition 4's beta_1(n, c), attained exactly);
  - one SQFT3 round with eps3 = 1 accepts with probability **P8 3^(-B) (1 + 2^w S)**; the part with i = 0 is A0 = P8 3^(-B);
  - once a root of Phi_3 is the state, a round accepts with probability **rate = P8 3^(-B) (1 + 2 S)**;
  - t rounds: P_t = A0^t + sum_{m=1..t} A0^(m-1) (P_1 - A0) rate^(t-m) = 2^(w-1) rate^t - (2^(w-1) - 1) A0^t when b >= 1, and P8^t (SQFT) or (P8 3^(-B))^t when b = 0.

Proof sketch. Step 3 depends only on the 2-part of z: on H_p the map z -> z^((n^2-1)/8) has image of order 8 exactly when v_2(g_p) = e2, and an accepted z must give an element of order 8 in every component, equal to eps_p^j with the same odd j in every component; this gives 4 prod (g_p/8) elements. The symbol (N(z)/n) is the same for all of them and equals (-1)^(number in C3) (a split component contributes (a/p)^(n+1) = 1). Given the 2-part, the 3-part y_p of z_p is uniform on the cyclic group of order 3^(b_p), independently across p. Step 5 gives i = the largest 3-order among the y_p, and Phi_3(eps3') = 0 holds exactly when all y_p have the same order 3^i, because in each local component an element of order 3 is a root of Phi_3 but 1 is not. That has probability 3^(-B) for i = 0 and 2^w 3^(w(k-1)) 3^(-B) for i = k >= 1. With a known state, eps3' must also match the state in every component with a common exponent, probability 2/2^w.

### 6.3 Consequences

- Generic maximum: P8 <= 8^(1-w), and for b >= 1, 3^(-B)(1 + 2S) <= 3^(1-w). For **five inert primes with p^2 - 1 dividing n/p - 1 (equivalently p - 1 | n - 1 and p + 1 | n + 1 for every p | n) and every b_p = 1**, P8 = 2^-12 (Proposition 19 attained for every t), the SQFT3 rate is exactly 24^-4 and P_t = 16 * 24^(-4t) - 15 (2^-12/243)^t: 11/331776 = 0.69 of the bound for t = 1, and P_t / (16 * 24^(-4t)) tends to 1 (0.896 for t = 2, 0.965 for t = 3) [CHECKED by exact arithmetic]. So the constant of Proposition 20 is the exact limit of the generic case. Numbers of this shape (a strengthening of what the literature calls a Williams number) are not known to exist (UNVERIFIED: that none is known is from memory; I found none in my searches, section 8). They cannot be targeted numerically.
- Two primes, p inert and q split: g_p = g_q = gcd(p^2 - 1, q - 1), so P8 <= 1/(8 (p^2 - 1)), with equality when q - 1 | p^2 - 1 and (C1), (C3) hold. With p = 211, the smallest prime above the trial-division limit, this is 1/356160 = 2.81e-6, which is 0.932 of 24^-4 per round and 0.058 of 16/331776 for t = 1. This is the real worst case found by both readings and by my searches.
- Three primes: three inert give P8 = rho_1 rho_2 rho_3 / 64 with rho_p = g_p/U_p; one inert and two split give P8 <= 1/(64 (q1 - 1)(q2 - 1)). Both are far below the two-prime case in all searches.
- Prime powers p^e (e odd >= 3, p inert): P8 <= p^-4.

## 7. Optimized evaluation [DESIGN; not from the paper]

This section is my design for the Rust baseline. `sqft3_fast.c` implements the parts marked "implemented".

### 7.1 Residues

Keep residues mod n in REDC form x R mod n with R = 2^(64k), k = number of 64-bit limbs of n, and reduce a double-length product T < n R by word-by-word REDC: k steps of q = T_i * (-1/n mod 2^64) and T += q n 2^(64 i), then one conditional subtraction (implemented: `redc`, one k x k product's worth of work, like GMP's internal reduction). Additions, subtractions, halving and the products by small integers (c, c + 1, 2, 3) work on reduced residues and cost O(k). A product by a word c < 2^32 (`mod_mul_small`, implemented) is one k x 1 product, a quotient estimated in double precision from the top 128 bits against the normalized top limb of n (off by at most a few units), one k x 1 product-and-subtract, and corrections in either direction. (A 128-by-64-bit division for the estimate was measurably slower.)

### 7.2 Squaring in R(n, c) with small c (the inner loop: one per exponent bit)

For z = e0 + e1 x, z^2 = (e0^2 + c e1^2) + 2 e0 e1 x. With two products (the paper's Lemma 14):

- P = e0 e1 and Q = (e0 + e1)(e0 + c e1) = e0^2 + c e1^2 + (c + 1) e0 e1;
- z^2 = (Q - (c + 1) P) + 2 P x.
- c = -1: Q = (e0 + e1)(e0 - e1) = e0^2 - e1^2, no correction. c = 2: Q = (e0 + e1)(e0 + 2 e1), constant part Q - 3P. Other small c: one product by the word c + 1.

**Lazy reduction:** each of the two double-length products is reduced exactly once, and the small linear combinations are done on the reduced residues (implemented; equivalently on the unreduced values, keeping Q + (c + 1)(n^2 - P) nonnegative, with the same count). **Per exponent bit: 2 general k x k multiplications, 0 squarings, 2 reductions, and O(k) additions.** The two products are general multiplications, not squarings.

Alternative: 3 squarings, e0^2, e1^2 and (e0 + e1)^2, with the same 2 reductions (constant part e0^2 + c e1^2, x-part (e0 + e1)^2 - e0^2 - e1^2). It wins when a k-limb squaring costs less than 2/3 of a k-limb multiplication; measured ratios are in section 10.

### 7.3 Products by the table (sliding window)

The base z is a random full-size element, so there is no short-base saving in the rounds (MR2 has one). Use a left-to-right sliding window of width W over the exponent floor(s/8) with the odd powers z, z^3, ..., z^(2^W - 1): one ring square (z^2) and 2^(W-1) - 1 products for the table, then about L/(W + 1) products (implemented; W = 4 up to 128 exponent bits, 5 up to 400, 6 up to 1200, 7 up to 3500, else 8; at least the powers up to z^7, which steps C to E need). The products cost:

- 3 multiplications (Lemma 14): M1 = a1 b0, M2 = a0 b1, M3 = (a0 + c a1)(b0 + b1); x-part M1 + M2, constant part M3 - c M1 - M2. Precompute b0 + b1 for every table entry.
- reductions: 3 if each product is reduced (implemented), or 2 with lazy reduction (reduce M1 + M2 once, and M3 + c (n^2 - M1) + (n^2 - M2) once, after bringing its top part below n R with a short division).
- Per exponent bit, for W = 6 (L near 1024): 3/7 multiplications and 2/7 to 3/7 reductions.

### 7.4 MR2 with a word base

Left-to-right binary powering of the word base b = 2 or c in REDC form: per exponent bit one k-limb squaring and one reduction, and for each one bit a doubling (b = 2) or a product by a word (b = c), both O(k) (implemented: `small_base_pow`). This is about 15 percent cheaper than a full-width powering with a window, which needs L/(W + 1) extra full products.

### 7.5 Operation count per decision

With L = bit length of n, mul = a k x k multiplication, sqr = a k-limb squaring, red = a reduction, SQFT3 with t = 1 costs about

- MR2: L (sqr + red);
- round: L (2 mul + 2 red) + (L/(W + 1)) (3 mul + 3 red) + O(u + 1) ring operations + about 2 symbols (sampling of z);

against a full-width powering x^((n-1)/2) mod n (GMP's mpz_powm with REDC and a window): L (sqr + red) + (L/(W + 1)) (mul + red). With red = mul and sqr = 0.6 to 0.75 mul, the ratio of a complete SQFT3 decision to one such powering is about 3.2 to 3.4; with the costs measured here (red = 1.2 to 1.4 mul, sqr = 0.78 mul) it is 3.4 at 2048 bits. Section 10 gives the measured values.

### 7.6 What can run on two threads

1. **MR2 and the round's exponentiation are independent** once c is known, and c is known before either: forced by n mod 8, or found by symbols (cheap) for n = 1 (mod 8). The anchor eps is needed only for the final comparison of step 3. So thread 1 computes MR2 while thread 2 draws z and computes T0 and the chain; the comparisons follow. Wall time about max(MR2, round), i.e. about 0.75 of the sequential time. If MR2 fails, the round's work is wasted; for prime search (mostly composite inputs) run MR2 first.
2. **Inside the ring squaring**, P and Q (with their reductions) are independent: one product and one reduction per thread per exponent bit, with a barrier per bit (about L barriers per exponentiation). This pays only when a product plus reduction is long compared with the barrier latency (larger n); at 1024 bits the gain is uncertain (not measured).
3. The three products of a window multiplication split 2 + 1.
4. For t >= 2 the rounds' exponentiations are independent (each round's z is drawn independently, and the state eps3 enters only the cheap comparisons of steps 8 and 9), so they can run in parallel and be checked in order afterwards.
5. For a fair comparison, the Miller-Rabin-type baselines parallelize across bases just as easily; tables with threads must give them the same number of threads.

`sqft3_fast.c` is single-threaded; section 10 measures thread CPU time only.

### 7.7 What sqft3_fast.c implements and what it leaves out

Implemented: REDC-form arithmetic on GMP's documented mpn functions (mpn_mul_n, mpn_sqr, mpn_addmul_1, mpn_submul_1, mpn_mul_1, ...) with my own reduction loop; an optional build, `-DGMP_INTERNAL_REDC`, uses GMP's own reductions (redc_1, redc_2, redc_n, exported by libgmp 6.3.0 but not documented) to compare timings with mpz_powm on equal terms (identical decisions); the 2-product square, the 3-product multiplication with 3 reductions, the sliding window, the f = 1 chain of section 4 without inversions for t = 1, MR2 with a word base, the sampler of 3.3, and the complete tests of 3.6. Its own quadratic-residue symbol routine (binary algorithm, plain mpz division steps above 64 bits) is used instead of GMP's, so that no person's name appears in the code; it is slower than GMP's subquadratic one at large sizes, and its cost (about 2 symbols per decision) is included in the timings of section 10. Not implemented: lazy reduction of the window products, the 3-squaring variant, the paper's e, f, g chain, threads.

## 8. Validation

All numbers are from runs on 27 Nov 2026; the raw summaries are in `sqft3_test_log.txt`. The C program was built with -O2; the Python runs used one thread each, at most two jobs at a time.

### 8.1 Test (i): every prime is accepted

- **53 128 primes**: 11 for every bit size from 20 to 600 and every class 1, 5, 7, 11, 13, 17, 19, 23 modulo 24 (51 128), plus 2 000 primes k 2^a 3^b +- 1 (20 to 311 bits, v_3(n^2 - 1) up to 124, v_2(n^2 - 1) up to 128). By class modulo 8: 13 810, 12 782, 12 782, 13 754. They are probable primes by GMP's test (mpz_probab_prime_p with 30 repetitions); 4 309 are below 2^64.
- Each prime was decided by SQFT3 with t = 3 and by SQFT with t = 2, the rule for c alternating between `least` and `random` (13 810 decisions with each rule for n = 1 (mod 8)): **106 256 complete decisions, 159 384 SQFT3 rounds (the index i ranging from 0 to 124) and 106 256 SQFT rounds.**
- **Every decision was "probably prime" in both programs**, and the two outputs, which list every z, every round's code and every i, are identical line by line. C took 24 s, Python 1120 s.

### 8.2 Test (ii): the two implementations agree

| input set | inputs | compared | result |
|---|---|---|---|
| complete decisions on the primes of 8.1 | 106 256 | verdict, reason, c, and for every round z, code, i | identical |
| complete decisions on 348 small primes, 300 random odd numbers and squares | 996 | the same | identical; all 708 "prime" verdicts are primes, all other inputs composite |
| round inputs: 35% primes of 24 to 1024 bits with carried states; 65% composites (n = p q with q - 1 dividing p +- 1, three-prime and two-prime products up to 1100 bits) with z built in H and anchors of their own class or of other classes | 60 000 | code, i, eps3', T0, T, SQFT code | identical. Outcomes: pass 22 175, conj 31 186, eighth 6 090, phi3 505, eps3 44 |
| the 264 test vectors (section 9) | 264 | every field | identical, also with the reference's one-exponentiation model |
| self tests | | C: ring and residue arithmetic, word products, the symbol, against mpz on 3 000 random moduli of 20 to 1220 bits with c = -1, 2 and random c. Python: literal against one-exponentiation round on every z of five small rings, with every tested anchor and state | pass |
| the two C builds (default and -DGMP_INTERNAL_REDC) | 996 | complete decisions | identical |
| three independent transcriptions: this reference's literal round against the round functions of `sqft3_A_check.py` and `sqft3_B_check.py`, on the round inputs above of at most 256 (primes) or 300 (composites) bits | 27 000 (12 000 prime, 15 000 composite) | SQFT3 outcome and new state, SQFT outcome | identical. Composite outcomes: pass 409, conj 11 863, eighth 2 505, phi3 211, eps3 12 |

### 8.3 Exact formulas against full enumeration

`sqft3_test.py exhaust` runs every nonzero z of R(n, c) through the C round, for every composite n < 1300 with gcd(n, 6) = 1 that is not a square and every admissible c (two for n = 1 (mod 8)), and for 1331, 1387, 1885, 2047, 2197, 2231, 2465, 2821, 3125, 3277, 4033, 4681, 5983: **276 pairs (n, c), 52 of them with accepting elements**. Compared with section 6: |U_-1|, the number of anchor classes, the per-class SQFT, SQFT3 and i = 0 counts, and the second-round counts for up to three learned states. **0 mismatches.**

### 8.4 Screening of structured composites by the exact formula

All with every prime factor above 200, for every c the start-up can produce (one for n != 1 (mod 8); for n = 1 (mod 8) one c for each inert/split pattern reachable by the rule `random`):

| family | pairs (n, c) with accepting elements | largest exact SQFT3, one round | largest exact SQFT, one round |
|---|---|---|---|
| n = p q, q - 1 dividing p^2 - 1, p < 6000 (the proof's worst case) | 5 881 | 2.808e-6 | 2.808e-6 |
| n = p q, q = k (p +- 1) +- 1, k <= 60, p < 20000 | 35 419 | 2.808e-6 | 2.808e-6 |
| all products of three primes in [211, 900] | 27 042 | 1.41e-9 | 4.22e-9 |
| absolute pseudoprimes (p - 1 | n - 1 for every p): the (6k+1)(12k+1)(18k+1) family and its 4- and 5-factor extensions, and a pair search below 2500 | 23 | 1.37e-9 | 1.24e-8 |
| three primes with p^2 - 1 | n^2 - 1 for every p (pairs below 4000) | none exist | | |
| five primes = 3 (mod 4), all inert for c = -1, with 40-smooth p^2 - 1 (100 000 random sets) | 536 | 1.8e-22 | 5.4e-22 |
| 200 000 random products of two primes of 8 to 20 bits | 66 433 | 1.67e-9 | 3.0e-9 |
| 200 000 random products of three such primes | 28 499 | 2.4e-20 | 7.2e-20 |
| p^3 and p^2 q | 304 | 5.0e-10 | 5.0e-10 |

**No pair exceeds 2^-12 or 16/331776.** (A first run reported 257 pairs at probability 1: my generator had used q = k(p - 1) + 1 with k = 1, i.e. q = p, and screened p^3 as if it were the prime p. The rows were removed, the family regenerated, and the screening now checks that the factorization multiplies back to n.) The maximum, 1/356160 = 2.808e-6, is at 59291 = 211 * 281 and 626459 = 211 * 2969 (c = -1), both rejected by MR2. The largest values among composites that MR2 accepts: 104653 = 229 * 457 (c = 2): SQFT 2.384e-6, SQFT3 1.324e-6; 1272721 = 241 * 5281 (c = 11): 2.152e-6 and 1.196e-6; 973241 = 233 * 4177 (c = 3): 2.303e-6 and 1.166e-6. A meet-in-the-middle search over the 27 primes p > 200 with p^2 - 1 | 2^7 3^4 5^2 7^2 11 13 17 19 23 found no product n with n^2 = 1 modulo that number.

### 8.5 Test (iii): Monte Carlo campaign with sqft3_fast.c

**Method.** For a target (n, c), each trial draws z with the sampler of 3.3 and runs steps 2 and 3; when z^((n^2-1)/8) has order 8 in every component, the trial is tallied under the anchor class of that element, and the third-root test with eps3 = 1 is run with that class as anchor. So one run measures the round's acceptance for **every compatible anchor class at once**, which is what the per-(n, c) statements of section 5 bound, and is stronger than the complete test, which uses only MR2's anchor and only when MR2 passes. Rates are per trial that produced an element of U_-1: a trial that stops because the symbol of N(z) is 0 ends with "composite", which only lowers the acceptance, and the paper's round draws from U_-1. (My first campaign divided by all trials and so understated rates by the stopping probability, 9.4% for 1189; the corrected campaign is the one reported.) Intervals are exact two-sided 95% binomial intervals.

**Targets** (71; 1.76e8 sampled elements): 7 with 10^7 trials each (the largest exact values for SQFT3 and for SQFT, which overlap and repeat across families, and the two largest among composites that MR2 accepts); 59 with 10^6 trials each (the next 12 by SQFT3 value, and the 3 largest and 3 random members of every family of 8.4); and 5 composites on SQFT's own domain with 10^7 each.

The most dangerous inputs (10^7 trials each; four anchor classes; counts per class, pooled = sum over classes):

| n | c | exact SQFT | exact SQFT3 | largest class count SQFT / SQFT3 | pooled SQFT / SQFT3 (expected) | upper 95% of the largest class rate, SQFT3 |
|---|---|---|---|---|---|---|
| 626459 = 211 * 2969 | -1 | 2.808e-6 | 2.808e-6 | 34 / 34 | 104 / 104 (112.2) | 4.76e-6 |
| 59291 = 211 * 281 | -1 | 2.808e-6 | 2.808e-6 | 27 / 27 | 99 / 99 (110.7) | 3.99e-6 |
| 100127 = 223 * 449 | -1 | 2.514e-6 | 2.514e-6 | 30 / 30 | 97 / 97 (99.7) | 4.32e-6 |
| 174269 = 229 * 761 | 2 | 2.384e-6 | 2.384e-6 | 28 / 28 | 99 / 99 (94.8) | 4.07e-6 |
| 1342171 = 211 * 6361 | -1 | 2.808e-6 | 1.560e-6 | 37 / 25 | 131 / 82 (112.2 / 62.3) | 3.69e-6 |
| 104653 = 229 * 457 (MR2 passes) | 2 | 2.384e-6 | 1.324e-6 | 31 / 19 | 88 / 51 (94.5 / 52.5) | 2.99e-6 |
| 1272721 = 241 * 5281 (MR2 passes) | 11 | 2.152e-6 | 1.196e-6 | 27 / 15 | 84 / 46 (86.0 / 47.8) | 2.48e-6 |

**Results.**

- **No observed rate is near a stated bound.** Over all targets whose factors exceed 200 the largest one-class SQFT3 rate is 5.0e-6 (5 acceptances in 10^6 at 189419 = 307 * 617, exact 1.33e-6; upper 95% limit 1.17e-5) and the largest SQFT rate 7.1e-6 (upper 1.46e-5, at 103739). Among the 10^7-trial targets the largest upper limit is 4.8e-6 for SQFT3, a tenth of 16/331776 = 4.82e-5, and 5.1e-6 for SQFT, a fiftieth of 2^-12. A true rate at the SQFT3 bound would give about 48 acceptances per class per 10^6 trials and 482 per 10^7; the largest SQFT3 class counts seen are 5 and 34. At the SQFT bound it would be 244 and 2441; the largest SQFT class counts seen are 7 and 37.
- **The counts agree with the exact values**: 70 of the 71 targets lie inside their 95% intervals for both tests. The exception, 1342171, was high in both campaign runs (131 and 135 pooled against 112.2); 23 further runs of 10^7 trials gave 2 300 against 2 244.6 for SQFT and 1 266 against 1 247.0 for SQFT3 in the 20 runs with seeds 9001 to 9020, i.e. +1.2 and +0.5 standard deviations, so the flags were fluctuations.
- **SQFT on its own domain** (no factor below 20), where the real worst case comes closest to its bound: 1189 = 29 * 41 accepts 1.499e-4 per sampled element (95% interval [1.460e-4, 1.540e-4], exact 1.4881e-4 = 1/6720), i.e. 0.61 of 2^-12. The campaign resolves this closest approach clearly. The observed fraction of trials stopped by a symbol 0 equals the exact probability (0.0940 for 1189), which also checks the sampler.
- **The complete decision path** (trial division, MR2, sampling, one round), repeated 10^7 times on composites that MR2 accepts: 104653: SQFT3 13 acceptances (13.1 expected), SQFT 29 (23.6); 1272721: 11 (12.0) and 17 (21.5); 3277 = 29 * 113: SQFT 363 (358.3), SQFT3 never (trial division).
- **Random products**: 10^6 products of two and 10^6 of three primes of 8 to 20 bits (all above 200), a fresh n and one complete decision of each test per trial: **0 acceptances** (95% upper limit 3.7e-6 each). MR2 rejected 999 998 and 1 000 000 of them; the two that passed failed at step 2.

**Limits of the campaign.** All Monte Carlo targets are below 2^64, because accepting elements of larger structured composites are too rare to sample; larger sizes are covered by the agreement tests (accept paths with constructed z up to 1100 bits) and by the vectors (up to 2048 bits). The cases where the bounds are tight (8.4 and 6.3) were not found and so could not be sampled.

## 9. Test vectors (`sqft3_vectors.jsonl`)

One JSON object per line. Integers that can be large are lowercase hexadecimal strings without prefix; an element e0 + e1 x is the pair [e0, e1]. All values are literal values computed by `sqft3_ref.py` (every power computed as a power), and every vector was recomputed by `sqft3_fast.c` (modes `rounds` and `startup`) and by the reference's one-exponentiation model (`python3 sqft3_test.py --bin ./sqft3_fast checkvectors sqft3_vectors.jsonl`).

| field | meaning |
|---|---|
| `id`, `kind` | running number; `prime` or `composite` |
| `bits`, `n`, `n_mod_8`, `n_mod_24` | the input |
| `factors` | prime factors (hex) of a composite, else null |
| `startup` | MR2 with the rule `least` (3.2): `verdict` pass or fail, `reason`, `c`, `alpha`, `eps` (null on failure) |
| `c`, `eps` | ring parameter and anchor used by the round; `anchor_source` is `startup` (MR2's eps) or `constructed` (for composites that MR2 rejects: an element of order 8 of H, so that the later steps are exercised; any eps with eps^4 = -1 is a valid input of the round) |
| `eps3_in` | state at the start of the round: [1, 0] or a root of Phi_3 |
| `z`, `z_source`, `norm_symbol` | the element; `uniform` (drawn by the sampler of 3.3 from a SplitMix64 stream) or `constructed` (an element of H built from local components); (N(z)/n) is -1 in every vector |
| `sigma`, `u`, `s`, `delta` | the parameters of section 4 |
| `T0` | z^floor(s/8), the long exponentiation of step A |
| `T` | z^floor(m/8), after the chain of step B |
| `z_pow_n`, `w`, `y` | the literal powers z^n, z^((n^2-1)/8) and z^r. When step 2 fails, `w` and `y` are still the literal powers, which a one-exponentiation implementation does not compute |
| `i` | the index of step 5, null when the round stopped at step 2 or 3 |
| `round_sqft3`, `eps3_out` | the SQFT3 round's outcome (`pass`, `conj`, `eighth`, `phi3`, `eps3`) and the new state (null unless `pass`) |
| `round_sqft` | the SQFT round's outcome on the same (n, c, eps, z): `pass`, `conj` or `eighth` |

A differential test feeds (n, c, eps, eps3_in, z) to the round and compares `round_sqft3`, `i`, `eps3_out` and `round_sqft`; T0 and T check the long exponentiation and the chain; `startup` checks MR2. The prime vectors with `eps3_in` != 1 carry the state of the preceding vector with the same n.

Contents: 264 vectors, 6 for every bit size 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048 and every class 1, 3, 5, 7 modulo 8: two primes (a uniform z with state 1, then one with the state learned in the first, if any), and four composites n = p q with q - 1 dividing p +- 1 and exactly the given bit length (a uniform z; an element of H with an anchor of its own class and state 1; one with a learned state; one with an anchor of another class). Outcomes: prime pass 88; composite pass 59, conj 44, eighth 44, eps3 16, phi3 13. The start-up passes for every prime vector and fails for every composite one (so those use constructed anchors). The vectors were generated with `python3 sqft3_test.py vectors sqft3_vectors.jsonl 20261127` and checked by `checkvectors`: 0 mismatches.

## 10. Timing (indicative)

`./sqft3_fast bench BITS 31 2026`: for one random prime of each class modulo 8, 31 repetitions, interleaved within each repetition: one complete SQFT3 decision with t = 1 (trial division, choice of c, MR2, sampling, one round; fresh random seed each time), one mpz_powm with a random full-width base and exponent (n - 1)/2, one mpz_powm with base 2, and the start-up, the round and the sampling timed separately. Thread CPU time (CLOCK_THREAD_CPUTIME_ID), minimum over the repetitions; medians are in the log and differ from the minima by 1 to 10%. Apple M4 Max, GMP 6.3.0, load average about 15 during these runs. Two builds: the default (my word-by-word reduction loop) and -DGMP_INTERNAL_REDC (GMP's own redc_1, redc_2, redc_n, which mpz_powm uses; exported by libgmp but not documented).

| bits | n mod 8 | default: SQFT3 / powm (us) | ratio | GMP reductions: SQFT3 / powm (us) | ratio |
|---|---|---|---|---|---|
| 1024 | 1 | 867.5 / 217.7 | 3.99 | 820.2 / 201.0 | 4.08 |
| 1024 | 3 | 801.9 / 222.5 | 3.60 | 727.2 / 205.7 | 3.53 |
| 1024 | 5 | 832.8 / 222.4 | 3.74 | 766.5 / 206.1 | 3.72 |
| 1024 | 7 | 794.0 / 219.2 | 3.62 | 688.7 / 193.2 | 3.56 |
| 2048 | 1 | 6466.6 / 1474.8 | 4.38 | 4660.5 / 1293.2 | 3.60 |
| 2048 | 3 | 5927.4 / 1403.6 | 4.22 | 4431.8 / 1292.5 | 3.43 |
| 2048 | 5 | 6073.0 / 1404.1 | 4.33 | 4586.5 / 1292.3 | 3.55 |
| 2048 | 7 | 6120.4 / 1456.2 | 4.20 | 4434.7 / 1298.0 | 3.42 |
| 4096 | 1 | 35264.3 / 9961.5 | 3.54 | 31078.0 / 9169.3 | 3.39 |
| 4096 | 3 | 31811.7 / 9205.3 | 3.46 | 30258.0 / 9196.5 | 3.29 |
| 4096 | 5 | 32361.0 / 9113.4 | 3.55 | 31109.9 / 9134.8 | 3.41 |
| 4096 | 7 | 32521.8 / 9147.2 | 3.56 | 30022.2 / 9147.3 | 3.28 |

**Summary: one SQFT3 decision with t = 1 costs about 3.3 to 4.1 full-width modular powerings** (GMP reductions: 3.5 to 4.1 at 1024 bits, 3.4 to 3.6 at 2048, 3.3 to 3.4 at 4096), against the 3 "selfridges" of the paper's count. n = 1 (mod 8) is the slowest class, because its c is a general small integer (two word products per ring square) and the choice of c costs symbols.

Parts, relative to the full-width powering on the same n (GMP-reduction build): the start-up 0.84 to 0.89 (GMP's mpz_powm with base 2 is 0.85 to 0.87); the round 2.3 to 2.9; the sampling of z (about two symbols with the simple symbol routine) 16 to 97 us, i.e. 8% of a powering at 1024 bits, 3% at 2048 and 1% at 4096. A two-thread version that runs the start-up beside the round (7.6, item 1) would therefore take about 2.4 to 3.0 powerings of wall time (estimate, not measured).

Per operation (`./sqft3_fast_gr micro`, ns per call): 1024 bits: product 84, square 66, reduction 100, ring square 422, ring product 623, word product 18; 2048 bits: 291, 226, 364, 1419, 2091, 30; 4096 bits: 905, 717, 1281, 5069, 7617, 52. So a ring square is 2 (product + reduction) plus 10 to 13% of additions and calls, and a ring product 3 (product + reduction) plus the same. A reduction costs 1.2 to 1.4 products, and a k-limb square 0.78 to 0.79 of a product, so the 3-squaring variant of 7.2 (about 2.36 products) would not beat the paper's 2-product square here. From these costs the model of 7.5 predicts 3.38 at 2048 bits (1680 ns per exponent bit for the round, 590 for the start-up, 672 for the powering); the measured ratios are 3.42 to 3.60.

Anomaly in the default build: at 2048 bits the complete decision costs 1.15 to 1.26 times the sum of its separately timed parts (checked on two further prime sets), while the parts add up within 0 to 3% at 1024, 1536 and 4096 bits, and within 2 to 16% at 2560 and 3072 bits; with GMP's reductions the gap is absent. I did not find the cause; a memory-layout effect of the per-decision allocations on the reduction loop is the likely one. The GMP-reduction column is the better guide to what the algorithm costs.

For orientation only (UNVERIFIED for the project's code, which was not measured here): an exponentiation in Z/N with a 64-bit base costs about what the start-up costs, 0.85 to 0.9 of a full-width powering, so the project's 7-exponentiation procedure for N = 3 (mod 4) would be about 6 powerings, its 3-exponentiation procedure for N = 1 (mod 8) about 2.6. SQFT3 with t = 1 sits at 3.3 to 4.1.

## 11. Points that remain uncertain

1. **No rendered page of the paper was seen** by anyone in this workflow. The PDF answers HTTP 403 with a bot challenge (not touched), the browser pane cannot show PDF files, and no PostScript renderer is installed. Reading A and I read the PostScript file's glyphs with their positions and fonts; reading B read the patent's rendered images. All algorithmic steps agree across the three, and they are confirmed by mathematics: every prime passes (53 128 primes, section 8.1), and the per-(n, c) values reach but never exceed Propositions 4 and 13 (reading A) and agree with my exact formulas (sections 8.3 to 8.5). A misreading that survives all of this would have to be in text that does not affect the algorithm (numbering, Table 1).
2. The TeX font tables in the glyph interpreter were typed from memory (UNVERIFIED, see reading A). They matter only for glyph identity, which the checks of item 1 confirm for every symbol the algorithm depends on.
3. **The bounds rest on the paper's proofs, which I did not verify line by line.** The ePrint record says the paper was published elsewhere without naming where, and the survey found no refereed version. What I checked: my exact formulas (section 6) agree with Propositions 4 and 13 (reading A finds them attained exactly) and with full enumeration; no screened composite (164 137 pairs (n, c), section 8.4) and no Monte Carlo target exceeds the stated bounds; the generic estimate behind 2^4 * 24^(-4t) is the exact limit of the five-prime case. What I did not check: the paper's Lemma 24 (from Grantham), which the proof needs for three inert primes; I have only the numerical evidence of the searches.
4. **The tight cases cannot be tested.** P8 = 2^-12 (SQFT) and the SQFT3 limit need five inert primes with p^2 - 1 | n/p - 1 for each of them. No such number is known to me (UNVERIFIED that none is known; my searches found none, section 8.4). The real worst cases are 17 times below the SQFT3 bound for t = 1, 87 times below the SQFT bound on composites without factors below 200, and 1.64 times below the SQFT bound on SQFT's own domain (n = 1189 = 29 * 41).
5. The law of the "small random c" (the constant c1) is not given in the paper; it does not affect the bound, and the rule `least` of 3.2 is covered.
6. The exact formulas of section 6 are my derivation; they are validated by enumeration (276 pairs (n, c) with n up to 5983, including prime powers and three-prime products) and by the Monte Carlo campaign, not by a written proof that someone else has checked.
7. The primes of section 8.1 are probable primes by GMP's test (mpz_probab_prime_p with 30 repetitions); 4 309 of them are below 2^64. That a prime is never rejected is proved in 3.7, so the test checks the transcription, not the theorem.
8. Timings were taken on a machine running unrelated jobs (load average about 15 on 16 cores during the timings, about 100 during most other runs); thread CPU time is less affected than wall time, but cache sharing and the scheduling between performance and efficiency cores remain, and the default build shows an unexplained 15 to 26% gap at 2048 bits (section 10). The quadratic-residue symbol in `sqft3_fast.c` is a simple quadratic algorithm (chosen to keep person names out of the code), slower than GMP's at large sizes; its cost is included and reported separately.
9. The f = 1 chain (section 4) is up to about 2.5 times slower per round than the paper's e, f, g chain on adversarial n with a large power of 3 in n^2 - 1. This affects running time only.
10. Not resolved from the source: the survey reads the Damgard-Frandsen report as BRICS RS-03-9, the paper's reference list (reading A) as RS-03-8; Wikipedia's figure 16/336442^t for SQFT3 (reported by reading B) differs from the paper's 16/331776^t, most likely a typo there. Neither affects this specification.
11. Not part of this specification and not validated here: SQFT_subs, the shortcut that skips the computation of i, threads, lazy reduction of the window products, and the 3-squaring variant (7.2, 7.3).
