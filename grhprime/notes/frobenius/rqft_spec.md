# RQFT: the random quadratic Frobenius test of Grantham, as an implementable specification

Compiled 27 Nov 2026 for the grhprime project. Companion files in this folder: `rqft_ref.py` (reference, follows section 2 line by line), `rqft_fast.c` (fast evaluation of section 5 and a literal evaluation, C with GMP), `rqft_test.py` (test driver), `rqft_test_log.txt` (output of the test runs quoted in sections 7 and 8), `rqft_vectors.jsonl` (test vectors, section 6.3).

This text was written in two sessions of the same task (the first was cut off). Everything in it was re-checked in the second session: the source was read again in full, the programs were reviewed line by line, the binary used for all logs was rebuilt from `rqft_fast.c` and compared (identical machine code), and the decisive tests were run again with new seeds. Section 7 says which log comes from which run.

## 0. Sources, status, conventions

**Source.** J. Grantham, "A probable prime test with high confidence", J. Number Theory 72 (1998) 32-47, read in full at https://arxiv.org/html/1903.06823v1 (arXiv:1903.06823v1 of 15 Mar 2019) on 27 Nov 2026. Called "the source" below. Every statement attributed to it was read in the full text; formulas were checked against the LaTeX annotations of the page's MathML, because plain-text extraction of that page drops root signs and fraction bars (for example the bound min{B, sqrt(n)} in step 1 of the test). Status of everything attributed to the source: VERIFIED (full text).

**Companion paper.** J. Grantham, "Frobenius pseudoprimes", Math. Comp. 70 (2001) 873-891, https://arxiv.org/html/1903.06820v1 . Sections 5 and 7 were read (definition of the strong Frobenius test by a "square root step", Theorems 5.1 to 5.7, Theorem 7.1); the rest was not read. It is not needed for the algorithm: the source restates what it uses (its Lemma 4.8). Its section 7 leaves the fast evaluation of the strong test to the source.

**Not from the sources.** Sections 3.3, 4.6 and 5 contain statements derived here. They are marked "derived here" and each is backed by a proof given there and a numerical check named next to it. Remarks recalled from memory are marked UNVERIFIED (memory); one fact about the installed library that could not be checked is marked UNVERIFIED (section 6.2).

**Restatement.** The mathematics is restated in my own notation; nothing below is a quotation. Where the source's text has a misprint or leaves a choice open, section 2.2 and section 4.6 say so.

**Notation.**

- n: the odd integer under test, n >= 3. (a/n): Jacobi symbol.
- (b, c): the random pair. f(x) = x^2 - b x - c. D = b^2 + 4c (discriminant of f).
- R = (Z/nZ)[x]/(f(x)); an element u1 x + u0 is written as the coefficient pair (u1, u0). "u lies in Z/nZ" means u1 = 0.
- sigma: the ring automorphism of R with sigma(x) = b - x. x sigma(x) = -c and x + sigma(x) = b.
- B = 50000: the trial-division bound. There are 5133 primes up to B; their product has 71749 bits.
- n^2 - 1 = 2^r s with s odd.
- selfridge: the time of (1 + o(1)) log2 n multiplications modulo n (source, section 3). The unit does not distinguish squarings from general multiplications.

## 1. Summary for the lead

1. One iteration of the test is: trial division by all primes up to 50000, a perfect-square test, a search for a random pair (b, c) with (D/n) = -1 and (-c/n) = +1 (with three gcd exits), and three checks in R: x^((n+1)/2) lies in Z/nZ; x^(n+1) = -c; a strong-type condition on x^s, x^(2^j s) with j <= r - 2. Section 2 gives every step.
2. Theorem 2.6 of the source: an odd composite is accepted with probability less than 1/7710 = 1.2970e-4. This is **above** 1e-4. One iteration plus one strong (Miller-Rabin) round with an independent uniform base gives less than 1/30840 = 3.2425e-5. Two iterations give less than 7710^-2 = 1.68e-8.
3. The number 1/7710 depends on the details: B = 50000 exactly as the trial-division bound (the project's bound 997 would leave a proven bound of only about 4/997), the square test before the pair search, uniform pairs drawn afresh, the gcd exits, and step S3. Section 3.4 lists what must not be changed.
4. Cost. The source proves "at most 3 selfridges" with a chain of triples (3 multiplications per bit, of which 2 squarings, plus chain additions of 8 multiplications each). Section 5 gives an evaluation with the same count and no chain additions: a binary ladder for an element of norm one (1 squaring + 1 multiplication + 2 reductions per bit) and one ordinary modular power of -c (1 squaring + 1 reduction per bit). The two halves are independent, so they can run on two threads.
5. Measured (section 8, GMP 6.3.0, thread CPU time, minimum of 25 or 60 repetitions interleaved with `mpz_powm(a, (n-1)/2, n)` for a full-width base, loaded machine): one complete iteration (trial division to 50000, square test, four pair draws, S3 to S5) costs 3.15 to 3.19 `mpz_powm` at 1024 bits, 2.95 to 3.00 at 2048 bits and 2.84 to 2.97 at 4096 bits; the three ring steps alone 2.82 to 2.96. One iteration plus a strong round (3.24e-5) is therefore about 4.2 / 4.0 / 3.9 `mpz_powm`, or about 2.1 to 2.3 of wall time on two threads (estimate). The source's own method costs about 3.3 to 3.5 (with windows; model from timed parts).
6. Checks (section 7): no prime was rejected (20,026 primes of 40 to 600 bits with 600,685 qualifying pairs, every prime up to 699 with every pair, 170 more primes of 64 to 4106 bits; a first-session run with other primes gave the same); reference and fast program agree on 111,500 random cases with all intermediate values, on every pair for every odd n up to 121, and at 2826 to 4106 bits; a third implementation written separately from the source agrees with both; the fast program agrees with its literal evaluation on every pair for every odd n up to 399; exact counts for every odd n up to 699 respect the counting bounds of the source's lemmas; the sampler reproduces exact acceptance rates down to 5e-5; and no composite with all prime factors above 50000 was accepted among 9.1 million qualifying random pairs (about 1180 would be expected at the rate 1/7710).

## 2. The algorithm (normative)

### 2.1 One iteration

Input: an odd integer n >= 3 and a source of random pairs. Output: COMPOSITE (always correct) or PROBABLE PRIME.

```
S1  Trial division.  For every prime p <= min(B, floor(sqrt(n))): if p divides n, return COMPOSITE.
S2  Square test.     If n is a perfect square, return COMPOSITE.

    Repeat at most B times:
P1      draw b and c independently and uniformly from {1, ..., n-1};  D = b^2 + 4c.
P2      if one of gcd(D, n), gcd(b, n), gcd(c, n) is greater than 1 and smaller than n: return COMPOSITE.
P3      if (D/n) = -1 and (-c/n) = +1: leave the loop; this pair "qualifies".
    If B pairs were drawn and none qualified: return PROBABLE PRIME.

    With the qualifying pair, in R = (Z/nZ)[x]/(x^2 - b x - c):
S3  w = x^((n+1)/2).  If w is not in Z/nZ: return COMPOSITE.
S4  y = x^(n+1) (the square of w).  If y != -c: return COMPOSITE.
S5  If x^s = 1, or x^(2^j s) = -1 for some j with 0 <= j <= r-2: return PROBABLE PRIME.
    Otherwise return COMPOSITE.
```

All equalities in S3 to S5 are equalities in R, that is, of coefficient pairs: "= -c" means (0, n - c), "= 1" means (0, 1), "= -1" means (0, n - 1).

The source calls S1 to S5 with a given pair the Quadratic Frobenius Test QFT(b, c) and the whole procedure one iteration of the Random Quadratic Frobenius Test. If several iterations are run, S1 and S2 are done once (source, remark after the definition).

### 2.2 Points where this text fixes something the source leaves open or states differently

1. **Order of S1, S2 and the pair search.** The source writes the pair search as step 1 of the RQFT and "perform the QFT" as step 2, and S1, S2 are the first two steps of the QFT. Read literally, a perfect square n = m^2 would reach the pair search first; no pair has (D/n) = -1 for a square, so unless a gcd happens to be proper the search ends after B draws with PROBABLE PRIME. For n = p^2 with p large that happens with probability close to 1. The source's Proposition 2.4 and Corollary 2.5, on which the bound for the pair search rests, assume that n is not a perfect square. So S2 must precede the pair search for the theorem to hold as stated. S1 only ever rejects true composites, so doing it first as well changes no probability; it also saves the pair search.
2. **A pair with a proper gcd and with good symbols.** Only gcd(b, n) can be proper while both symbols are nonzero. The source's wording ("if the latter case occurs before the former") does not say what happens when both occur for the same pair. Here P2 comes first: COMPOSITE. This is correct (a proper divisor is exhibited) and can only lower the acceptance probability.
3. **gcd equal to n.** Only gcd(D, n) can equal n (b and c are below n). Then (D/n) = 0, the pair does not qualify, and the next pair is drawn.
4. **Range of b and c.** The source draws 1 <= b, c < n in the algorithm but counts pairs modulo n in the theorem (in the definition of "passes with probability alpha" it even writes 0 <= b, c <= n). Pairs with b = 0 can pass the QFT (for n = 91 the nine passing pairs modulo n all have b = 0; section 7.5), so this matters in principle. Section 3.3 shows that the bound holds for the algorithm as written above.
5. **PROBABLE PRIME without evidence.** After B failed draws the source returns PROBABLE PRIME so that a prime is never rejected and the running time is bounded. For a non-square composite the probability of this event is below (3/4)^B = 10^(-6247). For n = 3 no pair with b >= 1 qualifies, so n = 3 always ends this way.
6. **Small n.** For n < B^2 = 2.5e9, S1 tries every prime up to sqrt(n), so a survivor is prime; the remaining steps still run and are passed.

### 2.3 Per-pair interface used by the two programs and by the vectors

Both programs expose the procedure for one given pair with 1 <= b, c < n, in the order S1, S2, P2, P3, S3, S4, S5, and report

- verdict: `composite`, `probable_prime` or `skip` (the pair does not qualify: draw the next one);
- stage: `trial`, `square`, `gcd`, `symbols` (skip), `step3`, `step4`, `step5` (composite), `pass`;
- j: on `pass`, -1 if x^s = 1, otherwise the j >= 0 with x^(2^j s) = -1;
- w = x^((n+1)/2) and y = x^(n+1) as coefficient pairs, whenever S3 was reached (y is reported even if S3 fails, for differential testing; the test does not use it then).

A full iteration is the loop over pairs (function `rqft` in the reference).

## 3. The theorem

### 3.1 Statement

Let M(n) be the number of pairs (b, c) modulo n with [(D/n) = -1 and (-c/n) = +1], or 1 < gcd(D, n) < n, or 1 < gcd(c, n) < n. Say that n passes with probability alpha if the number of pairs modulo n for which QFT(b, c) returns PROBABLE PRIME equals alpha M(n).

- Proposition 2.1 of the source. An odd prime p passes QFT(b, c) for every pair with (D/p) = -1 and (-c/p) = +1. (Reason for S3 and for the limit j <= r-2: x^(p+1) = -c is a square in Z/p, so x^((p+1)/2) lies in Z/p, hence x^((p^2-1)/2) = (x^((p+1)/2))^(p-1) = 1.)
- Proposition 2.4. If n is an odd composite and not a perfect square, M(n) > n^2/4.
- Corollary 2.5. The pair search fails B times in a row with probability below (3/4)^B.
- **Theorem 2.6.** With B = 50000, an odd composite passes with probability less than 1/7710. Adding (3/4)^B for the failed pair search does not lift the total above 1/7710.

The source remarks that 1/7710 is slightly above 17/2^17 = 2^-13 + 2^-17, the limit of its analysis, and that without the requirement (-c/n) = +1 and step S3 only 1/495 can be proven.

### 3.2 How the proof distributes the bound (all with B = 50000)

| Shape of the composite n | Lemma of the source | Bound on alpha | Value |
|---|---|---|---|
| has a prime factor <= B, or is a perfect square | steps S1, S2 | 0 | 0 |
| p^2 divides n for a prime p (so p > B) | 2.7: c^(n-1) = 1 mod p^k has at most gcd(n-1, p-1) solutions | 4/p | < 8.0e-5 |
| squarefree, even number k of prime factors | 2.8, 2.9, 2.10: some prime has (D/p) = +1 | 2/B | 4.0e-5 |
| squarefree, k = 3 | 2.9 and 2.11 | 4/B^2 + 3(B^2+1)/(2(B^4-3B^2)) | 2.2e-9 |
| squarefree, k odd, k >= 5 | 2.9 and 2.12 | 2^-(3k-2) + 2^-(4k-3) + 4/B^2 | k = 5: 1.2970131e-4; k = 7: 1.94e-6 |

The maximum is the case k = 5: 2^-13 + 2^-17 + 4/B^2 = 1.2970131e-4 < 1/7710 = 1.2970169e-4. The margin is 3.8e-10, a relative 2.9e-6. The term 4/B^2 uses B; the constant 1/7710 would already fail for B below 44957.

Counting statements inside the proof that do not depend on B, for squarefree n = p_1 ... p_k (used in section 7.5 as exact checks):

- Lemma 2.8: for a prime p | n there are at most (p-1)/2 pairs modulo p with (D/p) = +1 for which x^(n+1) = -c can hold modulo (p, f). Hence, for a fixed pattern of the symbols (D/p_i), the number of passing pairs modulo n is at most the product of (p-1)/2 over the primes with symbol +1 and of p(p-1)/2 over the primes with symbol -1.
- Lemma 2.11 (k = 3, all symbols -1): at most k_1 k_2 k_3 / 8 passing pairs, k_i = gcd(n - p_i, p_i^2 - 1).
- Lemma 2.12 (k odd, all symbols -1): at most [1 + (2^(Jk) - 1)/(2^k - 1)] G / 2^k passing pairs, where G is the product of gcd(p_i^2 - 1, s) and 2^(J+1) is the largest power of two dividing every p_i^2 - 1. The worst case of the whole theorem is here: k = 5, J = 2, every prime factor 3 or 5 mod 8, and every (p_i^2 - 1)/8 dividing n^2 - 1 (then G is about n^2/8^k and the count is about n^2 (2^-(3k) + 2^-(4k-1))).
- Theorem 4.1 of the source: if n^2 / (2^(k(J+1)) G) > B / 2^(3k+1), then alpha < 4/B. So a composite with acceptance probability near 2^-13 must have p^2 - 1 dividing n^2 - 1 up to a small cofactor for every prime p | n; the source notes that such numbers have proven hard to construct.

### 3.3 The bound for the algorithm exactly as written in section 2 (derived here)

The algorithm draws from {1..n-1}^2, not from all residues, and it has a third gcd exit, gcd(b, n), which is not in the definition of M(n). Let M_alg(n) be the number of pairs in {1..n-1}^2 that end the search (proper gcd in P2, or qualifying in P3), and pass_alg(n) the number of pairs in {1..n-1}^2 that qualify and pass S3 to S5.

- pass_alg(n) is at most the number of passing pairs modulo n that the lemmas bound.
- A pair in {1..n-1}^2 does not end the search only if both symbols are nonzero and not (-1, +1) (at most (3/4) phi(n)^2 pairs, by the count in the proof of Proposition 2.4) or n divides D (at most n - 1 pairs). With phi(n) <= n - sqrt(n) for composite n: M_alg(n) >= (n-1)^2 - (3/4)(n - sqrt(n))^2 - (n - 1) = n^2/4 + (3/2) n^(3/2) - (15/4) n + 2 > n^2/4 for n >= 9.
- So for every odd composite non-square n, pass_alg / M_alg < 4 pass / n^2, which is the quantity each lemma bounds, and one draw fails to end the search with probability below 3/4.
- Total: P(PROBABLE PRIME) < (3/4)^B + (bound of section 3.2) < 1/7710.

Checked numerically: M_alg(n) > n^2/4 for every odd non-square composite n <= 699 (section 7.5).

### 3.4 What an implementation must not change (each item would void the proof as written)

1. The trial-division bound. Every prime up to 50000 must be tried (or the gcd with their product taken). With a smaller bound B0 the same lemmas give only max(4/B0, 2^-13 + 2^-17 + 4/B0^2): for B0 = 997 that is 4.0e-3.
2. S2 before the pair search (section 2.2, item 1).
3. The pair is drawn afresh, both components, uniformly from {1..n-1}, until it ends the search. The proof needs the pair that ends the search to be uniform among the pairs it counts (M(n)); keeping c and redrawing only b (or the reverse) gives a different distribution, and the theorem's margin (a relative 2.9e-6, section 3.2) leaves no room for a perturbation argument. Such a variant, or fixing a small c or a small non-residue D (as the tests of Damgard-Frandsen and Seysen do), is a different test that needs its own proof.
4. The gcd exits for D and c. They are part of M(n): relative to the pairs with good symbols alone the proof gives only (bound) * (n/phi(n))^2, which exceeds 1/7710 by a relative 2e-4 when the prime factors are near 50000.
5. Step S3 and the condition (-c/n) = +1 (without them the source proves only 1/495).
6. S5 must be the strong condition (x^s = 1, or x^(2^j s) = -1 for some j), not merely x^(n^2-1) = 1. The upper limit j <= r - 2 itself is not an extra constraint (derived here): once S3 has passed, x^(2^(r-1) s) = x^((n^2-1)/2) = w^(n-1) with w in Z/nZ, and w^(n-1) = -1 mod n is impossible for odd n (it would need v2(p-1) > v2(n-1) for every prime p | n, while n = 1 modulo the smallest 2^v2(p-1)). So a scan up to j = r - 1 decides identically. Checked for all odd n < 3001 (`rqft_test.py identities`).
7. S4 must compare with -c itself, not only test that x^(n+1) lies in Z/nZ.

On the random source (general facts, not from the source): "uniform" means exactly uniform on {1..n-1}, for example by rejection sampling of bit strings below n - 1; a sampler whose pairs are each within statistical distance delta of the uniform distribution on {1..n-1}^2 changes the acceptance probability by at most B delta (B = the maximal number of draws), which is negligible for delta = 2^-64 but should then be stated. The draws must be independent of the choice of n.

Allowed without touching the proof: any way of computing the same ring elements (sections 4, 5); skipping the computation of gcd(b, n) for pairs whose symbols already disqualify them (then the set of search-ending pairs is exactly the set counted by M(n) restricted to b, c >= 1, and passing pairs are a subset of the lemmas' pairs); a larger B.

### 3.5 Combinations

For a fixed composite n the acceptance events of independent procedures are independent, so bounds multiply.

| Procedure | Proven bound for every odd composite n | Selfridges |
|---|---|---|
| one iteration | < 1/7710 = 1.2970e-4 (not below 1e-4) | 3 |
| one iteration + one strong round, uniform base in [1, n-1] | < 1/30840 = 3.2425e-5 | 4 |
| two iterations | < 7710^-2 = 1.68e-8 | 6 |

## 4. The source's way to do it in 3 selfridges (section 3 of the source)

### 4.1 Accounting rules of the source

One selfridge is (1 + o(1)) log2 n multiplications modulo n. A modular inverse and a Jacobi symbol count as O(1) multiplications, an addition as o(1). A strong probable-prime test costs at most 1 selfridge (Proposition 3.1). Squarings count as multiplications.

### 4.2 Ring multiplication (Proposition 3.2): 5 multiplications

(d x + e)(f x + g) = (d g + e f + b d f) x + (e g + c d f). Compute the five products d f, e g, b (d f), c (d f), (d + e)(f + g); then d g + e f + b d f = (d+e)(f+g) + b d f - d f - e g.

### 4.3 The triple (A_j, B_j, C_j) (Proposition 3.3)

Definitions, all three in Z/nZ:

    A_j = x^j + (b - x)^j,     B_j = (x^j - (b - x)^j) / (2x - b),     C_j = c^j.

(These are the Lucas sequences V_j, U_j with parameters P = b, Q = -c, and (-1)^j Q^j.) Start values: (A_0, B_0, C_0) = (2, 0, 1), (A_1, B_1, C_1) = (b, 1, c). Needed constants: 2^-1 mod n and D = b^2 + 4c.

    chain addition   A_{j+k} = (A_j A_k + D B_j B_k) / 2
                     B_{j+k} = (A_j B_k + A_k B_j) / 2
                     C_{j+k} = C_j C_k                              source's count: 8 multiplications
    doubling         A_{2j}  = A_j^2 - 2 (-1)^j C_j
                     B_{2j}  = A_j B_j
                     C_{2j}  = C_j^2                                3 multiplications
    back to R        x^j     = B_j x + (A_j - b B_j) / 2            2 multiplications

The 8 of a chain addition are A_j A_k, B_j B_k, D (B_j B_k), A_j B_k, A_k B_j, C_j C_k and two multiplications by 2^-1. The term 2 (-1)^j C_j is obtained by additions. With an addition chain for j that has (1 + o(1)) log2 j steps of which o(log j) are not doublings (the source cites Knuth, The Art of Computer Programming vol. 2, 2nd ed., pp. 444-451), the triple costs (3 + o(1)) log2 j multiplications.

Special case used below, chain addition with k = 1:

    A_{j+1} = (b A_j + D B_j) / 2,    B_{j+1} = (A_j + b B_j) / 2,    C_{j+1} = c C_j.

### 4.4 Steps S3 and S4 (Theorem 3.4)

Case n = 1 mod 4. Write n - 1 = 2^r' s' with s' odd, t = (s' - 1)/2. Then r = r' + 1 and s = 2^(r'-1) s'^2 + s' = s' (n+1)/2.

1. Compute the triple at t by an addition chain.
2. Triple at s' = 2t + 1: one doubling and one chain addition with the triple at 1 (11 multiplications).
3. r' - 1 doublings: triples at 2 s', 4 s', ..., 2^(r'-1) s' = (n-1)/2.
4. x^((n-1)/2) from (A, B) (2 multiplications); times x gives w = x^((n+1)/2) (the source counts a full ring multiplication, 5). S3: is the x-coefficient of w zero?
5. S4: square w in R (5 multiplications) and compare with -c.

Case n = 3 mod 4. Write n + 1 = 2^r' s', t = (s' - 1)/2. Then r = r' + 1 and s = 2^(r'-1) s'^2 - s' = s' (n-1)/2. Steps 1 to 3 as above; the r' - 1 doublings now end at 2^(r'-1) s' = (n+1)/2, so w is read off the last triple directly; S4 as above.

Total for S3 and S4 in the source's count: (3 + o(1)) log2 t + 3 r' + O(1) = (3 + o(1)) log2 n multiplications.

### 4.5 Step S5 (Theorem 3.4, continued)

S5 is needed only if S4 passed, and then x^n = b - x = sigma(x), so x^(n m) = sigma(x^m) for every m (Lemma 4.8 of the companion paper, quoted in the source). The source uses the exponent identities

    n = 1 mod 4:   s = n t + t + (n-1)/2 + 1,      2^(e+1) s = n 2^e s' + 2^e s'
    n = 3 mod 4:   s = n t - t + (n+1)/2 - 1,      2^(e+1) s = n 2^e s' - 2^e s'

to write, for n = 1 mod 4, x^s = sigma(x^t) x^t x^((n-1)/2) x and x^(2^(e+1) s) = sigma(x^(2^e s')) x^(2^e s'), where x^t, x^((n-1)/2) and x^(2^e s') come from triples already computed (2 multiplications each), sigma costs 1 multiplication, and the products are ring multiplications: 18 + o(1) multiplications for x^s (22 for the test x^s = +-1) and 8 + o(1) for each x^(2^(e+1) s). For n = 3 mod 4 it says to proceed in the same way. It then finds the j of S5 by binary search over the exponents (if x^(2^j s) = 1 all higher ones are 1; if it is neither 1 nor -1 no lower one is -1), in at most log2 r + 1 evaluations, so S5 costs O(log log n) multiplications.

### 4.6 Corrections and simplifications (derived here; checked by `rqft_test.py identities`)

1. **Misprint.** For n = 3 mod 4 the source prints "2^e s = n 2^e s' - 2^e s'". The correct identity is 2^(e+1) s = n 2^e s' - 2^e s' (as in the other case). Checked for all odd n < 20001.
2. **Division.** For n = 3 mod 4 the identities contain a minus sign in the exponent, so x^s and x^(2^(e+1) s) are quotients, for example x^(2^(e+1) s) = sigma(u)/u with u = x^(2^e s'). The source does not spell this out. No inversion is needed: sigma(u)/u = -1 is the same as u + sigma(u) = 0, which is A_{2^e s'} = 0 mod n.
3. **The products with sigma are norms.** For n = 1 mod 4, sigma(u) u = (-c)^m for u = x^m. So x^(2^(e+1) s) = (-c)^(2^e s') and x^s = (-c)^t w. Nothing has to be multiplied in R, and no binary search is needed: the values (-c)^(2^e s') = +-C_{2^e s'} are already in the chain of doublings.

Resulting form of S5 in terms of the triples (valid after S3 and S4 have passed; w is the element of Z/nZ from S3):

    n = 1 mod 4:   accept with j = -1 if w (-c)^t = 1;  with j = 0 if w (-c)^t = -1;
                   with j = e + 1 if (-c)^(2^e s') = -1 for some 0 <= e <= r' - 2;  else reject.
    n = 3 mod 4:   accept with j = -1 if B_{s'} = 0 and A_{s'} =  2 w (-c)^t;
                   with j = 0  if B_{s'} = 0 and A_{s'} = -2 w (-c)^t;
                   with j = e + 1 if A_{2^e s'} = 0 for some 0 <= e <= r' - 2;  else reject.

Here (-c)^m = (-1)^m C_m. In words, for n = 1 mod 4 step S5 is exactly the strong probable-prime test of n to the base w (x^s = w^s' and x^(2^j s) = w^(2^j s'), with r - 2 = r' - 1), and for n = 3 mod 4 it is a strong Lucas condition (A_{2^e s'} = 0) sharpened at the bottom level. The function `triple_eval` in `rqft_test.py` implements sections 4.3, 4.4 and this form of S5 with a binary chain (doubling, and chain addition with k = 1) and agrees with the reference on every pair tried (section 7.3).

### 4.7 Operation count per bit for the source's method

M = product of two residues, S = squaring, R = reduction of a double-length product modulo n.

| Step | Products | Reductions | Remarks |
|---|---|---|---|
| doubling | 2 S + 1 M | 3 | plus two additions for -2 (-1)^j C_j |
| chain addition, general | 6 M | 6, or 4 if A_j A_k + (D B_j) B_k and A_j B_k + A_k B_j are each reduced once | the source counts 8, with the two halvings; a halving is a shift after adding n to an odd value |
| chain addition with k = 1 | 4 M (b A_j, D B_j, b B_j, c C_j) | 3 | |
| chain addition with a table entry (A_k, B_k, D B_k, C_k) | 5 M | 3 | |
| x^j from (A_j, B_j) | 1 M | 1 | |

Per bit of n: 2 S + 1 M + 3 R for the doublings, plus the chain additions: (4 M + 3 R)/2 per bit on average with a plain binary chain, or (5 M + 3 R)/(w + 1) per bit plus a table of 2^(w-1) triples with windows of w bits. The "3 selfridges" are reached only asymptotically.

### 4.8 The source's method as pseudocode (binary chain; this is `triple_eval` in `rqft_test.py`)

All arithmetic modulo n; h = (n + 1)/2 = 1/2 mod n; D = b^2 + 4c; the pair has passed P2 and P3. Elements of R are written (coefficient of x, constant).

    dbl((A, B, C), j) = (A^2 - 2 (-1)^j C,  A B,  C^2)          triple at 2j from the triple at j
    inc((A, B, C))    = (h (b A + D B),  h (A + b B),  c C)       triple at j+1 from the triple at j
    elt((A, B, C))    = (B,  h (A - b B))                         x^j from the triple at j

    base = n + 1 if n = 3 mod 4 else n - 1;  base = 2^r' s' with s' odd;  t = (s' - 1)/2;  m = (n + 1)/2
    T = (2, 0, 1); j = 0
    for each bit of t from the most significant:  T = dbl(T, j); j = 2j;  if the bit is 1: T = inc(T); j = j + 1
    Tt = T                                                         triple at t
    U[0] = inc(dbl(Tt, t))                                         triple at s'
    for e = 1 .. r'-1:  U[e] = dbl(U[e-1], 2^(e-1) s')            triple at 2^e s'
    Tm = U[r'-1] if n = 3 mod 4 else inc(U[r'-1])                  triple at m (U[r'-1] is at (n-1)/2 in class 1)
    w = elt(Tm);  y = elt(dbl(Tm, m))                              x^((n+1)/2) and x^(n+1)
    S3: w = (0, w0)                        else COMPOSITE
    S4: y = (0, -c), i.e. w0^2 = -c        else COMPOSITE
    qt = (-1)^t C(Tt)                                              (-c)^t
    n = 1 mod 4:  g = w0 qt;  j = -1 if g = 1;  j = 0 if g = -1;
                  else j = e + 1 for the least e in 0..r'-2 with v_e = -1, where v_0 = -C(U[0]) and v_e = C(U[e]) for e >= 1
    n = 3 mod 4:  (A, B) = first two entries of U[0];  j = -1 if B = 0 and A = 2 w0 qt;  j = 0 if B = 0 and A = -2 w0 qt;
                  else j = e + 1 for the least e in 0..r'-2 with A(U[e]) = 0
    no j found:   COMPOSITE (step 5);  otherwise PROBABLE PRIME

With windows instead of the binary chain, `inc` is replaced by a chain addition with a precomputed triple (A_k, B_k, D B_k, C_k) for odd k < 2^w, using the general addition formula of section 4.3; the sign in `dbl` needs the parity of the exponent of the triple being doubled.

## 5. Recommended evaluation (derived here; implemented in `rqft_fast.c`, function `qft_fast`)

### 5.1 Idea

Put Q = -c = x sigma(x) and z = x / sigma(x) = x^2 / Q. Then sigma(z) = 1/z, so z has norm one, and

    x^(2m) = Q^m z^m      for every m >= 0.

Powers of z are computed by the two-term ladder for V_m = z^m + z^(-m), which lies in Z/nZ and needs no constant except P = V_1; powers of Q are ordinary modular powers. This separates the work into a chain with 1 S + 1 M per bit and a power with 1 S per bit, with no chain additions and no dependence on the bits of the exponent beyond which of two products is formed.

The substitution and its polynomial appear in the proof of Theorem 5.5 of the companion paper, where they relate strong Frobenius and strong Lucas pseudoprimes: in its notation f = x^2 - P x + Q (so P = b and Q = -c here), it puts X = (P - x)/x, which is 1/z, and notes that X is a root of X^2 + (2 - P^2/Q) X + 1. Using this as the evaluation method, with the treatment of S3 and of the limit j <= r - 2 given below, is not in the source nor in the sections of the companion paper that were read. A Lucas-chain evaluation of the plain (not strong, without S3) quadratic Frobenius test of this shape is in Crandall and Pomerance, "Prime Numbers: A Computational Perspective", section 3.6: UNVERIFIED (memory).

### 5.2 Preconditions and set-up

The pair has passed P2 and P3, so gcd(b c D, n) = 1. (Only this coprimality is used; the values of the symbols are not.)

    Q  = n - c
    P  = b^2 / Q - 2  =  -(b^2 c^-1) - 2   mod n          one modular inverse
    class 3 (n = 3 mod 4):  n + 1 = 2^r' s'
    class 1 (n = 1 mod 4):  n - 1 = 2^r' s'
    t  = (s' - 1)/2,   k = 2^(r'-2) s' = (n + 1)/4 or (n - 1)/4          (r' >= 2 in both classes)

### 5.3 The chain

    V_0 = 2,  V_1 = P,   V_{2e} = V_e^2 - 2,   V_{2e+1} = V_e V_{e+1} - P.

Keep the pair (V_e, V_{e+1}); start at e = 1 with (P, P^2 - 2); for each further bit of k from the top:

    bit 0:  (V_e, V_{e+1}) -> (V_e^2 - 2,        V_e V_{e+1} - P)        e -> 2e
    bit 1:  (V_e, V_{e+1}) -> (V_e V_{e+1} - P,  V_{e+1}^2 - 2)          e -> 2e + 1

Each bit costs 1 S + 1 M + 2 R and two modular subtractions of constants. The binary expansion of k is the expansion of t, then a 1, then r' - 2 zeros, so the ladder passes through e = t, e = s', e = 2 s', ..., e = 2^(r'-2) s' = k. Facts used (z - 1/z = (b/Q)(2x - b) and z - 1 = (2x - b)/sigma(x) are units of R because gcd(b c D, n) = 1):

    (F1)  z^e lies in Z/nZ    <=>  z^(2e) = 1      <=>  2 V_{e+1} = P V_e;      then z^e = V_e / 2.
    (F2)  x z^e lies in Z/nZ  <=>  z^(2e+1) = 1    <=>  V_{e+1} = V_e;          then x z^e = V_e Q / b.
    (F3)  z^e = -1            <=>  V_e = -2 and V_{e+1} = -P.

Proofs. From V_{e+1} = z z^e + z^-1 z^-e and V_e = z^e + z^-e: z^e (z - 1/z) = V_{e+1} - V_e / z. Adding this to its image under sigma gives (z^e - z^-e)(z - 1/z) = 2 V_{e+1} - P V_e, which is (F1) since an element u of R lies in Z/nZ exactly if sigma(u) = u. Further V_{e+1} - V_e = z^(-e-1) (z^(2e+1) - 1)(z - 1), and x z^e lies in Z/nZ exactly if sigma(x)/z^e = x z^e, that is z^(2e+1) = 1; in that case, with rho = x z^e, V_e = rho/x + rho/sigma(x) = rho b / Q. This is (F2). For (F3), z^e = -1 gives the two values, and conversely they give z^e (z - 1/z) = -(z - 1/z).

### 5.4 Decisions, class 3 (n = 3 mod 4), k = (n+1)/4

Compute the chain up to (V_k, V_{k+1}), recording (V_t, V_{t+1}) on the way (for t = 0 it is (2, P)) and, for i = 0..r'-2, whether (V_e, V_{e+1}) = (-2, -P) at e = 2^i s'. Compute g = Q^k mod n. Then x^((n+1)/2) = g z^k.

    S3   passes  <=>  2 V_{k+1} = P V_k.            Then w = g V_k / 2.
    S4   passes  <=>  w^2 = Q.
    S5   j = -1  <=>  V_{t+1} = V_t  and  V_t Q =  w b
         j =  0  <=>  V_{t+1} = V_t  and  V_t Q = -w b
         j = i+1 <=>  (V_e, V_{e+1}) = (-2, -P) at e = 2^i s'        (0 <= i <= r' - 2)
         otherwise COMPOSITE.

Proof of S5. After S4, x^n = sigma(x), so x^(n-1) = 1/z. With s = s'(n-1)/2 = t (n-1) + (n-1)/2: x^s = z^-t w / x, so x^s = +-1 exactly if x z^t = +-w, which is (F2) at e = t. For j >= 1, x^(2^j s) = z^(-2^(j-1) s'), and r - 2 = r' - 1.

Remarks. Under S3 one has V_k^2 = 4 automatically, so S4 is equivalent to g^2 = Q, that is to Q^((n-1)/2) = 1: the Euler condition for -c. The program computes w and compares w^2 with Q literally.

### 5.5 Decisions, class 1 (n = 1 mod 4), k = (n-1)/4

Compute the chain up to (V_k, V_{k+1}) (no intermediate states are needed). Compute e1 = Q^t, then q_0 = e1^2 Q = Q^s' and q_i = q_{i-1}^2 = Q^(2^i s') for i = 1..r'-2; g = q_{r'-2} = Q^k. Then x^((n+1)/2) = g x z^k.

    S3   passes  <=>  V_{k+1} = V_k.                Then w b = g V_k Q    (w = g V_k Q / b).
    S4   passes  <=>  (w b)^2 = Q b^2               (that is w^2 = Q, equivalently g^2 = 1).
    S5   j = -1  <=>  (w b) e1 =  b                 (that is w Q^t =  1)
         j =  0  <=>  (w b) e1 = -b                 (that is w Q^t = -1)
         j = i+1 <=>  q_i = -1                      (0 <= i <= r' - 2)
         otherwise COMPOSITE.

Proof of S5. s = s'(n+1)/2, so x^s = w^s' and x^(2^j s) = w^(2^j s'); with w^2 = Q: w^s' = w Q^t and w^(2^j s') = Q^(2^(j-1) s') for j >= 1; r - 2 = r' - 1.

No inverse of b is needed for the decisions; w itself (for reporting) costs one more inverse.

### 5.6 Cost

Per bit of n: chain 1 S + 1 M + 2 R; power of Q 1 S + 1 R (plus whatever the exponentiation routine adds for its window; it can be any optimized routine); in total 2 S + 1 M + 3 R, the same count as the doublings of section 4.7, without chain additions. Fixed extras: one modular inverse (c^-1), about ten multiplications for the decisions, r' - 1 comparisons of residues (class 3) or r' - 2 squarings outside the exponentiation routine (class 1; if n - 1 is divisible by a high power of two these should be done in the same reduced representation as the power).

Measured split at 1024 bits (section 8): chain 1.87 `mpz_powm`, power of Q 1.00, everything else in S3 to S5 about 0.03.

### 5.7 Threads

- The chain and the power of Q share no data until the final comparisons. Two threads: wall time about that of the chain, 1.9 `mpz_powm` (not measured as wall time; this is the measured CPU split).
- If the iteration is combined with a strong round to get below 1e-4 (section 3.5), put the chain on one thread and the power of Q plus the strong round on the other: about 1.9 against 2.0 `mpz_powm`, so about 2 `mpz_powm` of wall time for a proven 3.24e-5.
- Inside the chain the two products of a step are independent, and in the source's method the three products of a doubling are independent, but a synchronization per bit (a few hundred nanoseconds of work per product at 1024 bits) is not practical on a loaded machine. Not tried.
- The pair search and S1, S2 are sequential and small (section 8).

### 5.8 Lazy reduction, squarings against multiplications

- The norm-one chain has no sum of products: each new value is one product minus a constant. Lazy reduction has nothing to merge there; the constant can be subtracted after the reduction, as the program does.
- Lazy reduction pays in the alternatives, and they still lose. Squaring in R directly, (u1 x + u0)^2 = (2 u1 u0 + b u1^2) x + (u0^2 + c u1^2), needs u1^2 reduced first and then two reduced sums: 2 S + 3 M + 3 R per bit. After completing the square (y = x - b/2, y^2 = D/4) it is 2 S + 2 M + 3 R. Both are worse than 2 S + 1 M + 3 R because b, c and D are full-size numbers. They are small only in tests that fix the polynomial, which this test must not do (section 3.4, item 3).
- In the source's method a chain addition drops from 6 M + 6 R to 5 M + 3 R with one reduction for A_j A_k + (D B_k) B_j and one for A_j B_k + A_k B_j when (A_k, B_k, D B_k, C_k) comes from a table. A sum of two products can exceed n 2^(64 L) (L limbs) when n uses its top limb fully, so the reduction needs either a spare bit in the top limb or one conditional subtraction of n from the high half first.
- Replacing the product V_e V_{e+1} by squarings, ((V_e + V_{e+1})^2 - V_e^2 - V_{e+1}^2)/2, costs 3 S + 2 R against 1 S + 1 M + 2 R; it would pay only if S < M/2, which never holds (measured S/M = 0.75 to 0.86, section 8).
- Measured primitive costs are in section 8; the reduction, not the product, is the largest single item at all three sizes (at 1024 bits S : M : R = 0.07 : 0.09 : 0.11 microseconds).
- Not evaluated: shorter Lucas chains for V (Montgomery's PRAC heuristics, the source's reference [10]) need fewer than 2 products per bit on average. How many fewer for a random exponent of 1000 to 4000 bits I do not know: UNVERIFIED (memory). They would also have to keep the intermediate states that class 3 needs (section 5.4), which a binary ladder gives for free.
- Single thread, the source's doublings alone (2 S + 1 M + 3 R per bit, no chain additions; measured 2.64 to 2.79 `mpz_powm`, section 8) are a lower limit for any evaluation with this operation count. The program's three ring steps take 2.82 to 2.96; most of the difference is the window multiplications that `mpz_powm` needs for the power of Q.

### 5.9 Pair search

- Literal cost per drawn pair: b^2 + 4c, two Jacobi symbols and one gcd (a symbol equal to 0 replaces the gcd test for D and for c). Expected number of draws for a prime n: 4 (exactly 4 if n = 1 mod 4, slightly more otherwise, since pairs with b = 0 are not drawn).
- One symbol can be saved (derived here; checked by `rqft_test.py identities`): (-c b^2 / n) equals (-c/n) if gcd(b, n) = 1 and is 0 if gcd(b, n) > 1 or gcd(c, n) > 1. So the two symbols (D/n) and (-c b^2 mod n / n) decide everything unless one of them is 0, and only then are gcds needed. Not implemented in `rqft_fast.c`.
- The inverse of c can be avoided by drawing c' uniformly and using c = 1/c' (a bijection of the units, with the same symbol (-c/n) and the same gcd exit); it costs 0.5% of an iteration at 1024 bits, so this is not worth a change of parametrization.

### 5.10 The recommended evaluation as pseudocode (this is `qft_fast` in `rqft_fast.c`)

All arithmetic modulo n; the pair has passed P2 and P3, so b, c and D = b^2 + 4c are units.

    Q = n - c                                     (-c)
    P = -(b^2 / c) - 2                            (z + 1/z for z = x^2/Q; one inverse)
    class 3 (n = 3 mod 4): n + 1 = 2^r' s';  class 1 (n = 1 mod 4): n - 1 = 2^r' s';  s' odd, r' >= 2
    t = (s' - 1)/2;  k = 2^(r'-2) s'  (= (n+1)/4 or (n-1)/4);  lt = bit length of t (0 if t = 0)

    chain (thread 1):
        class 3 only: if lt = 0 then (Vt, Vt1) = (2, P)
        (X, Y) = (P, P^2 - 2);  cnt = 1;  checkpoint          (V_1, V_2: the leading bit of k)
        for each further bit of k, from the most significant:
            bit 1:  (X, Y) = (X Y - P,  Y^2 - 2)
            bit 0:  (X, Y) = (X^2 - 2,  X Y - P)
            cnt = cnt + 1;  checkpoint
        (Vk, Vk1) = (X, Y)
      checkpoint, class 3 only (after cnt leading bits of k, (X, Y) = (V_e, V_(e+1)) with e = those bits;
      the leading bits of k spell t, then a 1, then r'-2 zeros, so e runs through t, s', 2 s', ..., 2^(r'-2) s'):
            if cnt = lt: (Vt, Vt1) = (X, Y)
            if cnt = lt + 1 + i with 0 <= i <= r'-2, no i recorded yet, and (X, Y) = (-2, -P): record i
    power (thread 2):
        class 3:  g = Q^k
        class 1:  e1 = Q^t;  q_0 = e1^2 Q;  q_i = q_(i-1)^2 for i = 1..r'-2 (record the least i with q_i = -1);  g = q_(r'-2)

    class 3:  S3: 2 Vk1 = P Vk                        else COMPOSITE (step 3)
              w = g Vk / 2
              S4: w^2 = Q                             else COMPOSITE (step 4)
              S5: Vt = Vt1 and Vt Q =  w b  ->  j = -1
                  Vt = Vt1 and Vt Q = -w b  ->  j = 0
                  recorded i                ->  j = i + 1
                  otherwise COMPOSITE (step 5)
    class 1:  S3: Vk1 = Vk                            else COMPOSITE (step 3)
              wb = g Vk Q                             (this is w b)
              S4: wb^2 = Q b^2                        else COMPOSITE (step 4)
              S5: wb e1 =  b  ->  j = -1;   wb e1 = -b  ->  j = 0;   recorded i  ->  j = i + 1;   otherwise COMPOSITE (step 5)

    full elements, only for differential tests (also when S3 fails):
        beta = b/Q;  z = beta x - 1;  1/z = -beta x + (P + 1)
        E = (beta Vk) x + (Vk1 - (P + 1) Vk)          (= z^k (z - 1/z))
        z^k = E (2x - b) Q / (b D)                     (1/(z - 1/z) = Q (2x - b)/(b D), since (2x - b)^2 = D)
        x^(2k) = g z^k;  w = x^(2k) in class 3, w = x x^(2k) in class 1;  y = w^2   (products in R as in section 4.2)

The chain needs only P, 2 and their negatives as constants; the comparisons with (-2, -P) are on reduced residues, so they cost nothing in a Montgomery representation if -2 and -P are converted once.

## 6. Programs and data

### 6.1 `rqft_ref.py`

Python integers only. `ring_mul`, `ring_pow` (left-to-right square and multiply), `ring_steps(n, b, c)` = S3, S4, S5 exactly as in section 2.1, `prescreen_stage` = S1, S2, `pair_stage` = P2, P3, `rqft_pair(n, b, c, bound, prescreen)` = one pair, `rqft(n, pairs, bound)` = one iteration with the caller's pairs. Command line: `python3 rqft_ref.py N B C`, or lines "N B C" on standard input (`--core` omits S1, S2).

### 6.2 `rqft_fast.c`

    cc -O2 -o rqft_fast rqft_fast.c $(pkg-config --cflags --libs gmp)

- `qft_fast`: section 5. The chain works on residues in Montgomery form with `mpn_sqr`, `mpn_mul_n` and the library's internal reduction kernels `__gmpn_redc_1` (below 43 limbs, that is below 2689 bits) and `__gmpn_redc_n` (from 43 limbs). These are exported but undocumented symbols of libgmp 6.3.0, as already used in `notes/ladder_bench2.c`. The switch at 43 limbs was meant to copy the installed library's own choice inside `mpn_powm`; the library's tuning file is not installed, so this is UNVERIFIED. It affects speed only: both kernels return the canonical residue, and both paths are tested (section 7.2). `-DPORTABLE_REDUCTION` replaces them by plain division. The power of Q is `mpz_powm`.
- `qft_literal`: S3, S4, S5 by square and multiply in R, a transcription of the reference.
- Modes: `pair` (lines "N B C" in, one result line out; `--core`, `--literal`, `--check` = run both evaluations and abort on any difference, `--novalues`), `mc` (random pairs for given n; counts), `exhaust LO HI` (all pairs for all odd n in a range, S1 and S2 omitted; `--allpairs` counts over all residues with good symbols, as in the theorem), `genprimes`, `bench`.
- Result line of both programs: `verdict stage j w1 w0 y1 y0`, with `-` for absent fields.

### 6.3 `rqft_vectors.jsonl`

One JSON object per line. Integers that can be large are decimal strings.

    id, kind (how the case was made), n_is_prime (true for the prime inputs), bits, n_mod_8,
    n, b, c,
    verdict ("composite" | "probable_prime" | "skip"), stage (section 2.3), j (integer or null),
    w = [w1, w0] = x^((n+1)/2) and y = [y1, y0] = x^(n+1) as coefficient pairs, or null if S3 was not reached.

Every vector was computed by the reference and by both evaluations of the C program, with identical results, and reproduced by the independent evaluation `rqft_indep.py` (section 6.4).

Content (`rqft_test.py vectors FILE 2026`, second session):

- 318 vectors; n from 64 to 2048 bits (85 of 64..127 bits, 103 of 128..511, 55 of 512..1023, 58 of 1024..2047, 17 of exactly 2048); n mod 8: 1 in 105, 3 in 44, 5 in 73, 7 in 96.
- 150 with n prime (`n_is_prime`; probable primes, section 9): one prime of each class mod 8 at 19 sizes from 64 to 2048 bits, 2^e - 1 for e = 89, 107, 127, 521, 607, 1279, and k 2^e +- 1 with e = 62, 100, 200, 400, 800, 1600 (large r'; the accepting index j reaches 1599). Of these, 112 have a qualifying pair (all `probable_prime/pass`) and 38 a pair that does not qualify (`skip/symbols`).
- 168 with n composite: products of 2, 3, 4 primes above 50000 (qualifying pairs, rejected in S3); 38 accepted composites n = p q with q = j' (p-1) - 1 and constructed passing pairs, 72 to 2041 bits, accepting index j = -1 (14), 0 (14) and 1, 2, 5, 9, 11, 14, 19, 29 (p - 1 divisible by up to 2^30); composites with the same construction rejected only in S4 (14) or only in S5 (14); numbers of the form (6m+1)(12m+1)(18m+1); p^3 and p^2 q; perfect squares (10); a prime factor 3, 49999 or a random one below 50000 (15); a proper gcd with b, c or b^2 + 4c (15); n dividing b^2 + 4c (no proper divisor, so `skip`); non-qualifying pairs.
- Outcomes: probable_prime/pass 150, composite/step3 53, step4 14, step5 14, trial 15, square 10, gcd 15, skip/symbols 47. The values w and y are present in the 231 vectors that reach S3.

### 6.4 `rqft_test.py`, `rqft_indep.py`

`rqft_test.py` is the test driver (subcommands `small`, `primes`, `agree`, `bigagree`, `identities`, `lemmas`, `mc`, `mccheck`, `scaled`, `search`, `vectors`; its docstring says what each does; it calls the binary named by the environment variable `RQFT_FAST`). `rqft_indep.py` is a third evaluation of one pair, written in the second session from the source alone: powers of x are read off powers of the companion matrix [[b, c], [1, 0]] (x^m = U_m x + c U_(m-1)), with a separately written symbol routine; it shares no code with `rqft_ref.py`.

## 7. Tests and results

All numbers below are copied from `rqft_test_log.txt`. The driver is `rqft_test.py` (command `rqft_test.py SUBCOMMAND ARGS`, binary from `rqft_fast.c`); arguments and seeds are given with each run. Runs marked [2] were made in the second session with the files as they are now. Runs marked [1] were made by the first session with the same binary (identical machine code) and the same code of the subcommand concerned; they are reused after review of that code. The log also keeps four first-session runs made with an earlier version of the driver; they agree with the [2] runs and are not counted below.

### 7.1 Every prime is accepted (task item i)

- [2] `primes 20000 2711`: 20000 random primes of 40 to 600 bits (size uniform; n mod 8 = 1, 3, 5, 7 in 4977, 4947, 5104, 4998 cases) and 26 special primes (2^e - 1 for e = 61, 89, 107, 127, 521, 607; the least prime k 2^e + 1 and k 2^e - 1 with odd k >= 3 for e = 40, 64, 96, 128, 200, 256, 300, 400, 500, 590).
  - Fast program, whole procedure with S1 and S2, 120 random pairs per prime: 2,403,120 pairs drawn, 600,685 qualified, 600,685 accepted; no gcd exit, no rejection in S1 to S5.
  - Fast against literal evaluation inside the binary, two qualifying pairs for every fourth prime: 10,014 pairs, equal, all accepted.
  - Reference, one qualifying pair for each of the 20,026 primes: all accepted; the result lines (verdict, stage, j, w, y) equal those of the fast program.
  - Accepting index j: -1 in 3338 cases, 0 in 3338, 1 in 6686, 2 in 3271, ..., up to 606 (the special primes).
- [2] `lemmas 699` (section 7.5): for each of the 124 odd primes p <= 699, every pair modulo p with symbols (-1, +1) passes, and there are exactly (p-1)^2/4 of them.
- [1] `small 121` (section 7.2): every pair 1 <= b, c < n for every odd n <= 121; no prime n is rejected for any pair.

### 7.2 The implementations agree (task item ii)

| Run | Inputs | Compared | Result |
|---|---|---|---|
| [2] `agree 52000 5101`, `agree 52000 5202` | 104,000 random (n, b, c), n of 22 to 685 bits: primes (31,206; about 60% with a qualifying pair), products of 2 to 5 primes above 50000, random odd n, a factor below 50000, prime powers and squares, forced gcd exits, (6m+1)(12m+1)(18m+1), the constructed family of section 7.4 (5407 pairs built to be accepted, 2756 built to fail only in S4, 2708 only in S5), edge pairs (b, c in {1, 2, n-2, n-1, (n+-1)/2}) | reference against fast program: verdict, stage, j, w and y | all equal; outcomes gcd 4671, square 2425, step3 34392, step4 2764, step5 2708, trial 7813, pass 27977, skip 21250 |
| [1] `agree 6000 303` | the same generator | the same | all equal |
| [1] `small 121` | all 295,240 pairs 1 <= b, c < n for all odd n in [3, 121], S1 and S2 omitted | reference against fast | all equal (pass 29536, step3 9868, step4 860, step5 18, gcd 116568, skip 138390) |
| [1] `rqft_fast exhaust 3 399 --check` | all 10,586,800 pairs for all odd n in [3, 399], S1 and S2 omitted | fast against literal evaluation in the binary, including w and y | all equal (pass 884814, step3 537268, step4 32352, step5 308) |
| [1] build with `-DPORTABLE_REDUCTION`: `exhaust 3 99 --check` and `agree 1500 404` | 161,700 pairs; 1500 random cases | plain-division reduction against literal and against the reference | all equal |
| [2] `bigagree 60 6060` | 60 cases with n of 2826 to 4106 bits (45 to 65 limbs, so the fast chain uses the block reduction `__gmpn_redc_n`, which no other test reaches): 20 primes, 10 products of 2 or 3 primes, and for 10 constructed n = p q one pair each that is accepted, fails only S4, fails only S5 | reference, fast and literal | all equal; outcomes pass 30 (20 prime, 10 composite), step3 10, step4 10, step5 10 |
| [2] `rqft_indep.py` | 3000 cases of the `agree` generator (seed 8801; 846 pass, 96 step4, 84 step5), 20,000 random small cases (seed 977), the 318 vectors | independent evaluation (section 6.4) against the reference | all equal |

So the two programs were compared on 111,500 random cases with full intermediate values (more than the 10^5 asked for), exhaustively on all pairs for all odd n up to 121 (reference against fast) and up to 399 (fast against literal), on both reduction kernels of the fast program, and against a third implementation written separately from the source.

### 7.3 The source's own method and the identities used (section 4)

[1] `identities 101 3000 5`:

- The chain-addition, doubling and x^j formulas of the triples (section 4.3) hold on 2437 random (n, b, c, j, k) with n up to 200 bits, computed against explicit powers of x and of b - x.
- The exponent identities of section 4.5, with the corrected form of section 4.6 item 1, hold for all odd n < 20001.
- w^(n-1) = -1 mod n has no solution for any w and any odd n < 3001 (section 3.4 item 6).
- The binary-chain triple evaluation `triple_eval` (sections 4.4, 4.6, 4.8) equals the reference on all 28,954 pairs with symbols (-1, +1), 0 <= b < n, for all odd n <= 101, and on 1908 qualifying random cases (772 pass, 990 step3, 72 step4, 74 step5).
- The two-symbol pair search of section 5.9 equals P2, P3 on all 171,700 pairs for odd n <= 121 and on 3000 random cases.

### 7.4 Composites built to pass, or to fail only in S4 or S5

To exercise S4, S5 and the accepting path on composites, the driver builds n = p q with q = m (p - 1) - 1 prime (m a small integer of either parity, q > 50000) and pairs chosen by the Chinese remainder theorem: modulo p a split polynomial with roots a, 1/a, modulo q an inert one whose root y has norm 1 and order dividing p - 1 (which divides q + 1); then c = -1 mod n, (D/n) = -1, (-c/n) = 1, and x^(n+1) = 1 = -c at both primes. Choosing the 2-parts of the orders of a and y equal gives an accepted composite with a prescribed index j; unequal 2-parts give a failure in S5 only; a split polynomial with two squares as roots gives a failure in S4 only. Every constructed case is confirmed by the reference before use. These composites are accepted only for their constructed pairs; their acceptance probability over random pairs is tiny.

### 7.5 Exact counts for all small n (the counting lemmas)

[2] `lemmas 699`: for every odd n in [3, 699], every pair modulo n with symbols (-1, +1) (b from 0) and every pair of the algorithm's sample space (1 <= b, c < n) was evaluated by the fast program. No violation of any counting statement:

- primes: all good pairs pass, (p-1)^2/4 of them (124 primes);
- M_alg(n) > n^2/4 (section 3.3) for all 213 non-square odd composites;
- Proposition 2.3 with equality, phi(n)^2/4 good pairs, for the 160 squarefree composites;
- Lemma 2.7's count for the 53 non-squarefree non-squares; Lemmas 2.8/2.9 for each of the 121 combinations (n, pattern of the symbols (D/p)) with a split prime that occur among passing pairs; Lemmas 2.11 and 2.12 for the 5 numbers that have passing pairs with all symbols -1;
- an independent count from local tables (Chinese remainder theorem) equals the enumeration for all 160 squarefree composites.

The largest values of 4 (passing pairs modulo n)/n^2 occur for tiny n (n = 15: 0.0178, n = 35: 0.0098); the algorithm's own acceptance probability pass_alg/M_alg is at most 0.0023 over all 213 non-square odd composites up to 699 (n = 35; then 65, 559, 377, 341 with 2.1e-3 to 8.8e-4; [2] `rqft_fast exhaust 3 699`) and is 0 for n = 15, 27, 39, 91 (for n = 91 all nine passing pairs modulo n have b = 0, which the algorithm never draws). For non-squarefree n the exact acceptance probability A satisfies A p^2 <= 0.0097, for products of two primes A p^2 <= 0.195, with p the smallest prime factor; the proven bounds are 4/p and 2/B (section 9 item 3).

These small n have prime factors below 50000, so S1 would reject them; the theorem says nothing about them, and their acceptance probabilities (up to 2.3e-3) are no contradiction to 1/7710.

### 7.6 Small prime factors: exact and sampled acceptance

- [2] `mccheck 2000000 7171` validates the sampling mode used in section 7.7: for ten composites with comparatively large acceptance probability (35, 65, 119, 143, 341, 377, 559, 671, 2465 = 5 17 29, 2911 = 41 71), the rate sampled from 2 million random pairs each agrees with the exact probability from full enumeration; largest deviation 1.58 standard deviations (for example n = 2465: exact 6.31e-5, sampled 77 of 1,461,238, expected 92.2; n = 2911: exact 1.95e-4, sampled 140 of 664,869, expected 129.9).
- [2] `scaled 3000000 41`: the shape of the worst case of Lemma 2.12 (five primes = +-3 mod 8, large G) with small primes, S1 and S2 omitted. For all 16 sets the exact number of all-inert passing pairs is below the Lemma 2.12 count bound, and the exact acceptance probability of the algorithm is at most 3.5e-6 (n = 11 19 41) for three factors, at most 1.9e-10 (n = 13 17 19 29 71) for five and 0 for the two seven-factor sets; sampling agrees (2 accepted where 2.1 are expected, 5 where 5.9, none where the expectation is below 0.1).
- [1] `search 51`: exact acceptance probabilities for all products of 2 odd primes below 600 (5778 numbers), 3 below 300 (35,990), 5 below 110 (98,280) and 7 below 60 (11,440), by a third counting method (exponents in cyclic groups, checked against the local tables on 48 cases). Largest acceptance probability: 2.30e-3 (5 7), 6.3e-5 (5 17 29), 1.66e-9 (11 17 19 37 41), 3.9e-14 (seven primes). The all-inert part, which Lemma 2.12 bounds by 2^-(3k-2) + 2^-(4k-3) (1.297e-4 for k = 5), is at most 7.0e-9 for k = 5 and 4.4e-14 for k = 7. No violation.

### 7.7 All prime factors above 50000: Monte Carlo (task item iii)

[2] `mc 1 4243`: 40 composites, every prime factor above 50000, each with 10^5 to 4 10^6 uniformly random pairs through P2 to S5 (fast program; S1 and S2 are passed by construction). Shapes: random products of two and of three primes (just above 50000, of 40 to 64 bits, of 100 to 256 bits) and the shapes singled out by the proof: p^3 and p^2 q (Lemma 2.7); products of two primes with p - 1 or p + 1 dividing q + 1 or q - 1 or p^2 - 1 (Lemmas 2.8, 2.9, the case with exactly one split prime); (6m+1)(12m+1)(18m+1) and three primes with the largest product of gcd(n - p_i, p_i^2 - 1) among 200,000 random triples (Lemma 2.11); five primes = +-3 mod 8 (J = 2) just above 50000 and the 5-set with the largest Lemma 2.12 count bound among 300,000 random 5-sets, and seven such primes (Lemma 2.12).

| shape (all prime factors > 50000) | number of n | bits | pairs drawn | proper gcd | qualifying | fail S3 | fail S4 | fail S5 | accepted | largest 95% upper limit for one n |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 primes just above 50000 | 6 | 32 | 6000000 | 694 | 1500619 | 1500606 | 13 | 0 | 0 | 1.2e-05 |
| 3 primes just above 50000 | 6 | 47..48 | 6000000 | 1016 | 1500312 | 1500312 | 0 | 0 | 0 | 1.2e-05 |
| 2 primes of 40..64 bits | 3 | 90..102 | 1500000 | 0 | 374948 | 374948 | 0 | 0 | 0 | 2.4e-05 |
| 3 primes of 40..64 bits | 3 | 147..171 | 1500000 | 0 | 374970 | 374970 | 0 | 0 | 0 | 2.4e-05 |
| 2 primes of 100..256 bits | 2 | 307..344 | 200000 | 0 | 50123 | 50123 | 0 | 0 | 0 | 1.2e-04 |
| 3 primes of 100..256 bits | 2 | 421..624 | 200000 | 0 | 49911 | 49911 | 0 | 0 | 0 | 1.2e-04 |
| L2.7: p^3 | 1 | 47 | 1000000 | 53 | 250073 | 250073 | 0 | 0 | 0 | 1.2e-05 |
| L2.7: p^2 q, q = 2p-1 | 1 | 48 | 1000000 | 94 | 249207 | 249207 | 0 | 0 | 0 | 1.2e-05 |
| L2.9: twin primes p (p+2) | 1 | 32 | 1000000 | 136 | 249624 | 125200 | 124424 | 0 | 0 | 1.2e-05 |
| L2.9: p (2p-1) | 1 | 33 | 1000000 | 101 | 249863 | 249863 | 0 | 0 | 0 | 1.2e-05 |
| L2.9: p (2p+1), p+1 divides q+1 | 1 | 33 | 1000000 | 86 | 249998 | 249998 | 0 | 0 | 0 | 1.2e-05 |
| L2.9: p q, q = 2(p-1)-1, p-1 divides q+1 | 1 | 33 | 4000000 | 364 | 1000222 | 875453 | 124769 | 0 | 0 | 3.0e-06 |
| L2.9: p q, q = (p^2+1)/2, q-1 divides p^2-1 | 1 | 46 | 1000000 | 48 | 250395 | 250392 | 3 | 0 | 0 | 1.2e-05 |
| L2.9: p q, p = 12 (q^2-1) + 1 | 1 | 51 | 1000000 | 71 | 249964 | 249963 | 1 | 0 | 0 | 1.2e-05 |
| L2.11: (6m+1)(12m+1)(18m+1) | 2 | 50 | 2000000 | 186 | 500166 | 500166 | 0 | 0 | 0 | 1.2e-05 |
| L2.11: 3 primes, largest prod gcd(n-p,p^2-1)/n^2 of 200000 random triples | 1 | 48 | 1000000 | 179 | 250405 | 250405 | 0 | 0 | 0 | 1.2e-05 |
| L2.12: 5 primes = +-3 mod 8 just above 50000 | 4 | 79 | 4000000 | 1179 | 998981 | 998981 | 0 | 0 | 0 | 1.2e-05 |
| L2.12: 5 primes = +-3 mod 8, largest Lemma-2.12 count bound of 300000 random 5-sets | 1 | 80 | 2000000 | 464 | 500390 | 500390 | 0 | 0 | 0 | 6.0e-06 |
| L2.12: 7 primes = +-3 mod 8 just above 50000 | 2 | 110 | 1000000 | 399 | 249152 | 249152 | 0 | 0 | 0 | 2.4e-05 |
| total | 40 | | 36400000 | 5070 | 9099323 | 8850113 | 249210 | 0 | 0 | |

Not one pair was accepted. If every one of these n were accepted with probability 1/7710, about 1180 acceptances would be expected among the 9.1 million qualifying pairs; for each single n the 95% upper confidence limit (3 divided by the number of pairs that end the search) is below 1/7710 (1.2e-5 for most, 1.2e-4 for the four large n with 10^5 draws). The first session's run `mc 1 31` (other random choices of the same shapes, earlier driver version) gave 9,098,238 qualifying pairs and 0 acceptances as well.

What the sampling can and cannot show. The exact counts of sections 7.5 and 7.6 suggest that for prime factors above 50000 the true acceptance probabilities are of the order of 10^-10 or far smaller, so no feasible sample can see an acceptance; the run confirms that the program does not accept such composites at anything like the proven rate, and section 7.6 confirms that the same sampler finds acceptance where it exists. The composites that would come close to 1/7710 (section 3.2, Theorem 4.1) are not known to exist with factors above 50000 (section 9 item 4).

## 8. Timing

**Setup.** `rqft_fast bench BITS CLASS REPS SEED`: Apple M4 Max (12 performance and 4 efficiency cores), GMP 6.3.0, `cc -O2`, one thread, under heavy unrelated load (load average 80 to 175 during the runs). n is a random prime of exactly BITS bits with n = CLASS mod 4. Each repetition times, with the thread CPU clock and in this order, one `mpz_powm(r, a, (n-1)/2, n)` with a random full-width base a, one complete RQFT iteration, the three ring steps alone, and the primitives; every quantity is the minimum over the repetitions. "Iteration" = S1 (one gcd with the product of the 5133 primes up to 50000) + S2 + four pairs through P2/P3 (three that do not qualify and one that does: four is the expected number of draws for a prime) + S3 to S5 by `qft_fast` (section 5). The program checks that every timed iteration returns PROBABLE PRIME.

**Results** (ratios to `mpz_powm` on the same n; ranges over two primes for each class mod 4; [1] and [2] as in section 7):

| bits | runs | `mpz_powm` ms | iteration ms | **iteration / powm** | S3..S5 / powm | chain / powm | power of Q / powm | S1 + S2 / powm | four pairs / powm |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | [1] 4 x 25 reps | 0.219..0.222 | 0.69..0.70 | **3.15..3.17** | 2.89..2.91 | 1.86..1.88 | 1.00 | 0.09 | 0.17 |
| 1024 | [2] 4 x 25 reps | 0.230..0.233 | 0.73..0.74 | **3.15..3.19** | 2.89..2.91 | 1.85..1.88 | 0.99..1.00 | 0.09 | 0.16..0.17 |
| 2048 | [1] 4 x 25 reps | 1.462..1.477 | 4.33..4.39 | **2.95..2.99** | 2.87..2.89 | 1.85..1.88 | 1.00 | 0.021 | 0.055..0.058 |
| 2048 | [2] 4 x 25 reps | 1.550..1.557 | 4.61..4.65 | **2.97..3.00** | 2.88..2.91 | 1.86..1.88 | 0.99..1.00 | 0.023 | 0.069..0.076 |
| 4096 | [1] 4 x 25 reps | 10.29..10.50 | 30.2..31.0 | **2.90..2.97** | 2.90..2.96 | 1.83..1.89 | 1.01..1.04 | 0.006 | 0.024 |
| 4096 | [2] 8 x 60 reps | 10.39..11.02 | 30.3..32.0 | **2.84..2.92** | 2.82..2.96 | 1.82..1.86 | 0.99..1.01 | 0.006 | 0.024 |
| 4096 | [2] 4 x 25 reps | 12.26..12.40 | 33.0..34.5 | (2.69..2.81) | (2.66..2.73) | (1.67..1.73) | (0.95..0.97) | 0.005 | 0.022 |

The last row is shown for honesty but should not be used: in that run the baseline was slowed more than the test (the power of Q, which is the same library routine with an exponent one bit shorter, came out at only 0.95 to 0.97 of the baseline), and a rerun of the same primes and two more with 60 repetitions gave the row above it. Within one run the ratios of the two primes and two classes agree to within 0.1; between runs the absolute times differ by up to 20% (load).

Primitive costs in the chain's arithmetic (microseconds per call; S = `mpn_sqr`, M = `mpn_mul_n`, R = one reduction):

| bits | S | M | R | S/M |
|---:|---:|---:|---:|---:|
| 1024 | 0.068..0.074 | 0.088..0.092 | 0.104..0.112 | 0.76..0.80 |
| 2048 | 0.236..0.250 | 0.297..0.333 | 0.366..0.401 | 0.75..0.80 |
| 4096 | 0.75..0.80 | 0.90..0.95 | 1.36..1.48 | 0.80..0.86 |

The source's method (section 4), from its timed parts: its doublings alone (2 S + 1 M + 3 R per bit, no additions) cost 2.70..2.74 `mpz_powm` at 1024 bits, 2.69..2.73 at 2048, 2.64..2.79 at 4096 (undisturbed runs); with a plain binary chain (one addition with (b, 1, c) per 1-bit, 4 M + 3 R) the model gives 4.6..4.8, with 4-bit windows (an addition with a table entry, 5 M + 3 R, every 5 bits, plus 8 table entries) 3.3..3.5. The evaluation of section 5 (2.82..2.96) is therefore about 15% cheaper than the source's method with windows and a little dearer than the source's doublings alone (section 5.8). The literal evaluation in the binary (square and multiply in R with `mpz` calls) costs 22..31 `mpz_powm`; it is a correctness reference only.

**Reading of the numbers.**

- One RQFT iteration costs about 3.2 full-width modular exponentiations at 1024 bits, 3.0 at 2048 bits and 2.9 at 4096 bits, single thread. Of this, the trial division to 50000, the square test and the four pair draws take 0.26 at 1024 bits, 0.08 at 2048 and 0.03 at 4096.
- Below 1e-4 needs one more strong round with a uniform full-width base (section 3.5): one more `mpz_powm`, so about 4.2, 4.0 and 3.9 `mpz_powm` for a proven 3.24e-5. Two iterations (1.68e-8) cost about 6.2, 5.9 and 5.8.
- Two threads (estimated from the measured split, not measured as wall time): chain on one thread (1.82..1.89), power of Q and the strong round on the other (about 2.0), plus the sequential part, about 2.3 / 2.1 / 2.0 `mpz_powm` of wall time for 3.24e-5 at 1024 / 2048 / 4096 bits.
- In units of the project's one-limb ladder (`SPEC.md` section 1: 1.09, 1.15 and 1.12 times faster than `mpz_powm` at 1024, 2048, 4096 bits) all ratios are larger by those factors.

## 9. Open points and things not done

1. **One iteration is not below 1e-4.** The proven bound is 1.2970e-4. It has to be combined with something independent (section 3.5).
2. **Trial division up to 50000 is part of the hypothesis.** The project's pre-screen stops at 997; the theorem cannot be quoted with that bound (section 3.4, item 1).
3. **Two of the source's bounds are far from the exact rates.** For numbers with a square factor and for products of two primes the proven bounds are 4/p and 2/B, while the exact acceptance probabilities A found for small n behave like a constant over p^2 (sections 7.5, 7.6). A sharper lemma for these two shapes would allow a much smaller trial-division bound without changing 2^-13 + 2^-17. Not proven here; this is an observation on small n only.
4. **The worst case of the theorem cannot be sampled.** A composite with acceptance probability near 2^-13 needs five prime factors p with p^2 - 1 dividing n^2 - 1 up to small cofactors (section 3.2). I know of no such number with all prime factors above 50000, and whether numbers with p - 1 | n - 1 and p + 1 | n + 1 for every prime factor exist at all is, as far as I know, open: UNVERIFIED (memory). Section 7.6 therefore uses small primes, outside the hypotheses, to see the mechanism; section 7.7 can only report zeros.
5. **Prime inputs of the tests are probable primes**, produced by GMP (`mpz_nextprime`, then `mpz_probab_prime_p` with 40 repetitions) or checked with sympy; the exponents of the numbers 2^e - 1 are the known ones. They were not certified. A composite among them would very probably have been rejected by the test itself; none was.
6. **Timing is an indication.** One machine under heavy unrelated load, thread CPU time, minimum over repetitions, two primes per size and class. The chain is straightforward C on top of GMP's kernels: canonical residues after every reduction, constants subtracted in a separate pass, no assembly. `mpz_powm` is the baseline asked for; the project's one-limb ladder is faster than it (SPEC section 1), so in units of that ladder all ratios of section 8 are larger by the corresponding factor.
7. **The source's triple method was not implemented end to end in C.** Its formulas were verified in Python (`triple_eval`), and its doubling and its chain addition with k = 1 were timed in C; the comparison in section 8 is a model built from these two timings.
8. **Reading.** The arXiv text was not compared with the journal print. Of the companion paper only sections 5 and 7 were read. The remarks on Crandall-Pomerance (section 5.1), on shorter Lucas chains (section 5.8) and on the existence question in item 4 are from memory.
9. **Program limits.** `rqft_fast.c` uses undocumented GMP symbols; it is not constant-time; in class 1 the r' - 2 squarings after the modular power use `mpz_mul` and `mpz_mod` (slow only if n - 1 is divisible by a high power of two); the two-symbol pair search of section 5.9 and a two-thread run were not implemented; the size at which the chain switches to block reduction (43 limbs) was not tuned here (section 6.2). The benchmark times prime n only (the expected four draws, all three ring steps); a composite usually stops at S3, after the same chain and power.
