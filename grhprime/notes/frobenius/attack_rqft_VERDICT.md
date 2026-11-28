# Adversarial check of the RQFT specification: result

Copied verbatim from the structured result of the checking agent (workflow grhprime-frobenius-baselines).

## Summary

I did the adversarial check of rqft_spec.md. The folder attack_rqft/ did not exist before, so everything there is new and written by me.

1. I implemented the RQFT from the specification alone, before opening rqft_ref.py, in atk_rqft.py. It has three evaluations of S3 to S5, using exact Python integers and counting squarings, products and reductions:
   - the plain definition (section 2.1);
   - the source's triple method (pseudocode 4.8);
   - the recommended norm-one ladder (pseudocode 5.10).
   I also wrote an exact counter based on the Chinese remainder theorem, with a pair constructor (atk_nt.py). Its local tables count by element orders over divisors of a gcd, so no element enumeration is needed.

2. Differential test. All 318 vectors match all three evaluations. On 769,829 cases, rqft_ref.py (through its documented command line), the C program (built from ../rqft_fast.c and run with pair --check) and my three evaluations give byte-identical results (md5 in data/checksums.txt). The cases are:
   - 195,996 random cases of many shapes, including 6,737 constructed accepted composites, 6,737 composites that fail only S4 and 6,590 that fail only S5;
   - all 573,800 pairs for every odd n ≤ 151;
   - 33 cases of 2893–4164 bits, which reach the C program's block reduction.
   There was not one disagreement, so I had no case to decide.

3. Source (arXiv 1903.06823). Every point I checked matches the spec's restatement:
   - the definitions of QFT and RQFT, B = 50000, and failed pair draws ending in "probable prime";
   - M(n) and the definition of alpha (0 ≤ b, c ≤ n);
   - Propositions 2.3 and 2.4, Corollary 2.5, Lemmas 2.7 to 2.12 (including the G-form of 2.12) and Theorem 4.1;
   - Propositions 3.2 and 3.3 and the counts of Theorem 3.4.
   Two problems of the source that the spec reports are real:
   - The class-3 misprint. The page's LaTeX reads `2^{e}s=n2^{e}s^{\prime}-{2^{e}}s^{\prime}`. That printed identity holds for no (n, e); the spec's corrected form holds for every odd n < 20001.
   - The perfect-square hole. In the source's literal order (pair search first), n = p² is accepted with frequency close to exp(-3B/p). Simulated: (2^31-1)² 20 of 20, 1000003² 17 of 20, and even 49999² 1 of 20, because the trial division is never reached. In the spec's order (S1, S2 first) every one is rejected.

4. Attacks.
   - (a) Primes: every prime in (50000, 5·10^6] (343,380 primes, 32 qualifying pairs each), 53 special primes of 17 to 1279 bits (Mersenne, 65537, k·2^e ± 1 up to e = 1000, small s'), and 200,000 pairs each for 65537, 2^17-1, 2^19-1, 50021 and 50023. That is 12,158,360 qualifying pairs through both fast evaluations; none was rejected and no gcd exit occurred.
   - (b) Composites, counted exactly:
     - 6,969,071 structured products p·q with p, q > 50000, in 30 CPU-minutes. The 25 shapes of q are m(p±1)±1, m(p²-1)/g ± 1 for g in {1, 2, 4, 8, 24}, twin, cousin and sexy primes, 2p±1, (p²+1)/2 and nextprime, with m ≤ 60. The largest exact acceptance is 1.998e-10, about 0.5/p².
     - Random sets above 50000: 4.4 million triples (largest 2.1e-17), 188,772 Chernick draws (always 0), 3.0 million five-sets and 1.1 million seven-sets of primes ≡ ±3 mod 8 (largest 2.6e-33 and 1.4e-46).
     - Lowered trial-division limit (for each n, B0 = smallest prime factor - 1): all 423,671 products of 2, 3, 4, 5, 7 small primes. The largest values are 2.30e-3 (35), 6.31e-5 (2465), 1.99e-6, 1.657e-9 and 3.90e-14, which are exactly the spec's figures for the cases it lists. The largest ratio to the lemma bound with B0 is 0.007.
     - Non-squarefree odd n ≤ 699 by brute force: largest A·p² is 0.0097 (n = 125), as the spec says.
     No count or bound of Lemmas 2.7 to 2.12 was ever exceeded, the level r-1 never occurs, and M_alg > n²/4 always holds. The counter was cross-checked by brute force (100 squarefree n ≤ 1365) and by direct local enumeration (12 cases with p ≤ 1019).

5. I re-derived the steps of the proof that the bound needs (details under uncertain points), including an elementary proof of the Lemma 2.11 count, checked on 199,997 triples.

6. Cost: my operation counts match the spec's per-bit claims exactly (see main statement).

7. I found four small things to fix or note, none of which affects the bound (details under open issues).

## Verdict and findings

Verdict: YES. rqft_spec.md is safe to hand to an implementer and safe to cite with the bound "< 1/7710 per iteration for every odd composite n". One wording point in 5.10 should be clarified first (finding F1 below).

The citation must carry the hypotheses the spec states, because the source's Theorem 2.6 is false for its own literal step order (perfect squares):
- trial division by every prime ≤ 50000;
- the square test (and trial division) BEFORE the pair search;
- pairs (b, c) drawn afresh and uniformly from [1, n-1]², at most 50000 draws;
- the three gcd exits (D, b, c);
- step S3, and the strong form of S5.

Since 1/7710 = 1.2970e-4 is above 1e-4, a bound below 1e-4 needs one more Miller-Rabin round with an independent uniform base (< 1/30840 = 3.2425e-5, about 4 selfridges) or a second iteration (< 1.68e-8, 6 selfridges).

Algorithm checked: S1, S2, then the pair search (P2 gcd exits, P3 symbols (D/n) = -1 and (-c/n) = 1), then S3 (x^((n+1)/2) in Z/n), S4 (x^(n+1) = -c), and S5 (x^s = 1 or x^(2^j s) = -1 for some j ≤ r-2). Both fast evaluations of the spec are correct as written:
- 4.8: triples (A_j, B_j, C_j), binary chain;
- 5.10: Lucas ladder V for z = x²/(-c), plus Q^k with Q = -c.

Cost per bit of n, counted by my implementation at 256–4096 bits:
- Ladder: 1.00 S + 1.00 M + 2.00 R.
- Power of Q: 1 S + 1 R, plus 0.17 M with 5-bit windows (0.5 M with a binary power).
- Total: 3.15–3.21 products per bit (3.5 with a binary power), plus 1 inverse and 7 products.
- Source's method with a binary chain: 2 S + 3 M + 4.5 R, about 5 products per bit.
- This is exactly the spec's 2S + 1M + 3R plus window extras, and its 2S + 1M + 3R + (4M + 3R)/2. "3 selfridges" holds only asymptotically, as the spec says.

Findings:
- F1 (ambiguity, should be fixed): in 5.10 class 1, "q_i = q_(i-1)^2 for i = 1..r'-2 (record the least i with q_i = -1)" can be read as not testing q_0. Read that way, every pair with j = 1 would be rejected: about a third of all accepted prime pairs in my runs, so primes would be rejected. Section 5.5 (0 ≤ i ≤ r'-2) and vector 4 (class 1, j = 1) are correct.
- F2 (robustness): the gcd(b, n) exit is essential for section 5, whose facts (F1)–(F3) need b to be a unit. With that exit removed, the ladder accepted 18 pairs for n ≤ 151 that the definition rejects. Section 5.2 states the precondition; section 3.4 should also say it.
- F3 (nit): taking S1 as "gcd with the product of the primes up to 50000" fails for n ≤ 50000, where a prime n gives gcd = n. Irrelevant for large N.
- F4 (nit): "doing S1 first changes no probability" (2.2 item 1). Strictly, it can only lower the acceptance probability, by at most (3/4)^B.
- F5 (observation corrected): "A·p² ≤ 0.195 for products of two primes" holds only for n ≤ 699. Twin primes and q ≡ 1 mod (p²-1)/8 reach A·p² of about 0.5 (0.4998 for 50021·50023, A = 2.0e-10). The qualitative statement in 9.3 stands.

No error found in: sections 2 and 3 (including the derivations in 3.3 and 3.4 item 6), 4.3–4.8, 5.1–5.10, 5.9, the vectors (318, every count in 6.3), or the section 0 and 3.2 numbers (5133 primes, 71,749 bits, margin 3.79e-10 with relative 2.92e-6, B ≥ 44957).

## Key numbers

- differential test: 769,829 cases (195,996 random, 573,800 exhaustive for odd n ≤ 151, 33 cases of 2893-4164 bits): reference = C program = my three evaluations, 0 differences; vectors 318/318
- constructed composites in the differential test: 6,740 accepted, 6,740 failing only S4, 6,593 failing only S5 (including 3 of each near 2905 bits)
- primes, none rejected: 343,380 primes in (50000, 5e6] with 32 pairs each; 53 special primes of 17-1279 bits; 5 primes with 200,000 pairs each; 12,158,360 qualifying pairs through ladder and triples
- two-prime products above 50000, exact (30 CPU-min): 6,969,071 structured n = pq; largest acceptance 1.998e-10, about 0.5/p^2 (50021·2050903, 50021·50023); 1,133,021 with acceptance exactly 0
- random k-sets above 50000, exact: 3 primes: 4,389,125 sets, largest 2.1e-17; Chernick: 0; 5 primes = +-3 mod 8: 2,992,833 sets, largest 2.6e-33; 7 primes: 1,068,513 sets, largest 1.4e-46
- lowered trial-division limit (B0 = p_min - 1): 423,671 products of 2, 3, 4, 5, 7 small primes; largest 2.30e-3 (5·7), 6.31e-5 (5·17·29), 1.99e-6, 1.657e-9 (11·17·19·37·41), 3.90e-14; largest ratio to the lemma bound 0.0069
- lemma checks: 0 violations of Lemmas 2.7-2.12 and Cor. 2.10; Lemma 2.12 count ratio up to 0.99999994 (< 1); level r-1 never occurs; M_alg > n^2/4 always
- literal source order on squares: accepted 1/20 (49999^2), 2/20 (50021^2), 4/20 (100003^2), 17/20 (1000003^2), 20/20 ((2^31-1)^2); spec order: all rejected
- cost per bit, ladder evaluation (5.10): chain 1.00 S + 1.00 M + 2.00 R; power of -c 1 S + 1 R + 0.17 M (5-bit windows); total 3.15-3.21 products per bit (3.5 with a binary power)
- cost per bit, source's triples (4.8), binary chain: 2.00 S + 2.9-3.0 M + 4.45-4.5 R, about 5 products per bit (spec: 2S + 1M + 3R + (4M + 3R)/2)
- bound figures checked: k = 5 term 1.2970131e-4 against 1/7710 = 1.2970169e-4 (margin 3.79e-10, relative 2.92e-6); B ≥ 44957 needed; 1/30840 = 3.24254e-5; 7710^-2 = 1.6823e-8; 5133 primes up to 50000 with a 71,749-bit product
- dropping the gcd(b, n) exit (n ≤ 151): 14,010 pairs with proper gcd(b, n) and good symbols: the ladder accepts 18 that the definition rejects

## Open issues

- 1/7710 = 1.2970e-4 is above 1e-4. Getting below 1e-4 needs either one Miller-Rabin round with an independent base uniform in [1, n-1] (< 1/30840 = 3.2425e-5, about 4 selfridges) or a second iteration (< 1.68e-8, 6 selfridges).
- Spec fix (F1): in the 5.10 class-1 power, state explicitly that q_0 = Q^s' is tested (i from 0 to r'-2). The current parenthetical can be read as starting at i = 1, which would reject primes with j = 1.
- Spec additions to section 3.4 (F2, F3): (a) the gcd(b, n) exit must be kept whenever section 5 is used, because (F1)-(F3) need b to be a unit (without it the ladder accepts pairs the definition rejects); (b) a gcd-with-the-product form of S1 must treat n ≤ 50000 separately.
- When the paper cites the source's Theorem 2.6, it must state that the square test (and the trial division) come before the pair search. In the source's literal order, n = p^2 with p > 50000 is accepted with probability about exp(-150000/p); p = 2^31 - 1 was accepted 20 times in 20.
- Correct spec 7.5's 'A p^2 ≤ 0.195 for products of two primes' to 'about 1/2 at most (twin primes), 0.195 up to n = 699'. Harmless: the largest exact two-prime rate above 50000 is 2.0e-10.
- The worst case of Lemma 2.12 (five primes with (p^2-1)/8 dividing n^2-1) stays unexhibited. My exact counts for random five-sets of primes = +-3 mod 8 above 50000 reach at most 2.6e-33, so 1/7710 is a proof bound, not an observed rate. A sharper lemma for k = 2 and for p^2 | n could not lower the trial-division bound while keeping the constant 1/7710: the 4/B^2 term of the k = 5 case needs B ≥ 44957.
- Not done: re-timing on the project's machine, and a two-thread wall-time measurement (the spec's estimates in 5.7 and 8 are unverified by me).

## Uncertain points

- How I read the source. WebFetch returns a digest written by a model, not the raw page. I asked for formulas as LaTeX. The class-3 identity of Theorem 3.4 was requested twice and returned verbatim as raw LaTeX (`2^{e}s=n2^{e}s^{\prime}-{2^{e}}s^{\prime}` against `2^{e+1}s=n2^{e}s^{\prime}+2^{e}s^{\prime}` for n = 1 mod 4), so the misprint is certain. Statements of definitions, lemmas and theorems came back as LaTeX. Proofs (Proposition 2.4, Lemmas 2.11 and 2.12, Theorem 4.1) were only summarized. I therefore re-derived the steps the bound needs: the exact count phi(n)^2/4 of qualifying unit pairs for every non-square n (by character sums), Lemma 2.7, Lemmas 2.8 and 2.9, Lemma 2.12's per-level counts, its maximum at J = 2, the fact that the bound decreases in k, and why level J is impossible (S3 and S4 forbid a non-square x at a prime with v2(p^2-1) = J+1).
- Lemma 2.11: I did not read the source's inequality chain in full. I replaced it by my own argument, checked numerically. Put k_i = gcd(p_j p_k - 1, p_i^2 - 1). Then prod(p_j p_k - 1) - prod(p_i^2 - 1) = (1/2) sum (p_k^2 - 1)(p_i - p_j)^2. This is positive and divisible by k1 k2 k3, so k1 k2 k3 < (3/2) n^2/B^2. It holds on 199,997 triples (data/l211.txt) and gives an all-inert acceptance below 3/(4B^2), sharper than the source's figure.
- Not compared or not read: the journal print of the source, and the companion paper arXiv 1903.06820. The spec's statements about Theorem 5.5 of the companion paper are therefore not verified by me; I only checked the algebra of X = 1/z. The spec's UNVERIFIED (memory) remarks also remain unverified: Crandall-Pomerance section 3.6, PRAC chains, and whether composites with p-1 | n-1 and p+1 | n+1 exist.
- Prime inputs are probable primes, not certified: sympy isprime (BPSW), sympy randprime/nextprime, or GMP mpz_nextprime plus 40 Miller-Rabin rounds in `rqft_fast genprimes`.
- Timings of spec section 8 were not re-measured; only operation counts were checked. The modular power of Q was counted with my own binary and sliding-window code, not with mpz_powm's internal windows.
- Scope of the exact counter: it covers squarefree n only. Non-squarefree n were checked by brute force up to 699 only. Its correctness rests on three things: brute-force agreement on all 98 squarefree composites up to 451 plus 1155 and 1365 (pass, pass_alg, accepting-index distribution, M, M_alg); a direct local enumeration for 12 (n, p) with p up to 1019 (twin, m(p+1)+1, m(p-1)-1, m(p^2-1)/8+1 and random cofactors); and reproduction of every exact value the spec quotes.
- The 30-minute two-prime scan used the version of atk_scan.py loaded when it started. It checked Lemma 2.9 in its sharp form for k = 2, Corollary 2.10, M_alg > n^2/4 and level r-1. The later checks (the Lemma 2.11 count and the G-form of 2.12) only matter for odd k and were active in the k-set and small scans.
- One run was replaced. My first generator of 3000-4000-bit cases was killed by the system (exit 137): my own constructor listed the 2^100+ divisors of a highly composite p-1. This is a defect of my test harness, not of the spec. I fixed it by choosing p - 1 = 2 l R, added a guard on divisor lists, and reran. Earlier results are unaffected (they used small p).

## Confidence

High that the specification is correct and implementable. My implementation, written from the spec alone, agrees with the definition, rqft_ref.py and the C program on 769,829 cases and all 318 vectors, and rejects no prime in 12.16 million qualifying prime pairs. High that the 1/7710 restatement is faithful and the proof sound, given the square-test-first order: the definitions and lemma statements were read in the source, the needed steps re-derived, and exact counts never exceed any lemma count or bound. Medium on what I saw only as a tool digest: the full wording of the source's proofs.
