# Adversarial check of the SQFT3 specification: result

Copied verbatim from the structured result of the checking agent (workflow grhprime-frobenius-baselines).

## Summary

I implemented SQFT and SQFT3 from sqft3_spec.md alone. That covers the literal round of sections 3.4 and 3.5 and the one-exponentiation chain of section 4. The implementation is in grhprime/notes/frobenius/attack_sqft3/mine.py.

Differential tests:
- Test vectors: all 264 vectors match, 7888 field comparisons, 0 mismatches.
- Against sqft3_ref.py: 60,000 complete decisions driven by identical randbelow streams, 60,000 round inputs with z, anchors and states built in H, and 303 cases at 512 to 2048 bits. There were 0 disagreements in verdict, reason, c, z, round codes, i, the new state, T0 and T, and the full list of random draws.

Prime attack:
- All primes 23 <= n < 10^6 (SQFT) and 211 <= n < 10^6 (SQFT3) were run with t = 4, both c rules, and SQFT3 by both the literal round and the chain, over 4 seeds: 1,883,152 decisions, 0 rejections.
- Every z in U_-1 was tried for every prime in [23, 2000]: 236.7 million elements, all accepted.
- 129 special primes (Fermat, Mersenne up to 2^2281-1, n = 1 mod 2^512, v_3(n^2-1) up to 300, least c up to 67, primes just above 20 and 200) were all accepted except one case. That case is a genuine spec error: rule `random` draws c from [3, max(64, L^2)], which contains n itself when n <= 64. SQFT therefore declares the prime 41 composite (reason cgcd) with probability exactly 1/32 per decision. The reference does the same (627 of 20,000 decisions in both programs). SQFT3 and the project's sizes are not affected.

Exact counting: I used two independent counters, a literal brute force over every z mod n and a component-wise generator/exponent counter. They agree on all 559 (n, c) pairs where both were run, and the spec's section-6 formulas agree on about 190,000 (n, c) pairs. Coverage:
- every pair of primes in [23, 3000], which includes [211, 1500] as asked;
- every triple in [211, 500] and every triple in [23, 300];
- 30 Carmichael triples (6k+1)(12k+1)(18k+1) with all factors above 200;
- prime powers, and samples with 4 and 5 factors;
- a formula screen of all 3.0e8 triples in [23, 10^4], with the top cases recounted exactly.

No case exceeds either bound. The worst one-round SQFT3 acceptance with all factors >= 211 is 1/356160 = 2.8077e-6, at 59291 = 211*281 and 626459 = 211*2969 (c = -1). That is 0.058 of 16/331776. The worst SQFT acceptance on SQFT's own domain is 1/6720, at 1189 = 29*41 and 8149 = 29*281, which is 0.61 of 2^-12. Every number the spec quotes that I recomputed (1189, 59291, 104653, 1272721, 973241, 1342171, 3277, 189419) came out exactly the same.

Verdict: the algorithm is correct and implementable as written. Two items should be fixed before hand-over: the range of rule `random`, and the random source, which the spec leaves undefined. Numerically, 16/331776 for t = 1 is safe with a wide margin. However, I could not confirm the constant itself from the paper: the PDF returns HTTP 403, and the abstract states only SQFT's 2^(-12t).

## Verdict and findings

Verdict: sqft3_spec.md (sections 3 and 4) is correct and complete enough to implement. An implementation written from it alone agrees with sqft3_ref.py and with sqft3_vectors.jsonl on every case tested, about 120,800 cases with 0 disagreements. Before hand-over, fix two items:

(F1) Rule `random` for c, in section 3.2. It draws c = 3 + randbelow(C-2) with C = max(64, L^2), and for n <= 64 that range contains n. SQFT, whose domain is n > 20, then rejects the prime 41 (reason cgcd) with probability exactly 1/32 per decision (1 draw with symbol 0 against 31 with symbol -1). This contradicts sections 3.6 and 3.7 and the claim "c < n" in the table of section 1. No other prime is affected, and SQFT3 is not affected because C < n for every n > 200. Fix: draw c from [3, min(C, n-1)], or redraw when n | c.

(F2) randbelow and the random source are not specified. The same random choices, and decision-level vectors, can therefore not be reproduced from the spec alone.

Minor items:
- The vectors contain no trial, square, cgcd or zgcd stops, no rule `random`, no complete decisions, and no composite on which MR2 passes.
- In the vectors' `startup` field, c and alpha are null when MR2 fails; the field table's "(null on failure)" is ambiguous about this.
- Section 7.3's lazy-reduction expression M3 + c(n^2 - M1) + (n^2 - M2) can go negative for c = -1. The correct form is M3 + M1 + (n^2 - M2). This is a DESIGN section and not implemented there.
- The MR2 "wrong sign" case for n = 3 mod 4 can never occur. For ε = ±1, 2^((n-1)/2) = ε mod n forces (2/n) = ε (proof in issue 6 below; no counterexample among n < 3e6). The analysis in 3.2 is harmless but vacuous.

Bound check by exact counting. Preconditions applied:
- n is a product of distinct primes. For the SQFT3 comparison every factor is >= 211, which is exactly what trial division by the primes below 200 leaves; for SQFT every factor is >= 23.
- MR2 is not required to pass.
- All c are covered: c = -1 for n = 3 mod 4, c = 2 for n = 5 mod 8, and for n = 1 mod 8 every inert/split pattern with (c/n) = -1. I checked that the counts do not depend on which c represents a pattern.
- The anchor is maximized over all eps in R(n,c) with eps^4 = -1, which includes MR2's anchor whenever MR2 passes.
- z is uniform on U_-1, the state is 1, and the counts are exact rationals.

Results:

| set | n tested | worst one SQFT round | worst one SQFT3 round |
|---|---|---|---|
| pairs, factors in [211, 3000] | 73,536 (includes all 18,528 in [211, 1500]) | 1/356160 = 2.8077e-6 | 1/356160 = 2.8077e-6, i.e. 0.0582 of 16/331776 |
| pairs on SQFT's domain, factors >= 23 | 88,831 | 1/6720 = 1.4881e-4, i.e. 0.6095 of 2^-12 | not applicable |
| triples, factors in [211, 500] | all 18,424 | 2.0447e-9 (21498749 = 229*269*349) | 4.2499e-10 (21682319 = 239*257*353) |
| triples, factors in [23, 300] | all 24,804 | 1/725696 = 1.378e-6 (1308761 = 41*137*233) | not applicable |

- The pair maxima are attained at 59291 = 211*281 and 626459 = 211*2969 with c = -1; MR2 rejects both. On SQFT's domain the maximum is attained at 1189 = 29*41 and 8149 = 29*281.
- Where MR2 passes, the worst SQFT3 case is 104653 = 229*457 (c = 2): 1/755136 = 1.324e-6.
- A formula screen of all 3.03e8 triples in [23, 10^4], recounted exactly for the top cases, gives at most 1.6e-6 for SQFT and 9.1e-8 for SQFT3 with factors >= 211.
- p^3 attains exactly p^-4.
- Incompatible anchors accept nothing, and all compatible anchor classes give equal acceptance.

Nothing exceeds 2^-12 or 16/331776. If the section-6 formulas hold in general (verified, not proved), the only shape that can approach the SQFT3 bound at t = 1 is five inert primes with p^2-1 | n/p-1, giving at most 11/331776.

Citing 16/331776 is numerically safe. Cite it as the spec's transcription of Proposition 20, because I could not confirm the constant from the source.

## Key numbers

- test vectors: 264 vectors, 7888 field comparisons, 0 mismatches (literal round and section-4 chain)
- differential vs sqft3_ref.py: 60,000 complete decisions + 60,000 round inputs + 303 cases at 512-2048 bits; 0 disagreements (verdict, reason, c, z, codes, i, eps3_out, T0, T, randbelow logs)
- primes < 10^6: 78,490 (SQFT) / 78,452 (SQFT3) primes, t = 4, both c rules, literal and chain, 4 seeds: 1,883,152 decisions, 0 rejected
- exhaustive primes [23, 2000]: 1097 (prime, c) pairs, 236,719,812 elements z, every z accepted by SQFT and SQFT3
- special primes: 129 tested (Fermat, Mersenne to 2^2281-1, k*2^m+-1 to m = 512, k*3^m+-1 to m = 300, least c up to 67, near the limits): all accepted except n = 41 (SQFT, rule random)
- prime 41 rejection probability (SQFT, rule random): exactly 1/32 per decision; 627/20000 in both mine and the reference
- pairs counted exactly: all 88,831 n = pq with 23 <= p < q <= 3000 (110,902 (n,c)); 73,536 with both factors >= 211 (all 18,528 in [211,1500])
- max one SQFT3 round, factors >= 211: 1/356160 = 2.8077e-6 at 59291 = 211*281 and 626459 = 211*2969 (c = -1); 0.0582 of 16/331776
- max one SQFT round, factors >= 211: 1/356160 = 2.8077e-6 (same n); 0.0115 of 2^-12
- max one SQFT round, factors >= 23 (SQFT domain): 1/6720 = 1.4881e-4 at 1189 = 29*41 and 8149 = 29*281 (c = 2); 0.6095 of 2^-12
- worst where MR2 passes (factors >= 211): 104653 = 229*457, c = 2: SQFT 1/419520, SQFT3 1/755136 = 1.324e-6
- triples [211,500] exact (all 18,424): max SQFT 2.0447e-9 (229*269*349); max SQFT3 4.2499e-10 (239*257*353)
- triples [23,300] exact (all 24,804): max SQFT 1/725696 = 1.378e-6 (41*137*233)
- triple screen [23, 10^4]: 3.03e8 triples; max SQFT 1.598e-6 (83*251*1427), max SQFT3 with factors >= 211 9.10e-8 (227*2939*8363), exact-confirmed; lemma quantity max 0.967 < 1
- prime powers: p^3 attains exactly p^-4 (23^3: 1/279841 = 3.57e-6)
- formula agreement: spec section-6 formulas equal exact counts on about 190,000 (n, c); brute force = component counter on 559 (n, c)
- bounds: 2^-12 = 2.441e-4; 16/331776 = 4.8225e-5

## Open issues

- 1. Fix rule `random` in spec 3.2: restrict c to [3, min(C, n-1)], or redraw when n | c, or allow rule `random` only for n > 64. Until then, SQFT with rule `random` rejects the prime 41 with probability 1/32, and the claims in 3.6 and 3.7 are false at n = 41. sqft3_ref.py has the same behaviour, so it should change too.
- 2. Specify the random source and randbelow (word size, rejection rule, order of draws) if the Rust baseline is to be tested decision by decision. Then add complete-decision vectors covering the trial, square, cgcd and zgcd stops, rule `random`, its fall-back to `least` after 100 draws with symbol +1 (I tested this only with a forced source: 75 of 75 decisions identical to the reference), and composites on which MR2 passes.
- 3. Correct the lazy-reduction expression in spec 7.3 for c = -1 (use M3 + M1 + (n^2 - M2)) before anyone implements lazy reduction of the window products.
- 4. Optional simplification in spec 3.2: for n = 3 mod 4 the 'accept both signs' test is equivalent to requiring (2/n), because the wrong sign cannot occur.
- 5. The SQFT3 constant 2^4*24^(-4t) has not been checked against a readable copy of the paper by anyone in the workflow. The abstract does not state it. A rendered copy would close this.
- 6. The tight shapes (five inert primes with p^2-1 | n/p-1, known as Williams-type numbers) remain untestable; none is known (UNVERIFIED from memory). For t >= 2 with the state carried, I did differential testing but did not count exactly.
- 7. The exact pair search used about 8 CPU-minutes (all pairs up to 3000) and could go further. The formula bound P8 <= 1/(8(p_inert^2 - 1)) already caps every pair with factors >= 211 at 1/356160, which is attained.

## Uncertain points

- Source not read. https://eprint.iacr.org/2005/462.pdf returned HTTP 403, so I stopped and did not try the PostScript route. I read only the abstract page. It confirms SQFT's worst-case bound 2^(-12t), says nothing numerical about SQFT3 (only 'comparable to EQFTwc by Damgard and Frandsen'), and says 'Published elsewhere. Unknown where it was published.' The constant 2^4*24^(-4t) therefore rests on the spec's transcription of Proposition 20, which I could not check.
- The exact formulas of spec section 6 were derived by the spec author. I verified them numerically on about 190,000 (n, c) pairs: by brute force over every z mod n, and with an independent component counter that tests conj(g) = g^p on ring elements, checks the split coordinates, and evaluates Phi_3 on ring elements. The cases cover squarefree n with 2 to 5 factors and small prime powers. I did not prove the formulas. My statement that only five inert primes with p^2-1 | n/p-1 can approach the SQFT3 bound (at most 11/331776 for t = 1) is my own reasoning from those formulas.
- Grantham's lemma for three inert primes: I do not know its exact statement. I tested the spec's paraphrase (product of gcd(n/p-1, p^2-1)/(p^2-1) < 1/(p1^2-1)), taking p1 as the smallest factor, on all 3.03e8 triples of primes in [23, 10^4]. The maximum was 0.967 (89*4049*8009) and nothing violated it. The bounds do not need the lemma to be tight: SQFT would need the product above 2^-6, and SQFT3 at t = 1 above about 3e-3.
- The reference's interface (function names, signatures, docstrings) came from Python introspection. I did not read the bodies of sqft3_ref.py, sqft3_fast.c, the readings or the test drivers. I drove both programs through their randbelow(m) interface with my own SplitMix64 source. The reference's own SplitMix64 and its exact randbelow were therefore not exercised.
- Some candidate primes with a large least quadratic non-residue were typed from memory (UNVERIFIED as a list, e.g. 9257329 and 48473881). Each was tested for primality before use and they serve only as test inputs; the least c actually used (up to 67) was computed.
- The claim that the wrong-sign case of MR2 for n = 3 mod 4 cannot occur is my own proof. Write n-1 = 2m with m odd. If 2^m = 1 mod n, every ord_p(2) is odd, so (2/p) = 1. If 2^m = -1, then v_2(ord_p(2)) = 1, so (2/p) = -1 exactly when p = 3 mod 4, and (2/n) = (-1/n) = -1. A search of all n = 3 mod 4 below 3e6 found no counterexample. The related theorem that strong pseudoprimes are Euler pseudoprimes is from memory and not needed.
- The test vectors leave c and alpha null when MR2 fails, while my implementation reports them. I compared those fields only when MR2 passes and checked the null convention otherwise. This is a reporting difference, not a decision difference.
- I did not test sqft3_fast.c; the task named sqft3_ref.py and the vectors. I verified the section-4 chain through my own implementation and through the reference's sqft3_round_fast.

## Confidence

High: my implementation, the differential tests, the vector check, the prime searches (including the n = 41 finding) and the exact counts, since two independent counting methods agree. Medium: that the bound 16/331776 is exactly what the paper proves, because the source is unread (PDF 403, abstract silent on SQFT3) and the section-6 formulas are verified, not proved. Numerically the bound holds with at least a factor 17 margin on everything tested.
