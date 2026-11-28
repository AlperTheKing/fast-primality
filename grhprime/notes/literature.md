# Related work and competitor facts for grhprime

Compiled 27 Nov 2026. All sources were accessed on that day. This note answers the six parts of the literature task and ends with the two referee lists and a list of corrections to the specification and to earlier notes.

## 0. How to read this note

**Status labels.**

- VERIFIED (full text): I read the statement in the full text of the primary source.
- VERIFIED (abstract): I read it in the primary source's abstract (publisher page, arXiv, ePrint, Crossref record or ACM record).
- VERIFIED (source code / manual): I read it in the library's own source file or manual.
- UNVERIFIED at source: I could not open the primary source. Where I read the statement in a named secondary source, that is said next to the label. Anything recalled from memory only is marked UNVERIFIED (memory).

**Restatements, not transcriptions.** Theorems are restated in standard notation with the same hypotheses, constants and conclusions as the source; they are not verbatim quotations (copyright). Where text extraction lost a symbol (a relation sign, an exponent), the reconstruction is said explicitly.

**Unit.** One *selfridge* is the time for (1 + o(1)) log2 N multiplications modulo N; a strong probable-prime (Miller-Rabin) round costs at most one selfridge (Grantham 1998, section 3, definition and Proposition 3.1; VERIFIED, full text). This is the task's "Miller-Rabin unit". The unit counts a general modular multiplication and a modular squaring alike. That matters in section 2.3.

**Where GRH is used in this note.** Nowhere in my own arguments. GRH appears only as a hypothesis of cited results: Miller 1976, Lenstra 1979 (Theorem 1 only), Bach 1990, Lamzouri-Li-Soundararajan 2015, Jao-Miller-Venkatesan 2009, and the run-time (not error) statements of Damgard-Frandsen and of Seysen. For the field Q these hypotheses concern Dirichlet L-functions, which the Lean statement `DirichletLZerosOnLine` covers. The general number-field case of Jao-Miller-Venkatesan needs GRH for Hecke characters of ray class groups, which a Dirichlet-only statement does not cover.

**Access limits.** Automated access was refused by ams.org, sciencedirect.com, zbmath.org, core.ac.uk, web.archive.org, the Bath University host of the ISSAC 1992 paper, and by eprint.iacr.org and iacr.org for PDF files (HTML abstract pages and one PostScript file were readable). Details in Appendix B.

## 1. Findings in brief

1. **The cheapest published test with a proven worst-case bound below 1e-4 costs 3 selfridges, not 7.** Seysen's SQFT3 (ePrint 2005/462; the record marks it as published elsewhere but names no venue, and I found no refereed version) reaches 16/331776 = 4.82e-5 for every odd N with one Miller-Rabin-type start-up and one quadratic-Frobenius round. For N = 3 (mod 4), Mueller's refereed test (J. Cryptology 2003) reaches less than 1/331000 at about 3 selfridges. The cheapest refereed route for N = 1 (mod 4) costs 4 selfridges.
2. **In selfridges, Phi8 (3) ties SQFT3 for N = 1 (mod 8); Phi4 (4) and S7 (7) are not the cheapest published routes for their classes.** Any claim of being faster than the proven-bound literature must be restricted to measured running times, and S7 must not be presented as the state of the art for N = 3 (mod 4).
3. **Cross-round consistency of roots of unity ("anchoring") is published, with proven bounds**: Berrizbeitia-Berry 2000 (a fixed r-th root of unity in Z/N), Damgard-Frandsen 2003/2006 (24th roots in a quadratic extension), Seysen 2005 (an 8th root obtained exactly like the first Phi8 step). The fourth-root comparison across bases is also on the Prime Pages and in Wikipedia, without a bound, and in the Axiom/FriCAS implementation that follows Davenport 1992. I did not find the exact Phi4 or Phi8 rule with its bound.
4. **The one-limb-base saving is textbook and implemented**: Handbook of Applied Cryptography Note 14.81; OpenSSL since 0.9.6 (a dedicated word-base routine, documented as roughly 15% faster); GMP 6.3.0 for base 2; gwnum for bases up to 255. The specification's sentence that GMP does not exploit short bases is wrong for base 2 (measured here, Appendix A).
5. **I found no published explicit worst-case error bound, under GRH, for random short prime bases, and no published non-uniform (smooth) sampling of prime bases.** LibTomMath uses random short bases with a comment that invokes GRH and Bach's bound, but with no error analysis.
6. **GMP's extra Miller-Rabin rounds beyond BPSW use a default-seeded generator**, so the baseline `gmp31` has no proven per-input bound either.

## 2. Part 1: probabilistic tests with a proven worst-case bound

### 2.1 Table

"Units to 1e-4" is the cheapest combination, using only that row's test (plus plain Miller-Rabin rounds where stated), whose proven bound for every fixed composite is at most 1e-4. Independent rounds multiply because each round's acceptance probability is a property of N alone.

| # | Test | Proven bound for one round, fixed composite n | Conditions | Cost per round as stated by the authors | Units to 1e-4 | Source | Status |
|---|---|---|---|---|---|---|---|
| 1 | Strong probable-prime test, uniform random base (Miller-Rabin) | number of liars S(n) <= (n-1)/4; S(n) <= phi(n)/4 for odd composite n != 9 | base uniform in [1, n-1] | 1 selfridge | 7 rounds: 4^-7 = 6.10e-5 (4^-6 = 2.44e-4). **7 units** | Rabin, J. Number Theory 12 (1980) 128-138, https://doi.org/10.1016/0022-314X(80)90084-0 ; Monier, Theoret. Comput. Sci. 12 (1980) 97-108, https://doi.org/10.1016/0304-3975(80)90007-9 | UNVERIFIED at source. Read in Damgard-Landrock-Pomerance 1993, p. 177 (VERIFIED, full text) |
| 2 | Euler-Jacobi test (Solovay-Strassen) | at most 1/2 | base uniform in [1, n-1] | fewer than 6 log2 n multiprecision operations | 14 rounds: 2^-14 = 6.10e-5 (2^-13 = 1.22e-4). **14 units** | Solovay, Strassen, SIAM J. Comput. 6 (1977) 84-85, https://doi.org/10.1137/0206006 | VERIFIED (abstract, Crossref record) |
| 3 | Strong Lucas test, random (P, Q) with P^2 - 4Q = D fixed | SL(D, n) <= 4n/15 pairs for composite n != 9 coprime to 2D; exception: n a product of twin primes (2^k q - 1)(2^k q + 1), q odd, with Jacobi symbols (D/.) equal to -1 and +1, where SL(D, n) <= n/2 | the count is relative to n, not to the number of admissible pairs | not stated by Arnault; 2 selfridges according to Grantham 1998 | 7 rounds: (4/15)^7 = 9.59e-5, marginal (see note a); 8 rounds: 2.56e-5. **14 to 16 units** | Arnault, Math. Comp. 66 (1997) 869-881, https://doi.org/10.1090/S0025-5718-97-00836-3 | UNVERIFIED at source (its abstract has no numbers). Read as Theorem 8 in Einsele-Paterson, https://arxiv.org/abs/2306.09472 (VERIFIED, full text), and in Grantham 1998, section 1 |
| 3b | Extra strong Lucas test, random parameter b | at most 1/8 | as reported by Grantham | 2 selfridges according to Grantham | 5 rounds: 8^-5 = 3.05e-5. **10 units** | Mo, Jones, "A new primality test using Lucas sequences", preprint (no URL), cited by Grantham 1998, https://arxiv.org/abs/1903.06823 | UNVERIFIED at source (unpublished). Read in Grantham 1998, section 1 |
| 4 | Random quadratic Frobenius test (RQFT) | less than 1/7710 = 1.297e-4 (Theorem 2.6) | includes trial division by primes up to B = 50000; polynomial x^2 - bx - c with ((b^2+4c)/n) = -1 and (-c/n) = 1 | at most 3 selfridges (Theorem 3.4) | one round is **not** enough. RQFT + 1 Miller-Rabin: 1/30840 = 3.24e-5, **4 units**. Two RQFT: 1.7e-8, 6 units | Grantham, J. Number Theory 72 (1998) 32-47, https://arxiv.org/abs/1903.06823 , https://doi.org/10.1006/jnth.1998.2247 | VERIFIED (full text) |
| 5 | Mueller's test for n = 1 (mod 4) | first round: less than 1/1048350 = 9.54e-7; each further iteration: less than 1/131040 | n = 1 (mod 4) | first round: (4 + o(1)) log2 n multiplications or squarings on average; further iterations: 3 Miller-Rabin tests each | one first round. **4 units** | Mueller, ASIACRYPT 2001, LNCS 2248, 87-106, https://doi.org/10.1007/3-540-45682-1_6 | VERIFIED (abstract) |
| 6 | Mueller's test for n = 3 (mod 4) | less than 1/331000 = 3.02e-6 per iteration in the worst case; by residue class of n modulo 3 and 8: 1/5300000, 1/480000, 1/331000 | n = 3 (mod 4) | about three Miller-Rabin tests, plus a fixed precomputation | one iteration. **3 units** | Mueller, J. Cryptology 16 (2003) 117-139, https://doi.org/10.1007/s00145-002-0107-y | VERIFIED (abstract). See note b |
| 7 | Extended quadratic Frobenius test (EQFT) | t iterations: at most 4^4 * 24^(-4t) = 256/331776^t (Theorem 31) | n has no prime factor up to 118, or n >= 2^42 | EQFTwc: at most 2 log n + o(log n) multiplications per iteration, plus a start-up of the same size in the first iteration (Theorem 25; expected time; ERH used for run time only). EQFTac: about 2 Miller-Rabin tests per iteration on typical inputs, up to 4 times slower when high powers of 2 and 3 divide n^2 - 1 | t = 1 gives 1/1296 = 7.7e-4, not enough. t = 2: 2.3e-9. **6 units** (EQFTwc), about 4 (EQFTac, typical n) | Damgard, Frandsen, BRICS RS-03-9, https://www.brics.dk/RS/03/9/BRICS-RS-03-9.pdf ; J. Cryptology 19 (2006) 489-520, https://doi.org/10.1007/s00145-006-0332-x | VERIFIED (full text of the report; abstract of the journal version, which puts the time at two or three Miller-Rabin tests) |
| 8a | Simplified quadratic Frobenius test (SQFT) | t rounds: at most 2^(-12t) (Proposition 19) | trial division by primes below 20; one start-up exponentiation (algorithm MR2) | (2t + 1) log2 n (1 + o(1)) multiplications in total (Theorem 18; expected; ERH for run time only) | t = 1: 2^-12 = 2.44e-4, not enough. t = 2: 6.0e-8, **5 units**. SQFT(t=1) + 1 Miller-Rabin: 2^-14, 4 units | Seysen, IACR ePrint 2005/462, https://eprint.iacr.org/2005/462 | VERIFIED (abstract; full text read from the PostScript file, see note c) |
| 8b | SQFT3 (SQFT with a third-root-of-unity test) | t rounds: at most 2^4 * 24^(-4t) (Proposition 20) | trial division by primes below 200; same start-up | same Theorem 18: (2t + 1) log2 n (1 + o(1)) | t = 1: 16/331776 = 1/20736 = 4.82e-5. **3 units** | same | VERIFIED (full text, note c) |
| 9 | One-parameter quadratic-base test (OPQBT) | tau(n) below: n^(-4/3) (not squarefree, s = 1); n^(-2/3) (squarefree, s = 2); n^(-2/7) (squarefree, s = 3); 1/(8^(s-4) * 166 (p1 + 1)) (squarefree, s even >= 4); 1/(16^(s-5) * 119726) (squarefree, s odd >= 5); 4^(-s) * prod p_i^(-2(r_i - 1)) (not squarefree, s >= 2). Here s is the number of distinct prime factors and p1 the smallest | passed by all primes >= 5 | asymptotically 4 Miller-Rabin tests in the worst case, 2 for most composites | one test, provided the smallest prime factor is at least 61 (so that 166 (p1 + 1) > 10^4). **at most 4 units** | Zhang, Math. Comp. 71 (2002) 1699-1734, https://doi.org/10.1090/S0025-5718-02-01424-2 | VERIFIED (abstract, Crossref record; inequality directions restored, the record shows ">" where "<" is meant) |
| 10 | r-th order strong tests | nu rounds: less than (2r)^(-nu) for n != (r+1)^2 | integers all of whose prime factors are 1 (mod r); r = 2 is Miller-Rabin | not in the abstract | r = 4: nu = 5; r = 8: nu = 4; r = 64: nu = 2. At one exponentiation per round and one to obtain the root of unity (my assumption): **5 units for n = 1 (mod 8)** | Berrizbeitia, Berry, J. Symbolic Comput. 30 (2000) 151-160, https://doi.org/10.1006/jsco.1999.0343 | VERIFIED (abstract, ACM record, whose rendering drops the exponent; restored as -nu from the sentence structure). Details of the test UNVERIFIED |

Notes.

a. Arnault's count is the number of liar pairs out of at most n pairs (P determines Q). The acceptance probability is SL(D, n) divided by the number of admissible pairs, which is slightly smaller than n, so 7 rounds leave no margin below 1e-4. Twin-prime products are detected by a square test, since p(p+2) + 1 = (p+1)^2.

b. The abstract of Mueller 2001, the Damgard-Frandsen report and Seysen's Table 1 quote a preliminary figure, 1/131040, for the n = 3 (mod 4) test. The journal abstract of 2003 states 1/331000.

c. Seysen's paper was read from https://eprint.iacr.org/2005/462.ps by extracting text strings; exponents and relation signs were garbled. The reconstruction is fixed by three mutually consistent places: the abstract (2^(-12t)), Table 1 (error as a function of total effort e: SQFT 64^(1-e), SQFT3 16 * 576^(1-e), EQFTwc 256 * 576^(2-e), with precomputation 1, 1, 2 and 2 units per round), and Propositions 19 and 20. The ePrint record marks the paper as published elsewhere but names no venue; I found no refereed version.

### 2.2 The cheapest published way to a proven worst-case 1e-4

| Class of N | Cheapest published, any venue | Cheapest refereed | grhprime procedure |
|---|---|---|---|
| any odd N | SQFT3, one round: **3 selfridges**, bound 4.82e-5 | 4 selfridges if N = 1 (mod 4); about 3 if N = 3 (mod 4) (rows below) | |
| N = 3 (mod 4) | SQFT3: 3; Mueller 2003: about 3, bound 3.0e-6 | Mueller 2003: about 3 | S7: 7 exponentiations |
| N = 5 (mod 8) | SQFT3: 3 | 4: Mueller 2001 (9.5e-7); RQFT + one Miller-Rabin (3.2e-5); OPQBT (at most 4) | Phi4: 4 exponentiations |
| N = 1 (mod 8) | SQFT3: 3 | 4, same three options | Phi8: 3 exponentiations |

I found no published test with a proven per-input bound of 1e-4 or better at fewer than 3 selfridges.

### 2.3 What the selfridge count hides

- A Miller-Rabin exponentiation is log2 N squarings plus o(log N) multiplications. A quadratic-Frobenius round with a fixed small c is log2 N squarings in Z_N[x]/(x^2 - c), each costing 2 general multiplications in Z_N (Seysen, Lemma 14 and Proposition 17; Damgard-Frandsen, section 2.3). Damgard and Frandsen report a multiplication-to-squaring time ratio of about 1.25 for very large numbers and between 1 and 1.08 for optimized Montgomery code at 500 to 1000 bits (2003 hardware). With today's GMP the ratio at 1 to 16 kbit is not known to me and must be measured. If it is 1.15 to 1.25, one SQFT3 pass is about 3.3 to 3.5 Miller-Rabin times.
- An earlier measurement in this project (`primality/research/grh-depth/phi8/README.md`) found "Grantham + one wide Miller-Rabin" slower than seven Miller-Rabin rounds at 1326 digits (109.8 ms against 91.9 ms). That used an unoptimized third-party Frobenius kernel, so it says little about what the method can do.
- SQFT's start-up exponentiation uses base 2 for N not 1 (mod 8) and a small c of Jacobi symbol -1 otherwise. It therefore already enjoys the short-base saving, unconditionally, because that exponentiation is not counted in the error bound.
- Parallel rounds are available to every multi-round competitor. Seven Miller-Rabin rounds on seven cores take one exponentiation of wall-clock time. The two halves of BPSW are independent. A Frobenius squaring is two independent multiplications. Wall-clock tables with threads must show these baselines too.

## 3. Part 2: Baillie-PSW

### 3.1 Definition variants

- **Original proposal.** Step 1: n must be a strong probable prime to base 2. Step 2: take the first D in 5, -7, 9, -11, 13, ... with Jacobi symbol (D/n) = -1 and run a Lucas test with that discriminant. Sources: Pomerance, Selfridge, Wagstaff, Math. Comp. 35 (1980) 1003-1026, https://doi.org/10.1090/S0025-5718-1980-0572872-7 (VERIFIED, abstract: it proposes tests that combine pseudoprimes with Lucas sequences); Baillie, Wagstaff, Math. Comp. 35 (1980) 1391-1417, https://doi.org/10.1090/S0025-5718-1980-0583518-6 (VERIFIED, abstract); the two-step description is in Pomerance 1984, https://math.dartmouth.edu/~carlp/dopo.pdf (VERIFIED, full text).
- **Parameter methods** (Baillie, Fiori, Wagstaff, https://arxiv.org/abs/2006.14425 , sections 2.3 and 5; VERIFIED, full text). Method A: D as above, P = 1, Q = (1 - D)/4. Method A*: as A, but if Q = -1 set P = Q = 5 (D unchanged); A and A* give the same Lucas and strong Lucas pseudoprimes (their Appendix A). Method B: first D in 5, 9, 13, 17, ... with (D/n) = -1.
- **Lucas flavour.** Plain Lucas test (U_{n+1} = 0), strong Lucas test, extra strong Lucas test. The "enhanced" test of Baillie-Fiori-Wagstaff adds V_{n+1} = 2Q and an Euler check on Q, at a total cost they put at about four Fermat tests.
- **GMP 6.3.0.** `mpz_probab_prime_p(n, reps)`: trial division, then BPSW, then reps - 24 Miller-Rabin rounds (manual, https://gmplib.org/manual/Number-Theoretic-Functions.html ; VERIFIED). In the source (development mirror https://github.com/gmp-mirror/gmp , files `mpz/millerrabin.c` and `mpz/stronglucas.c`; VERIFIED in the mirror, the 6.3.0 tarball was not opened): BPSW is a base-2 strong test followed by `mpz_stronglucas`, a strong Lucas test with D searched in 5, -7, 9, -11, ..., P = 1, Q = (1 - D)/4 (Method A; D = 5 is handled by a Fibonacci routine). Numbers below a bound up to which the implementation was checked return the value 2 (certainly prime). The extra rounds draw their bases from a generator created by `gmp_randinit_default` inside the call, so the bases are a deterministic function of n.
- **FLINT.** `fmpz_is_probabprime`: exact for small n (up to about 81 bits according to the current manual), otherwise trial division, a perfect-square check and BPSW, described as a base-2 strong test plus a Lucas test with Method A parameters (https://flintlib.org/doc/fmpz/index.html , manual for 3.7.0-dev; VERIFIED for that version; the installed version is 3.5.0 and its small-n cutoff was not checked).

### 3.2 Status

- No composite is known to pass. No error bound is proven for any variant.
- No base-2 pseudoprime below 2^64 is a Lucas pseudoprime under Method A*, so the test is exact below 2^64 (Baillie-Fiori-Wagstaff, section 3, using the complete list of 118 968 378 base-2 pseudoprimes below 2^64; VERIFIED, full text). None of the 20 138 200 Carmichael numbers up to 10^21 is a Lucas pseudoprime under Method A* (same place).
- Prize history: 30 dollars offered in 1980; 620 dollars later, with conditions relaxed to: 2^n = 2 (mod n), F_{n+1} = 0 (mod n), n = 2 or 3 (mod 5), n composite with factorization (Chen, Greene, Fibonacci Quart. 41 (2003) 334-344, https://www.fq.math.ca/Scanned/41-4/chen.pdf ; VERIFIED, full text). Baillie-Fiori-Wagstaff offer 1000 dollars each (two authors) for a counterexample to the enhanced test or a proof that none exists.

### 3.3 Heuristics about counterexamples

- Pomerance 1984 gives a heuristic argument that the number of counterexamples up to x exceeds x^(1 - eps) for every eps > 0 and large x. The construction multiplies an odd number of primes p with p = 3 (mod 8), (5/p) = -1, (p-1)/2 and (p+1)/4 squarefree and smooth with prescribed residues, chosen so that n = 1 modulo one product and n = -1 modulo another (VERIFIED, full text).
- Chen and Greene 2003 analyse a list of 2030 primes published on Grantham's web page, for which a subset product is suspected to be a counterexample: the search space has size 2^2030 while about 2^219 examples are expected. They build their own smaller candidate set (about 1240 primes) by a variant of the method and report no example (VERIFIED, full text). Grantham's page, http://www.pseudoprime.com/pseudo.html , states the suspicion and the 620-dollar value (VERIFIED; the count 2030 is not on that page).
- Baillie-Fiori-Wagstaff, section 8, repeat the heuristic for their enhanced test and conclude that counterexamples, if they exist, are probably far beyond the sizes used in practice.

### 3.4 The adversarial-input paper

Albrecht, Massimo, Paterson, Somorovsky, "Prime and Prejudice: Primality Testing Under Adversarial Conditions", ACM CCS 2018, https://eprint.iacr.org/2018/749 , https://doi.org/10.1145/3243734.3243787 (VERIFIED, abstract; the PDF was not accessible). Content of the abstract:

- Setting: the number under test is supplied by a possibly malicious party.
- 2048-bit composites accepted with probability 1/16 by OpenSSL's default test of the time, against an advertised 2^-80.
- 1024-bit composites that always pass GNU GMP's routine with the recommended minimum number of rounds. (GMP versions up to 6.1.2 ran Miller-Rabin rounds only, according to the manual; that their bases were deterministic is UNVERIFIED (memory) and consistent with the current source.)
- Composites that always pass the tests of Cryptlib, LibTomCrypt, JavaScript Big Number and WolfSSL.
- Consequence shown: malicious Diffie-Hellman parameters.
- Recommendation: Baillie-PSW, described as efficient and conjectured robust for numbers up to a few thousand bits.

Follow-up: Massimo, Paterson, "A Performant, Misuse-Resistant API for Primality Testing", https://eprint.iacr.org/2020/065 (VERIFIED, abstract): a test with a guaranteed failure probability of at most 2^-128 on every input, 17% faster than OpenSSL's then-default on random odd 1024-bit inputs, adopted for OpenSSL 3.0. A proven bound of that strength with Miller-Rabin alone needs 64 uniform random-base rounds (row 1); the abstract does not say which test is used.

Consequence for this project: BPSW is the fast practical baseline (about 3 selfridges nominally: one base-2 strong test and one Lucas test of about 2) with no proven bound; the 1e-4 guarantee is the only thing grhprime adds over it.

## 4. Part 3: GRH and primality

### 4.1 Statements

**Miller 1976.** Assuming ERH there is a deterministic primality test running in O((log n)^4) steps; unconditionally O(n^(1/7)). Miller, STOC 1975, 234-239, https://doi.org/10.1145/800116.803773 (VERIFIED, abstract); journal version J. Comput. System Sci. 13 (1976) 300-317, https://doi.org/10.1016/S0022-0000(76)80043-8 (UNVERIFIED at source).

**Lenstra 1979**, "Miller's primality test", Inform. Process. Lett. 8 (1979) 86-88, https://pub.math.leidenuniv.nl/~hwl/PUBLICATIONS/1979e/art.pdf (VERIFIED, full text, scanned page read).

- Theorem 1. Assume GRH for the L-functions of the Jacobi symbols (./d) for every d = 1 (mod 4) that is prime or a product of two primes. Let n > 1 be odd, n - 1 = 2^t u with u odd. Then n is prime if and only if every **prime** a < c (log n)^2, a != n, satisfies a^u = 1 (mod n) or a^(2^j u) = -1 (mod n) for some 0 <= j < t. Here c is an absolute constant.
- Theorem 2 (unconditional). If n != 4 and a^(n-1) = 1 (mod n) for every prime a < (log n)^2, then n is squarefree.
- Theorem 3 (unconditional). For every odd prime p there is a prime a < 4 (log p)^2 with a^(p-1) != 1 (mod p^2).
- So restricting Miller's test to prime bases, under GRH for quadratic characters only, dates from 1979.

**Bach 1990**, "Explicit bounds for primality testing and related problems", Math. Comp. 55 (1990) 355-380, https://doi.org/10.1090/S0025-5718-1990-1023756-8 (VERIFIED, abstract, Crossref record). Under ERH a composite m has a witness in the sense of Miller or of Solovay-Strassen that is at most 2 (log m)^2. As summarised by Lamzouri-Li-Soundararajan (introduction; VERIFIED there): under GRH the least prime outside a proper subgroup H of (Z/qZ)^* is below 2 (log q)^2, below 3 (log q)^2 if it must also not divide q, and at most (1 + o(1)) (log q)^2 asymptotically.

**Lamzouri, Li, Soundararajan**, "Conditional bounds for the least quadratic non-residue and related problems", Math. Comp. 84 (2015) 2391-2412, https://doi.org/10.1090/S0025-5718-2015-02925-1 , https://arxiv.org/abs/1309.3595 . Restated from arXiv version 3 of 8 Dec 2016 (VERIFIED, full text; the journal PDF was not opened).

> **Theorem 1.1.** Assume GRH. Let q >= 3000 be an integer and H a proper subgroup of G = (Z/qZ)^*.
> (1) Put A(q) = max(0, 2 log log q - 8/5 - sum over primes p | q of (log p)/(p - 1)) and B(q) = max(0, 2 log log q + 3 + 2 omega(q) (log log q)^2 / log q - 2 A(q)). Then the least prime l with l not dividing q and l not in H satisfies l <= (log q + B(q))^2.
> (2) If q is not divisible by any prime below (log q)^2, then there is a prime l <= (log q)^2 with l not in H.

Here omega(q) is the number of distinct prime factors and log is the natural logarithm. Their Corollary 1.1: under GRH the least quadratic non-residue modulo a prime q >= 5 is below (log q)^2.

Version warning. Version 3 corrects an error in Lemma 6.1 that affected the asymptotic Theorems 1.2 and 1.3 only. In version 3, Theorem 1.2 has the constants alpha(2) = 0.8, alpha(3) = 0.7, alpha(h) = 0.66 for h > 3. The published corrigendum is Math. Comp. 86 (2017) 2551-2554, https://doi.org/10.1090/mcom/3261 (existence VERIFIED by a search-engine listing of the AMS page; text not read). Do not cite the constants of the 2015 journal version of Theorems 1.2 and 1.3.

The tool this project needs from the same paper is not Theorem 1.1 but the explicit smoothed sums: Lemma 2.2 (for a primitive character modulo q >= 3 and x > 1, an explicit formula with remainder for the sum of Lambda(n) chi(n) log(x/n) over n <= x, under GRH) and Lemma 3.1 (passage to imprimitive characters). Both were located in the text; Lemma 2.2 was read in full.

**Jao, Miller, Venkatesan**, "Expander graphs based on GRH with an application to elliptic curve cryptography", J. Number Theory 129 (2009) 1491-1504, https://arxiv.org/abs/0811.0647 , https://doi.org/10.1016/j.jnt.2008.11.006 (VERIFIED, full text of arXiv version 2).

- Theorem 1.1. Let K be a number field of degree n, m an integral ideal, G the narrow ray class group of K relative to m, and q = D * N(m) with D the discriminant of K. Let S_x be the multiset of the images in G, with their inverses, of the prime ideals coprime to m whose norm is a prime at most x. Assume GRH for the characters of G. Then the Cayley graph of G with respect to S_x has trivial eigenvalue 2 li(x) + O(n x^(1/2) log(xq)), and every nontrivial eigenvalue has absolute value O(n x^(1/2) log(xq)). If B > 2 and x >= (log q)^B, the nontrivial eigenvalues are O((lambda_triv log lambda_triv)^(1/2 + 1/B)). The first two implied constants are absolute; the third depends only on B and n.
- Corollary 1.3. For fixed B > 2 and n, with x >= (log q)^B and q large, a random walk of length at least C log|G| / log log q from any vertex lands in any fixed subset S with probability at least |S| / (2 |G|).
- For K = Q the group is (Z/qZ)^* and the generators are the primes up to (log q)^(2 + delta).
- The paper contains no primality-testing application (the word occurs only in a citation of Bach 1990) and no explicit constants. It cannot be cited for a numerical error bound.

**Peralta, Shoup**, "Primality testing with fewer random bits", Comput. Complexity 3 (1993) 355-367, https://doi.org/10.1007/BF01275488 (VERIFIED, abstract). Candidates x, x+1, ..., x+k-1 with one uniform x. For k = ceil((1/2) log2 n) the Miller-Rabin error is at most n^(-1/2 + o(1)), improving a bound n^(-1/4 + o(1)) of Bach; for Solovay-Strassen the same bound is obtained only when the number of distinct prime factors is o(log n / log log n). Unconditional; full-width bases.

### 4.2 Random short prime bases with an explicit worst-case bound under GRH

I found none. What exists:

- Deterministic use of all small prime bases under GRH (Miller, Lenstra, Bach, Lamzouri-Li-Soundararajan).
- Qualitative equidistribution of small primes in (Z/qZ)^* under GRH (Jao-Miller-Venkatesan), with unspecified constants.
- Structured full-width bases without GRH (Peralta-Shoup, and the earlier analysis they improve).
- Explicit GRH bounds for primes in residue classes that could feed such a result but do not state one: Lamzouri-Li-Soundararajan Lemmas 2.2 and 3.1; Ernvall-Hytonen, Palojarvi, https://arxiv.org/abs/2003.01925 (an explicit error term for psi(x, chi) under GRH; VERIFIED, abstract).
- Practice without proof: LibTomMath's `mp_prime_is_prime` (https://github.com/libtom/libtommath/blob/develop/mp_prime_is_prime.c ; VERIFIED, source) draws random Miller-Rabin bases of reduced random length and justifies the size limit in a comment by GRH and Bach's 2 (log a)^2 bound. Its bases are not required to be prime and no error probability is derived.
- Fixed small prime bases are common in libraries and are exactly what the adversarial constructions exploit (section 3.4).

Searches run: two extended and several standard web searches combining "random prime bases", "small primes", "GRH", "error probability", "Chebotarev", "character sum", "strong pseudoprime", "fewer random bits". A negative search result is not a proof of absence.

### 4.3 Smooth (non-uniform) sampling of prime bases

I found none in the primality-testing literature. Smoothed prime sums are standard in analytic number theory (for example the log(x/n) weight in Lamzouri-Li-Soundararajan Lemma 2.2). Choosing the sampling law of the bases to match such a weight, as the min-of-three law in the specification does, was not found anywhere.

## 5. Part 4: cross-base consistency of roots of unity

### 5.1 What each source contains

| Source | What is fixed across rounds | Where | Bases | Proven bound | Status |
|---|---|---|---|---|---|
| Davenport, "Primality testing revisited", ISSAC 1992, 123-129, https://doi.org/10.1145/143242.143290 | the set of all observed square roots of -1; composite when it has more than two elements. Also: some base must reach -1 at the last squaring (maximal 2-order); perfect-square tests on 3n+1 and 8n+1 | Z/n | fixed primes 3, 5, ..., 31, then further primes | none in the code; the documentation string repeats the 4^-10 heuristic | Paper UNVERIFIED at source (host refused access). Algorithm VERIFIED in the FriCAS source that implements it: `IntegerPrimesPackage` in https://github.com/fricas/fricas/blob/master/src/algebra/intfact.spad (variables `rootsMinus1`, `count2Order`; the header cites the ISSAC 1992 paper; the two square tests are attributed in a comment to Damgard and Landrock) |
| The Prime Pages, "Finding primes and proving primality", section 2.3, https://t5k.org/prove/prove2_3.html ; Wikipedia, "Miller-Rabin primality test", section "Combining multiple tests", https://en.wikipedia.org/wiki/Miller%E2%80%93Rabin_primality_test | compare a^((n-1)/4) for two bases: both are square roots of -1 and must be equal or opposite, otherwise a gcd factors n | Z/n | any two bases | none | VERIFIED (both pages). The worked example n = 46856248255981 was recomputed here: it equals 4840261 * 9680521 with q = 2p - 1, so 8n + 1 is a square |
| Berrizbeitia, Berry 2000 (row 10 of section 2.1) | a root of unity omega of order r modulo n (the notion called omega-prime to base a) | Z/n | random | (2r)^(-nu) for nu rounds | Abstract VERIFIED. Definition and theorem UNVERIFIED |
| Berrizbeitia, Olivieri, Proc. Amer. Math. Soc. 136 (2008) 3095-3104, https://doi.org/10.1090/S0002-9939-08-09303-9 | the same notion, for n = 1 (mod r) | Z/n | all bases in a range | deterministic under ERH; r = 2 gives Miller's theorem | VERIFIED (abstract, Crossref record) |
| Damgard, Frandsen (row 7) | EQFTwc: a primitive 24th root of unity r24 built in the first iteration from an element that looks like a non-square (Jacobi symbol of the norm) and a non-cube (cubic residuosity); later iterations require z^((n^2-1)/24) to be a power of r24. EQFTac: third and fourth roots found in any iteration are reused by later ones | Z_n[x]/(x^2 - c) | random | 256/331776^t | VERIFIED (full text, sections 2 and 5, Algorithm 2) |
| same, section 5.1, auxiliary test "MR'" | first iteration: a base of Jacobi symbol -1 must satisfy z^((n-1)/2) = -1; later iterations: z^((n-1)/2) = +1 or -1 (sign reconstructed) | Z/n | random | 2^(1 - omega(n)) per iteration; offered only as an explanation | VERIFIED (full text) |
| Seysen (rows 8a, 8b) | algorithm MR2: for n = 1 (mod 8), reject squares, take a small c with (c/n) = -1, compute alpha = c^((n-1)/8) mod n, require alpha^4 = -1, set eps = alpha. For other n the anchor comes from a power of 2. Each later round takes random z with Jacobi symbol of the norm equal to -1 and requires z^((n^2-1)/8) to be one of eps, -eps, eps^3, -eps^3 | anchor in Z/n when n = 1 (mod 8); rounds in Z_n[x]/(x^2 - c) | small c for the anchor; random z | 2^(-12t); with third roots 16 * 24^(-4t) | VERIFIED (full text, note c) |
| Narayanan, "Improving the speed and accuracy of the Miller-Rabin primality test", MIT PRIMES-USA 2014, https://math.mit.edu/research/highschool/primes/materials/2014/Narayanan.pdf | nothing across bases | Z/n | 2 and the least Jacobi non-residue | classification: liar density is 1/4 exactly for (2k+1)(4k+1) with k odd and for Carmichael numbers pqr with all factors 3 (mod 4); between 1/6 and 1/4 for (2k+1)(4k+1) with k even; 1/6 for (2k+1)(6k+1) with k odd; otherwise at most 5/32 (the lower limit on n in that theorem was lost in text extraction; 9 and 25 are exceptions). Proposes removing the first two families by testing whether 8n+1 or 3n+1 is a square | VERIFIED (full text). Not refereed |
| Grau, Oller-Marcen, Sadornil, "A primality test for Kp^n+1 numbers", Math. Comp., published electronically 10 June 2014, https://www.unioviedo.es/grau/ARTICULOS%20PUBLICADOS/articulo42.pdf , https://doi.org/10.1090/S0025-5718-2014-02849-4 | nothing across bases. Defines p-strong probable primes for a prime p dividing N - 1 through the cyclotomic polynomial Phi_p | Z/N | single base | none for the probabilistic use; a deterministic certificate for K < p^n | VERIFIED (full text). Volume and pages (84 (2015) 505-512) UNVERIFIED |
| Damgard, Landrock, Pomerance 1993, Theorem 4, https://doi.org/10.1090/S0025-5718-1993-1189518-9 | nothing across bases | Z/n | | the composites with liar density above 1/8 are exactly: (m+1)(2m+1) with both factors prime; (m+1)(3m+1) with both prime and 3 (mod 4); Carmichael numbers p1 p2 p3 with the same power of 2 exactly dividing each p_i - 1; and 9, 25, 49 | VERIFIED (full text, scanned page read; the definition of the set C_3 as "density above 1/8" was inferred from the proof on p. 187) |

### 5.2 Answer to the question

None of the sources I could read contains either rule with a proven bound:

- the three-witness eighth-root rule (three bases of Jacobi symbol -1; z_i = a_i^((N-1)/8) in Z/N; z_1^4 = -1; z_2 and z_3 among z_1, -z_1, z_1^3, -z_1^3);
- the four-witness fourth-root rule (four bases of Jacobi symbol -1; z_i = a_i^((N-1)/4); z_1^2 = -1; z_i = z_1 or -z_1).

The nearest published items are:

1. Seysen's SQFT. Its anchor for n = 1 (mod 8) is computed exactly as the first Phi8 step, and its later rounds use the same four-target rule with the same Jacobi restriction, but in the quadratic extension ring. Per unit of work both multiply the bound by about 1/64 (SQFT: 2^-12 for 2 units; Phi8: 1/64 per exponentiation when N has at least three prime factors).
2. Berrizbeitia-Berry. It is the same idea inside Z/N with a general r. By its abstract the bound is 1/(2r) per round over all bases: 1/8 for r = 4 and 1/16 for r = 8. The Phi4 and Phi8 bounds per retained base are smaller (1/16; 1/64, 1/40, 1/25). I could not read the full text, so I cannot exclude that it contains sharper statements for special cases. This is the main residual risk for any novelty claim.
3. The Prime Pages remark, which is the fourth-root rule for two bases without any probability statement.

The exact screens also have precedent. The test "8n + 1 is a square" for the family (m+1)(2m+1) and "3n + 1 is a square" for (m+1)(3m+1) are in the FriCAS code (attributed to Damgard and Landrock) and in Narayanan. I did not find the test "16N + 9 is a square" (family q = 4p - 3); the general discriminant (r-1)^2 + 4rn for the family (k+1)(rk+1) gives it for r = 4, and whether Davenport's paper states the general form is UNVERIFIED.

## 6. Part 5: average-case results for random inputs

**Damgard, Landrock, Pomerance**, "Average case error estimates for the strong probable prime test", Math. Comp. 61 (1993) 177-194, https://doi.org/10.1090/S0025-5718-1993-1189518-9 , https://math.dartmouth.edu/~carlp/PDF/paper88.pdf (VERIFIED, full text, scanned pages 177-179 and 186-187 read).

Model: draw odd k-bit integers uniformly until one passes t strong tests with independent uniform bases; p_{k,t} is the probability that the output is composite.

- p_{k,1} < k^2 4^(2 - sqrt(k)) for k >= 2.
- p_{k,t} < k^(3/2) 2^t t^(-1/2) 4^(2 - sqrt(tk)) for t = 2, k >= 88, and for 3 <= t <= k/9, k >= 21.
- p_{k,t} < (7/20) k 2^(-5t) + (1/7) k^(15/4) 2^(-k/2 - 2t) + 12 k 2^(-k/4 - 3t) for t >= k/9, k >= 21.
- p_{k,t} < (1/7) k^(15/4) 2^(-k/2 - 2t) for t >= k/4, k >= 21.
- Numerical examples from the abstract: p_{100,10} <= 2^-44, p_{300,5} <= 2^-60, p_{600,1} <= 2^-75.
- p_{k,t} <= 4^(1-t) p_{k,1} / (1 - p_{k,1}) for k >= 2, t >= 2, and p_{k,t} <= 4^-t for all k >= 51.
- Theorem 5: the number of Carmichael numbers up to x with exactly three prime factors is at most (1/4) x^(1/2) (ln x)^(11/4).
- The introduction explains why 4^-t does not follow for random inputs from the worst-case theorem alone: the density of primes among the inputs matters.

My evaluation of the first formula at the project's sizes: k = 1024 gives 2^-40; 2048 gives 2^-64.5; 4096 gives 2^-100; 8192 gives 2^-151; 16384 gives 2^-224.

**Kim, Pomerance**, "The probability that a random probable prime is composite", Math. Comp. 53 (1989) 721-741, https://doi.org/10.1090/S0025-5718-1989-0982368-4 , https://math.dartmouth.edu/~carlp/PDF/paper72.pdf (VERIFIED, full text of the first page). Model: a random odd n <= x and a random b with 1 < b < n - 1; accept if b^(n-1) = 1 (mod n) (the Fermat test, not the strong test). P(x) is the probability that an accepted n is composite. Results stated in the abstract: P(10^100) < 2.77e-8, and P(x) <= (log x)^-197 for x >= 10^(10^5). That P(x) tends to 0 was known from earlier work cited there.

**Later work.** Einsele, Paterson, "Average case error estimates of the strong Lucas test", https://arxiv.org/abs/2306.09472 , journal version https://doi.org/10.1007/s10623-023-01347-w : for the strong Lucas test with random parameters, q_{k,1} < log(k) k^2 4^(2.3 - sqrt(k)) for k >= 2 (Theorem 22; VERIFIED, full text of the arXiv version). The Damgard-Frandsen and Seysen papers contain average-case tables for their tests (2^-143 in the report, 2^-155 in the journal abstract, and 2^-134, for k = 500 and t = 2).

**Why not one round, in one paragraph for the paper.** For a uniformly random 1024-bit odd input, one random-base strong round already gives an error below 2^-40 by the first formula. That statement averages over inputs. It says nothing about a fixed input, an input of special form, or an input chosen by someone else; for those the only proven statements are the per-input bounds of section 2, and for the strong test the bound 1/4 is attained (Theorem 4 above, Narayanan's classification). grhprime's guarantee is of the per-input kind, which is why it runs 3, 4 or 7 rounds. A user who tests uniformly random candidates of 1024 bits or more does not need this program and should be told so.

## 7. Part 6: exponentiation with a small base

| Source | What it says or does | Status |
|---|---|---|
| Menezes, van Oorschot, Vanstone, Handbook of Applied Cryptography (1997), chapter 14, Algorithm 14.79 and Note 14.81, https://cacr.uwaterloo.ca/hac/about/chap14.pdf | Left-to-right binary exponentiation multiplies only by the fixed base g. If g fits in a single-precision integer (g = 2 is the example) the multi-precision product A*g takes linear time | VERIFIED (full text) |
| OpenSSL, `crypto/bn/bn_exp.c`, https://github.com/openssl/openssl/blob/master/crypto/bn/bn_exp.c | `BN_mod_exp` calls `BN_mod_exp_mont_word` when the base has one word, the modulus is odd and no constant-time flag is set. That routine is a left-to-right binary ladder: Montgomery squarings of the accumulator, with the small factor collected in one machine word and folded in by a word multiplication and a reduction only when the word would overflow | VERIFIED (source) |
| OpenSSL `CHANGES.md`, section for 0.9.5a to 0.9.6 (24 Sep 2000), https://github.com/openssl/openssl/blob/master/CHANGES.md | Announces the routine for small bases as roughly 15% faster than the generic Montgomery exponentiation (about 7% for a full Diffie-Hellman exchange) | VERIFIED (source) |
| GMP, `mpn/generic/powm.c`, header comment (development mirror, https://github.com/gmp-mirror/gmp ) | The TODO list names the idea: handle small bases with an initial reduction-free phase; when the base is one limb, avoid the k-ary method by keeping a factor B^n in the accumulator and multiplying by B times the base, followed by a multiplication by 1/B modulo M. Not implemented for general one-limb bases | VERIFIED (mirror source) |
| GMP NEWS, changes from 6.2 to 6.3, https://github.com/gmp-mirror/gmp/blob/master/NEWS | "New special code for base = 2 in mpz_powm reduces the average time" for the primality functions. In the mirror, `mpn_powm` dispatches to a static `mpn_2powm` when the base is the single limb 2 | VERIFIED (mirror source) and measured on the installed 6.3.0, Appendix A |
| FLINT 3.5.0, `fmpz_powm`, https://flintlib.org/doc/fmpz/index.html | Same behaviour as GMP for base 2; no gain for other one-limb bases | Measured, Appendix A. Source not read |
| gwnum (Prime95 arithmetic library, version 30.19), `gwnum.h`, mirror https://github.com/shafferjohn/Prime95/blob/master/gwnum/gwnum.h | A small constant (limit `GWMULBYCONST_MAX` = 255, default maximum 3, described as the base-3 Fermat PRP case) can be multiplied into the result of every squaring during normalization (`gwsetmulbyconst`, option `GWMUL_MULBYCONST`). The base multiplications of a small-base PRP test therefore cost almost nothing | VERIFIED (mirror of the source). That OpenPFGW and LLR rely on it is UNVERIFIED (memory) |
| US patent 9,520,995 B2, "Efficient prime-number check" (priority 2011, granted 2016), https://patents.google.com/patent/US9520995B2/en | States that a Fermat test with base 2 costs a third less than with an arbitrary base under the binary method, and claims a Montgomery variant said to save a quarter | VERIFIED (patent text as extracted by the fetch tool from the Google Patents page; the scanned USPTO file was not read). Legal relevance for a one-limb prime base was not assessed |
| LibTomMath `mp_prime_is_prime`, https://github.com/libtom/libtommath/blob/develop/mp_prime_is_prime.c | Random short Miller-Rabin bases; see section 4.2 | VERIFIED (source) |
| PARI/GP, `Fp_pow` in `src/basemath/arith1.c`, https://pari.math.u-bordeaux.fr/ | Special path for base 2 (square and double) | UNVERIFIED (memory; the repository web interface returned an error) |
| Cohen, A Course in Computational Algebraic Number Theory (Springer 1993), section 1.2, https://doi.org/10.1007/978-3-662-02945-9 ; Knuth, The Art of Computer Programming vol. 2, section 4.6.3, https://www-cs-faculty.stanford.edu/~knuth/taocp.html | Remarks that the left-to-right method is preferable when the base is small | UNVERIFIED (memory; the DOI is also from memory) |
| GMP mailing-list discussion, archive at https://gmplib.org/list-archives/gmp-devel/ | Not searched successfully; the NEWS entry and the source comment above are the documented evidence | UNVERIFIED (nothing found) |

Answers.

- The saving of the window multiplications for a one-limb base is documented (textbook 1997, OpenSSL 2000, GMP source comment).
- Libraries that special-case it: OpenSSL (any one-word base), GMP 6.3 (base 2 only), gwnum (constants up to 255), and reportedly PARI (base 2).
- GMP 6.3.0 and FLINT 3.5.0 do not special-case one-limb bases other than 2. That part of the specification's statement stands.

## 8. Two lists for the paper

### 8.1 What a referee would say is not new

1. Fixing a root of unity found in one round and requiring later rounds to agree with it: Berrizbeitia-Berry 2000, Damgard-Frandsen 2003/2006, Seysen 2005, with proven bounds; Davenport 1992 and the Prime Pages without.
2. Taking the first base with Jacobi symbol -1 and demanding the value -1 at the top level: Damgard-Frandsen's auxiliary test and Seysen's start-up algorithm, which for N = 1 (mod 8) computes c^((N-1)/8) and checks that its fourth power is -1.
3. Removing the families (m+1)(2m+1) and (m+1)(3m+1) by a perfect-square test: FriCAS code (attributed to Damgard-Landrock), Narayanan 2014. The classification of high-liar composites: Damgard-Landrock-Pomerance 1993, Theorem 4.
4. Reaching a proven 1e-4 in about 3 selfridges for every N: SQFT3 (ePrint; no refereed version found), Mueller 2003 for N = 3 (mod 4). Seven Miller-Rabin rounds are not the competitor to beat.
5. Prime bases suffice for Miller's test under GRH (Lenstra 1979); explicit GRH bounds for the least prime outside a subgroup (Bach 1990; Lamzouri-Li-Soundararajan 2015); small primes equidistribute in (Z/q)^* under GRH (Jao-Miller-Venkatesan 2009).
6. A short base makes the exponentiation cheaper: Handbook of Applied Cryptography, OpenSSL, GMP 6.3 for base 2, gwnum. GMP's and FLINT's BPSW already get this saving on their base-2 test.
7. BPSW is faster in practice and has no known counterexample; average-case bounds make one round enough for random inputs.
8. Running independent rounds on separate threads.
9. GRH does not reduce the number of sequential squarings or the number of rounds; the specification already says so.

### 8.2 What may be new

Each item is "not found in the sources read", not a priority claim.

1. An explicit, numerical worst-case error bound, under GRH for Dirichlet L-functions, for strong-type tests whose bases are random 64-bit primes, valid for every N in a stated range (the lemma delta(N) <= 4e-4 and the transfer function f). Section 4.2.
2. Sampling the prime bases from a smooth law (minimum of three uniform words) chosen to make the character-sum estimate sharp. Section 4.3.
3. The Jacobi-restricted anchored rules carried out entirely in Z/N, with exact acceptance probabilities A B^3 and A C^2 and the two discriminant screens, giving a proven 1e-4 with 4 exponentiations for N = 5 (mod 8) and 3 for N = 1 (mod 8). The residual risk is the unread full text of Berrizbeitia-Berry 2000. The screen "16N + 9 is a square" was not found elsewhere.
4. Measurements: a one-limb-base ladder built on GMP's own kernels against `mpz_powm`, and an end-to-end comparison of proven-bound procedures with BPSW at 1 to 16 kbit. Measurements are data, not mathematical novelty.

What cannot be claimed: that the procedure is faster than every published algorithm with a proven bound. In selfridges it ties the best published count for N = 1 (mod 8) and is behind it for the other two classes.

## 9. Corrections to the specification and to earlier notes

1. **SPEC section 1, sentence on `mpz_powm`.** GMP 6.3.0 has special code for base 2 (NEWS; `mpn_2powm`). Measured here: base 2 takes 0.83 to 0.89 of the full-width time at 1024 to 8192 bits; one-limb bases other than 2 show no gain (0.96 to 1.06). The sentence should say that GMP exploits base 2 only, and that the BPSW baselines therefore already include a short-base saving of the same size as the one-limb ladder's.
2. **SPEC sections 4 and 6, baseline `gmp31`.** The seven extra rounds use bases from a default-seeded generator created inside the call. They are deterministic given N. The column must be labelled "no proven bound", like `gmp24`. Only `mr7` with operating-system randomness carries the 4^-7 bound.
3. **SPEC section 1, "7 rounds stay necessary" for N = 3 (mod 4).** True for strong tests with integer bases. Published quadratic-extension tests reach a proven 1e-4 for that class at about 3 selfridges (Mueller 2003; SQFT3), and RQFT plus one Miller-Rabin round at 4. The paper needs such a baseline, implemented with the same care as the main kernel, or it must state plainly that S7 is not the cheapest known proven route.
4. **Earlier notes `primality/research/grh/anchor.md` and `primality/research/grh-depth/phi8/README.md`, prior-work paragraphs.** They list Davenport, Narayanan, Damgard-Landrock-Pomerance, Grau et al. and Jao-Miller-Venkatesan, and miss the closest prior art: Berrizbeitia-Berry 2000, Damgard-Frandsen 2003/2006, Seysen 2005, and the Prime Pages remark. Their statements about the listed sources are accurate as far as I could check.
5. **Citations of Mueller's n = 3 (mod 4) test.** The journal bound is 1/331000; the figure 1/131040 found in several secondary sources is the preliminary one.
6. **Citations of Lamzouri-Li-Soundararajan.** Use arXiv version 3 or the 2017 corrigendum for Theorems 1.2 and 1.3. Theorem 1.1 and the lemmas of sections 2 and 3 are not affected according to the arXiv comment.
7. **Wall-clock claims with threads.** Seven Miller-Rabin rounds parallelize as well as three anchored rounds. A thread table without `mr7` on seven threads would mislead.

## Appendix A. Local measurements

Machine: the project host, under unrelated load (load average 158 to 183 during the runs). One thread. Thread CPU time, minimum over repetitions. Exponent (n-1)/2 for a random odd n with the top bit set. Indicative only.

GMP 6.3.0, `mpz_powm`, milliseconds:

| bits | base 2 | base 3 | base 2^64 - 59 | random 64-bit base | random full-width base | base 2 / full |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 0.2047 | 0.2457 | 0.2446 | 0.2316 | 0.2308 | 0.887 |
| 2048 | 1.3145 | 1.5504 | 1.5538 | 1.5590 | 1.5491 | 0.849 |
| 4096 | 9.6447 | 11.5484 | 11.3489 | 11.1817 | 11.5593 | 0.834 |
| 8192 | 74.7064 | 82.5998 | 80.7266 | 81.6809 | 83.7870 | 0.892 |

FLINT 3.5.0, `fmpz_powm`, milliseconds:

| bits | base 2 | base 3 | base 2^64 - 59 | random full-width base | base 2 / full |
|---:|---:|---:|---:|---:|---:|
| 1024 | 0.1983 | 0.2315 | 0.2213 | 0.2218 | 0.894 |
| 2048 | 1.2464 | 1.4818 | 1.4808 | 1.4821 | 0.841 |
| 4096 | 9.4735 | 10.8556 | 10.9462 | 10.8991 | 0.869 |

Program for the GMP table (the FLINT one is the same with `fmpz_powm`); compile with `cc -O2 file.c -lgmp`:

```c
#include <stdio.h>
#include <time.h>
#include <gmp.h>
static double now(void){ struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
int main(void){
  gmp_randstate_t st; gmp_randinit_mt(st); gmp_randseed_ui(st, 20261127UL);
  int sizes[] = {1024, 2048, 4096, 8192};
  for (int si=0; si<4; si++){
    int bits = sizes[si];
    mpz_t n,e,b,r; mpz_inits(n,e,b,r,NULL);
    mpz_urandomb(n, st, bits); mpz_setbit(n, bits-1); mpz_setbit(n, 0);
    mpz_sub_ui(e, n, 1); mpz_fdiv_q_2exp(e, e, 1);
    int reps = bits <= 2048 ? 60 : (bits <= 4096 ? 25 : 9);
    printf("%d", bits);
    for (int k=0;k<5;k++){
      if (k==0) mpz_set_ui(b,2);
      else if (k==1) mpz_set_ui(b,3);
      else if (k==2) { mpz_set_ui(b,0); mpz_setbit(b,64); mpz_sub_ui(b,b,59); }
      else if (k==3) { mpz_urandomb(b, st, 63); mpz_setbit(b,63); }
      else mpz_urandomm(b, st, n);
      double best = 1e9;
      for (int i=0;i<reps;i++){ double t0=now(); mpz_powm(r,b,e,n); double t1=now(); if (t1-t0<best) best=t1-t0; }
      printf(" %.4f", best*1e3);
    }
    printf("\n"); mpz_clears(n,e,b,r,NULL);
  }
  return 0;
}
```

One arithmetic check was also run: the Prime Pages example of section 5.1 (both fourth-root values square to -1, their difference shares the factor 4840261 with n).

## Appendix B. Access log

- Read in full text: Lamzouri-Li-Soundararajan (arXiv v3), Jao-Miller-Venkatesan (arXiv v2), Lenstra 1979 (scan), Damgard-Landrock-Pomerance (scan, pages 177-179 and 186-189), Kim-Pomerance (scan, first page), Pomerance 1984, Chen-Greene, Grantham 1998 (arXiv), Damgard-Frandsen (BRICS report), Seysen (PostScript), Narayanan, Grau et al., Baillie-Fiori-Wagstaff (arXiv v2), Einsele-Paterson (arXiv v1), Handbook of Applied Cryptography chapter 14, and the source files named in sections 3, 5 and 7.
- Read as abstracts only: Mueller 2001 and 2003, Damgard-Frandsen journal version, Peralta-Shoup, Zhang, Bach, Solovay-Strassen, Baillie-Wagstaff, Pomerance-Selfridge-Wagstaff, Berrizbeitia-Berry, Berrizbeitia-Olivieri, Miller (STOC version), Albrecht et al., Massimo-Paterson, Sorenson-Webster, Ernvall-Hytonen-Palojarvi.
- Not opened: Rabin 1980, Monier 1980, Arnault 1997, Davenport 1992 (paper), Miller 1976 (journal), the Mo-Jones preprint, the 2017 corrigendum.
- The only full text of Berrizbeitia-Berry reachable was on an unofficial mirror; it was not used.
- One attempt to open the ISSAC 1992 PDF in the browser pane produced a save dialog instead of a page; nothing was saved by me.

## References with status

Short forms used above; every entry has its URL at first mention in the text. Status as in the tables.

- Albrecht, Massimo, Paterson, Somorovsky 2018. ePrint 2018/749. VERIFIED (abstract).
- Arnault 1997. Math. Comp. 66, 869-881. UNVERIFIED at source; via Einsele-Paterson Theorem 8.
- Bach 1990. Math. Comp. 55, 355-380. VERIFIED (abstract).
- Bach, Fernando 2016, "Infinitely many Carmichael numbers for a modified Miller-Rabin prime test", https://arxiv.org/abs/1512.00444 . VERIFIED (abstract); listed by ACM as citing Berrizbeitia-Berry; not otherwise used.
- Baillie, Fiori, Wagstaff 2021, "Strengthening the Baillie-PSW primality test", arXiv:2006.14425. VERIFIED (full text). Journal reference (Math. Comp. 90 (2021) 1931-1955) UNVERIFIED.
- Baillie, Wagstaff 1980. VERIFIED (abstract).
- Berrizbeitia, Berry 2000. VERIFIED (abstract).
- Berrizbeitia, Olivieri 2008. VERIFIED (abstract).
- Castillo, Garcia-Pulgarin, Velasquez-Soto, "q-pseudoprimality: a natural generalization of strong pseudoprimality", https://arxiv.org/abs/1412.5226 . VERIFIED (full text); notes that the omega-prime notion needs primitive roots of unity.
- Chen, Greene 2003. VERIFIED (full text).
- Damgard, Frandsen 2003/2006. VERIFIED (full text of BRICS RS-03-9; journal abstract). The ePrint version 2001/102 is an earlier text without the worst-case constant in its abstract.
- Damgard, Landrock, Pomerance 1993. VERIFIED (full text).
- Damgard, Landrock, "Improved bounds for the Rabin primality test", Proc. 3rd IMA Conference on Cryptography and Coding. UNVERIFIED; known here only from the reference list of the ISSAC 1992 paper on the ACM page and from the FriCAS comment.
- Davenport 1992. Paper UNVERIFIED; implementation VERIFIED.
- Einsele, Paterson 2023. VERIFIED (full text).
- Ernvall-Hytonen, Palojarvi 2020/2022. VERIFIED (abstract).
- Grantham 1998; Grantham, "Frobenius pseudoprimes", Math. Comp. 70 (2001) 873-891, https://arxiv.org/abs/1903.06820 . VERIFIED (full text; abstract).
- Grau, Oller-Marcen, Sadornil 2014/2015. VERIFIED (full text).
- Jao, Miller, Venkatesan 2009. VERIFIED (full text).
- Kim, Pomerance 1989. VERIFIED (first page).
- Lamzouri, Li, Soundararajan 2015 and arXiv v3 2016. VERIFIED (full text of v3).
- Lenstra 1979. VERIFIED (full text).
- Massimo, Paterson 2020. VERIFIED (abstract).
- Menezes, van Oorschot, Vanstone 1997. VERIFIED (full text of chapter 14).
- Miller 1975/1976. VERIFIED (abstract of the STOC version).
- Monier 1980; Rabin 1980. UNVERIFIED at source; via Damgard-Landrock-Pomerance.
- Mueller 2001; Mueller 2003. VERIFIED (abstracts).
- Narayanan 2014. VERIFIED (full text).
- Peralta, Shoup 1993. VERIFIED (abstract).
- Pomerance 1984. VERIFIED (full text).
- Pomerance, Selfridge, Wagstaff 1980. VERIFIED (abstract).
- Seysen 2005. VERIFIED (abstract; full text by text extraction).
- Solovay, Strassen 1977. VERIFIED (abstract).
- Sorenson, Webster, "Strong pseudoprimes to twelve prime bases", https://arxiv.org/abs/1509.00864 , https://doi.org/10.1090/mcom/3134 . VERIFIED (abstract: the least strong pseudoprimes to the first 12 and 13 prime bases are determined). That the first 12 prime bases decide primality below 2^64 is UNVERIFIED (memory) and is relevant to the exact 64-bit test of SPEC section 2.3.
- Zhang 2002. VERIFIED (abstract).
