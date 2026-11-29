# A4 statistical validation

**A4 rejected 0 primes in 1,884,504 decisions.** The largest observed composite acceptance frequency divided by its printed bound was **1.010498** for **146611** (4,139/16,384, one-sided binomial *p* = 0.221418). The composite experiment covered 4,554,752 fresh decisions across 83 input-and-plan combinations. 69 of 70 distinct composites produced a probable-prime verdict in these trials.

Across 13 anchored plans on 12 distinct composites, A4 returned probable-prime **17 times**, against **17.42 expected** from exact enumeration. The largest anchored frequency-to-bound ratio was **0.058594** for 3281. The smallest one-sided bound-test *p* across all configurations was 0.221418.

## Prime decisions

Each input ran in the full product of four modes (default, `-S`, `-J`, `--no-sqft3`), three targets (`-k 20`, `128`, `256`), and two trial settings (on and `--no-trial`). Both `prime` and `probable-prime` count as accepted. The driver checked one output per input and verified the printed exponent on every probable-prime line.

| Family | Inputs | Decisions | prime | probable-prime | composite |
| --- | --- | --- | --- | --- | --- |
| All primes below 1,000,000 | 78,498 | 1,883,952 | 941,988 | 941,964 | 0 |
| Mersenne | 8 | 192 | 0 | 192 | 0 |
| Proth | 6 | 144 | 0 | 144 | 0 |
| Random, 64–1024 bits | 9 | 216 | 0 | 216 | 0 |

Each table entry below gives **prime / probable-prime / composite per mode**. All four modes contributed a separate run to each column.

| Target | Trial on | Trial off |
| --- | --- | --- |
| 20 | 78,498 / 23 / 0 | 1 / 78,520 / 0 |
| 128 | 78,498 / 23 / 0 | 1 / 78,520 / 0 |
| 256 | 78,498 / 23 / 0 | 1 / 78,520 / 0 |

The rejected-prime list is **empty**. There were **0** probable-prime exponents below target.

The small-prime list came from an independent sieve of Eratosthenes. For each Mersenne exponent 89, 107, 127, 521, 607, 1279, 2203, 2281, trial division proved the exponent prime and the Lucas–Lehmer recurrence gave zero after exactly *p* − 2 iterations.

For the six Proth primes *n* = *h*·2^*m* + 1, each odd *h* satisfies 0 < *h* < 2^*m*. The triples (*h*, *m*, witness) were (43, 32, 3), (25, 64, 3), (21, 128, 5), (207, 256, 5), (223, 512, 3), (1125, 1024, 19). In each case Python verified that the witness raised to (*n* − 1)/2 was −1 modulo *n*.

The random corpus contained one prime at each of 64, 96, 128, 192, 256, 384, 512, 768, 1024 bits. Candidates and the 40 distinct Miller–Rabin bases for each passing candidate came from separate reproducible pseudorandom streams. Candidate construction used *n* = 2*tq* + 1 with a recursively certified prime *q* > √*n*. This samples primes with a known large factor of *n* − 1. After Miller–Rabin, a Pocklington witness certified each accepted input, with trial division at the leaves. The corpus file contains the numbers, witnesses and seeds. [Certificates and per-configuration results](prime_results.json)

## Composite scan and sampling

The sieve identified **82,016 odd composites** in 3 ≤ *n* < 200,000. Each scan passed all of them to the unmodified CLI once with `-v --no-trial --no-sqft3`. “Deterministic” counts rejections before random rounds. The last column counts probable-prime verdicts in discovery only.

| Additional flags | Deterministic | MR fallback | Anchored | Pilot accepts |
| --- | --- | --- | --- | --- |
| `-k 1` | 223 | 81,793 | 0 | 58 |
| `-k 6 -S` | 73,190 | 8,812 | 14 | 0 |
| `-k 6 -S -B 2` | 37,793 | 44,214 | 9 | 1 |
| `-k 8 -S -B 2` | 40,971 | 41,034 | 11 | 0 |

At `-k 1`, the planner prefers a single Miller–Rabin round on every surviving input. The 223 odd squares exit first. On fallback, `-v` reports `fallback=1` and the number of MR bases in `scalar`. At `-S -k 6` with the ordinary bound (*B* = 2048), 14 composites reach an A4 ring round. Limiting anchor discovery to *B* = 2 and raising the target to 8 adds a three-prime case, 29341, whose fixed base has different orders across its factors when more anchors are proposed.

The one-round MR holdout includes every `-k 1` pilot hit and all 12 distinct inputs with positive enumerated anchored probability. The higher-target MR table includes the fallback hits from the other pilots. The anchored holdout includes all positive standard-bound `-S -k 6` cases, the additional three-prime case, and a `-k 12` run on 3277 to exercise a scalar round. Every frequency uses fresh OS coins (`arc4random_buf` on this build) and repeated decimal lines on standard input to one unmodified A4 process per row. All workloads ran serially. Discovery decisions and witness replays are excluded from every frequency and *p*-value. [Pilot inputs and results](scan.json)

For each row, let *x* be the number accepted in *T* decisions and *b* = 2^(−*E*) the printed bound. The one-sided test uses the null hypothesis *p* ≤ *b* against the alternative *p* > *b*. The reported value is Pr[Binomial(*T*, *b*) ≥ *x*], the largest upper-tail probability under H₀. “Ratio” is (*x* / *T*) / *b*. A zero count gives *p* = 1 for this test. Values above 0.999999 are displayed at that threshold. All tests are individual and unadjusted. [Counts, plan transcripts and numeric results](measurements.json)

## Miller–Rabin frequencies

All 69 rows below use `-k 1`, `ring=0 scalar=1 fallback=1`, **E = 2**, **bound = 0.25**, and **T = 16,384**. The exact-frequency column counts passing bases by enumerating every allowed base from 1 through *n* − 1, including both endpoints. Factorizations are by trial division and exponents indicate repeated prime factors.

| n | Factorization | Accepts | Frequency | Exact frequency | Ratio | One-sided p |
| --- | --- | --- | --- | --- | --- | --- |
| 15 | 3 × 5 | 2334 | 0.1424561 | 0.1428571 | 0.569824 | >0.999999 |
| 57 | 3 × 19 | 572 | 0.0349121 | 0.0357143 | 0.139648 | >0.999999 |
| 87 | 3 × 29 | 339 | 0.0206909 | 0.0232558 | 0.082764 | >0.999999 |
| 703 | 19 × 37 | 3780 | 0.2307129 | 0.2307692 | 0.922852 | >0.999999 |
| 1035 | 3^2 × 5 × 23 | 389 | 0.0237427 | 0.0212766 | 0.094971 | >0.999999 |
| 1165 | 5 × 233 | 88 | 0.0053711 | 0.0051546 | 0.021484 | >0.999999 |
| 1191 | 3 × 397 | 27 | 0.0016479 | 0.0016807 | 0.006592 | >0.999999 |
| 1325 | 5^2 × 53 | 80 | 0.0048828 | 0.0045317 | 0.019531 | >0.999999 |
| 1541 | 23 × 67 | 2523 | 0.1539917 | 0.1571429 | 0.615967 | >0.999999 |
| 1729 | 7 × 13 × 19 | 1510 | 0.0921631 | 0.0937500 | 0.368652 | >0.999999 |
| 1897 | 7 × 271 | 139 | 0.0084839 | 0.0094937 | 0.033936 | >0.999999 |
| 1963 | 13 × 151 | 141 | 0.0086060 | 0.0091743 | 0.034424 | >0.999999 |
| 2133 | 3^3 × 79 | 172 | 0.0104980 | 0.0121951 | 0.041992 | >0.999999 |
| 2413 | 19 × 127 | 1122 | 0.0684814 | 0.0671642 | 0.273926 | >0.999999 |
| 3277 | 29 × 113 | 1508 | 0.0920410 | 0.0897436 | 0.368164 | >0.999999 |
| 3281 | 17 × 193 | 430 | 0.0262451 | 0.0262195 | 0.104980 | >0.999999 |
| 4187 | 53 × 79 | 1289 | 0.0786743 | 0.0807453 | 0.314697 | >0.999999 |
| 4777 | 17 × 281 | 88 | 0.0053711 | 0.0046064 | 0.021484 | >0.999999 |
| 8029 | 7 × 31 × 37 | 354 | 0.0216064 | 0.0201794 | 0.086426 | >0.999999 |
| 8911 | 7 × 19 × 67 | 3324 | 0.2028809 | 0.2000000 | 0.811523 | >0.999999 |
| 11041 | 61 × 181 | 2082 | 0.1270752 | 0.1222826 | 0.508301 | >0.999999 |
| 11921 | 7 × 13 × 131 | 12 | 0.0007324 | 0.0008389 | 0.002930 | >0.999999 |
| 14089 | 73 × 193 | 215 | 0.0131226 | 0.0140545 | 0.052490 | >0.999999 |
| 20801 | 11 × 31 × 61 | 195 | 0.0119019 | 0.0120192 | 0.047607 | >0.999999 |
| 21361 | 41 × 521 | 389 | 0.0237427 | 0.0257491 | 0.094971 | >0.999999 |
| 24211 | 11 × 31 × 71 | 499 | 0.0304565 | 0.0309789 | 0.121826 | >0.999999 |
| 28093 | 13 × 2161 | 33 | 0.0020142 | 0.0019223 | 0.008057 | >0.999999 |
| 29089 | 19 × 1531 | 77 | 0.0046997 | 0.0055693 | 0.018799 | >0.999999 |
| 29341 | 13 × 37 × 61 | 2265 | 0.1382446 | 0.1380368 | 0.552979 | >0.999999 |
| 33227 | 149 × 223 | 1310 | 0.0799561 | 0.0824053 | 0.319824 | >0.999999 |
| 34191 | 3^2 × 29 × 131 | 52 | 0.0031738 | 0.0038023 | 0.012695 | >0.999999 |
| 36737 | 17 × 2161 | 33 | 0.0020142 | 0.0023410 | 0.008057 | >0.999999 |
| 38963 | 47 × 829 | 447 | 0.0272827 | 0.0271547 | 0.109131 | >0.999999 |
| 43111 | 19 × 2269 | 58 | 0.0035400 | 0.0037578 | 0.014160 | >0.999999 |
| 48709 | 67 × 727 | 775 | 0.0473022 | 0.0447154 | 0.189209 | >0.999999 |
| 49141 | 157 × 313 | 3140 | 0.1916504 | 0.1857143 | 0.766602 | >0.999999 |
| 51181 | 13 × 31 × 127 | 92 | 0.0056152 | 0.0052755 | 0.022461 | >0.999999 |
| 61777 | 163 × 379 | 398 | 0.0242920 | 0.0236014 | 0.097168 | >0.999999 |
| 69433 | 7^2 × 13 × 109 | 11 | 0.0006714 | 0.0007777 | 0.002686 | >0.999999 |
| 75801 | 3 × 11 × 2297 | 3 | 0.0001831 | 0.0001319 | 0.000732 | >0.999999 |
| 79363 | 19 × 4177 | 33 | 0.0020142 | 0.0020413 | 0.008057 | >0.999999 |
| 80581 | 61 × 1321 | 239 | 0.0145874 | 0.0167535 | 0.058350 | >0.999999 |
| 85609 | 59 × 1451 | 326 | 0.0198975 | 0.0196477 | 0.079590 | >0.999999 |
| 88357 | 149 × 593 | 1509 | 0.0921021 | 0.0929648 | 0.368408 | >0.999999 |
| 97351 | 67 × 1453 | 348 | 0.0212402 | 0.0223729 | 0.084961 | >0.999999 |
| 103201 | 7 × 23 × 641 | 6 | 0.0003662 | 0.0002907 | 0.001465 | >0.999999 |
| 103601 | 211 × 491 | 366 | 0.0223389 | 0.0236486 | 0.089355 | >0.999999 |
| 104653 | 229 × 457 | 3125 | 0.1907349 | 0.1862745 | 0.762939 | >0.999999 |
| 106561 | 7 × 13 × 1171 | 144 | 0.0087891 | 0.0076014 | 0.035156 | >0.999999 |
| 111021 | 3 × 23 × 1609 | 0 | 0.0000000 | 0.0000180 | 0.000000 | 1 |
| 111361 | 193 × 577 | 1722 | 0.1051025 | 0.1103987 | 0.420410 | >0.999999 |
| 112471 | 47 × 2393 | 160 | 0.0097656 | 0.0094070 | 0.039062 | >0.999999 |
| 121463 | 23 × 5281 | 38 | 0.0023193 | 0.0019924 | 0.009277 | >0.999999 |
| 132193 | 163 × 811 | 1593 | 0.0972290 | 0.0992647 | 0.388916 | >0.999999 |
| 132925 | 5^2 × 13 × 409 | 7 | 0.0004272 | 0.0006771 | 0.001709 | >0.999999 |
| 140807 | 139 × 1013 | 144 | 0.0087891 | 0.0075139 | 0.035156 | >0.999999 |
| 145657 | 113 × 1289 | 141 | 0.0086060 | 0.0074010 | 0.034424 | >0.999999 |
| 146611 | 271 × 541 | 4139 | 0.2526245 | 0.2486188 | 1.010498 | 0.221418 |
| 160733 | 67 × 2399 | 29 | 0.0017700 | 0.0015056 | 0.007080 | >0.999999 |
| 171601 | 157 × 1093 | 869 | 0.0530396 | 0.0531818 | 0.212158 | >0.999999 |
| 172369 | 97 × 1777 | 55 | 0.0033569 | 0.0044904 | 0.013428 | >0.999999 |
| 174021 | 3 × 19 × 43 × 71 | 41 | 0.0025024 | 0.0028158 | 0.010010 | >0.999999 |
| 179091 | 3^5 × 11 × 67 | 2 | 0.0001221 | 0.0000558 | 0.000488 | >0.999999 |
| 181579 | 107 × 1697 | 476 | 0.0290527 | 0.0309399 | 0.116211 | >0.999999 |
| 187001 | 41 × 4561 | 32 | 0.0019531 | 0.0029412 | 0.007812 | >0.999999 |
| 188501 | 251 × 751 | 2748 | 0.1677246 | 0.1657825 | 0.670898 | >0.999999 |
| 195313 | 17 × 11489 | 9 | 0.0005493 | 0.0004403 | 0.002197 | >0.999999 |
| 195649 | 97 × 2017 | 271 | 0.0165405 | 0.0157323 | 0.066162 | >0.999999 |
| 196093 | 157 × 1249 | 778 | 0.0474854 | 0.0465394 | 0.189941 | >0.999999 |

The higher-target MR fallback used 16,384 fresh trials per row. Its exact complete-decision frequency raises the enumerated one-base frequency to the printed number of MR rounds.

| n | Factorization | Additional flags | MR rounds | E | Bound | Accepts | Frequency | Exact frequency | Ratio | One-sided p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 79003 | 199 × 397 | `-k 6 -S -B 2` | 3 | 6 | 1/64 | 250 | 0.0152588 | 0.0152752 | 0.976562 | 0.655777 |

The discovery scan accepted 111021 and its fresh holdout recorded zero acceptances. The pilot hit is excluded from the table counts.

For 146611, exactly 36,450 of 146,610 bases pass (true probability 45/181 ≈ 0.2486188). Its empirical fraction was 0.2526245 against a bound of 0.25.

## Anchored frequencies and printed plans

Each row uses `-S --no-trial --no-sqft3`, **T = 262,144**, a fixed scalar chain and no torus anchors (`ta=-`, *d′* = 1). The printed scalar anchor list determines *d* = *D*. *R* and *r* count ring and scalar rounds. *B* = 2048 is the ordinary bound for this range.

On a composite verdict the production CLI omits *E* and parts of the plan. To read the full verbose line for rare decisions, a separate diagnostic build consumed an enumerated accepting ring witness and scalar base 1. It includes the same CLI and decision code. The harness verified each printed plan against the enumerated parameters and checked the same fields in every actual OS-random acceptance. Original OS transcripts and diagnostic transcripts have separate fields in the data. The diagnostic also supplied an MR plan transcript where the holdout had zero hits. [Replay source](replay.c)

| n | k | B | Scalar anchors | R, r | E | Bound | Accepts | Frequency | Ratio | One-sided p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3277 | 6 | 2048 | 2^2.7^1 | 1, 0 | 10 | 1/1024 | 2 | 0.00000763 | 0.007812 | >0.999999 |
| 3277 | 12 | 2048 | 2^2.7^1 | 1, 1 | 15 | 1/32768 | 0 | 0.00000000 | 0.000000 | 1 |
| 3281 | 6 | 2048 | 2^4 | 1, 0 | 10 | 1/1024 | 15 | 0.00005722 | 0.058594 | >0.999999 |
| 14089 | 6 | 2048 | 2^3.3^1 | 1, 0 | 11 | 1/2048 | 0 | 0.00000000 | 0.000000 | 1 |
| 29341 | 8 | 2 | 2^2 | 1, 1 | 12 | 1/4096 | 0 | 0.00000000 | 0.000000 | 1 |
| 49141 | 6 | 2048 | 2^2.13^1 | 1, 0 | 14 | 1/16384 | 0 | 0.00000000 | 0.000000 | 1 |
| 80581 | 6 | 2048 | 2^2.3^1.5^1 | 1, 0 | 14 | 1/16384 | 0 | 0.00000000 | 0.000000 | 1 |
| 88357 | 6 | 2048 | 2^2.37^1 | 1, 0 | 16 | 1/65536 | 0 | 0.00000000 | 0.000000 | 1 |
| 104653 | 6 | 2048 | 2^2.19^1 | 1, 0 | 15 | 1/32768 | 0 | 0.00000000 | 0.000000 | 1 |
| 121463 | 6 | 2048 | 2^1.11^1 | 1, 0 | 13 | 1/8192 | 0 | 0.00000000 | 0.000000 | 1 |
| 172369 | 6 | 2048 | 2^4 | 1, 0 | 13 | 1/8192 | 0 | 0.00000000 | 0.000000 | 1 |
| 195313 | 6 | 2048 | 2^4 | 1, 0 | 13 | 1/8192 | 0 | 0.00000000 | 0.000000 | 1 |
| 196093 | 6 | 2048 | 2^2.13^1 | 1, 0 | 15 | 1/32768 | 0 | 0.00000000 | 0.000000 | 1 |

## Exact anchored decisions

Lemma 2 counts the scalar liars. The Python enumeration visits each local scalar group *Lᵢ*, records each tested power as an exponent of the fixed anchor, and counts Chinese remainder tuples with matching exponents across factors. It verifies the resulting count against the equality in Lemma 2 and divides by *n* − 1.

Lemma 3 gives an upper bound. To obtain an equality for each plan, the enumerator visits every member of each cyclic local Frobenius kernel *Hᵢ*. It tests the norm projections, requires an odd label at 2, matches anchor labels across factors, and requires the product of local Jacobi signs to be −1. These tests count every accepted ring residue. Writing *U* for the number of ring units, the exact ring denominator is *n*² − 1 − *U*/2. The sampler redraws (0,0) and positive-Jacobi units. Every nonzero nonunit stays in the denominator because it terminates the round with a rejection. For each fixed plan the complete probability is `P_ring^R × P_scalar^r` by independence. [Lemmas 2 and 3](../../PROOF.md) · [Python enumeration](exact.py)

| n | k | a, c | Ring probability | Scalar probability per round | Complete probability | Expected accepts | Observed | Central 95% count range |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3277 | 6 | 2, 2 | 1/97683 | 1/117 | 1/97683 | 2.6836 | 2 | 0–6 |
| 3277 | 12 | 2, 2 | 1/97683 | 1/117 | 1/11428911 | 0.022937 | 0 | 0–0 |
| 3281 | 6 | 3, 3 | 3/56839 | 1/205 | 3/56839 | 13.836 | 15 | 7–22 |
| 14089 | 6 | 7, 7 | 1/2089463 | 1/587 | 1/2089463 | 0.12546 | 0 | 0–1 |
| 29341 | 8 | 2, 2 | 18/1203949 | 9/163 | 162/196243687 | 0.2164 | 0 | 0–1 |
| 49141 | 6 | 2, 2 | 1/1298259 | 1/105 | 1/1298259 | 0.20192 | 0 | 0–1 |
| 80581 | 6 | 2, 2 | 1/27103613 | 1/1343 | 1/27103613 | 0.0096719 | 0 | 0–0 |
| 88357 | 6 | 2, 2 | 1/13232463 | 1/597 | 1/13232463 | 0.019811 | 0 | 0–0 |
| 104653 | 6 | 2, 2 | 1/4020591 | 1/153 | 1/4020591 | 0.0652 | 0 | 0–1 |
| 121463 | 6 | 5, -1 | 4/4667527 | 1/5521 | 4/4667527 | 0.22465 | 0 | 0–1 |
| 172369 | 6 | 11, 11 | 1/52639797 | 1/1197 | 1/52639797 | 0.00498 | 0 | 0–0 |
| 195313 | 6 | 5, 5 | 1/598215351 | 1/12207 | 1/598215351 | 0.00043821 | 0 | 0–0 |
| 196093 | 6 | 2, 2 | 1/20574557 | 1/419 | 1/20574557 | 0.012741 | 0 | 0–0 |

The last column is a binomial prediction interval for a fresh count at the exact complete-decision probability. For example, 29341 = 13 × 37 × 61 requires both a ring and a scalar success, giving (18/1203949) × (9/163) = 162/196243687. At this sample size most rows expect fewer than one success. Three additional default-bound `-S -k 6` inputs reached the ring round but had zero eligible tuples in the exact enumeration (97567, 173951, 188191).

## Reproduction

From `speedup/anchor4` on the reviewed Apple arm64 environment (Apple clang 21.0.0, GMP 6.3.0, Python 3.15.2), run the commands below sequentially. The saved `scan.json` fixes the cohort of this report. Rerunning the scan draws fresh discovery coins and can select different MR rows. The prime certificates are reproducible from their saved seeds. OS-random decisions vary on rerun.

```sh
cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 a4.c -L/opt/homebrew/opt/gmp/lib -lgmp -lm -o review/codex-stat/a4
python3 -B review/codex-stat/primes.py
python3 -B review/codex-stat/scan.py
python3 -B review/codex-stat/measure.py
python3 -B review/codex-stat/report.py
```

Reviewed source SHA-256 for `a4.c` was `4c12640c0d5f342ab69f3fd51cc2033e0a105c1286e7c2c91c7e3bd5a58f03fe`. Its included `sqft3_fast.c` was `d978dd0340c40b111fdcde67d27b85cb22db657cff2dfd079a3635f4817a8151`. The production binary and review artifacts live in this directory.
