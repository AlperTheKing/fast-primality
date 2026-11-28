# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 1.1197 | 1.2878 | 1.1062 | 3.7662 | 1.1073 | 1.2714 | 1.2752 | 1.0871 | 1.0848 | 1.1539 | 1.2715 | 1.0773 | 1.2763 | 1.1090 | 1.1199 |
| 2048 | phi4 | 6 | 4.4965 | 5.1847 | 4.4038 | 5.0741 | 4.3979 | 8.9856 | 8.9877 | 4.8940 | 13.8980 | 3.6216 | 1.2785 | 1.0800 | 1.2793 | 1.1168 | 1.1251 |
| 2048 | phi8 | 6 | 3.3642 | 3.8841 | 4.4379 | 5.0716 | 3.3617 | 8.9934 | 8.9903 | 4.8778 | 13.8825 | 3.6316 | 1.2782 | 1.0808 | 1.2767 | 1.1100 | 1.1169 |
| 2048 | s7 | 6 | 7.8410 | 9.0022 | 4.3051 | 5.0697 | 4.3088 | 8.9849 | 8.9919 | 4.8925 | 13.8943 | 3.6351 | 1.2781 | 1.0822 | 1.2810 | 1.1150 | 1.1222 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 4.4706 | 5.1485 | 4.4170 | 15.0458 | 4.4271 | 5.1055 | 5.1140 | 4.3458 | 4.3391 | 4.6132 | 5.0849 | 4.3191 | 5.1056 | 4.4512 | 4.4750 |
| 2048 | phi4 | 6 | 17.9237 | 20.7129 | 17.5904 | 20.2506 | 17.5699 | 35.8850 | 35.9304 | 19.5489 | 55.5067 | 14.5159 | 5.1108 | 4.3286 | 5.1134 | 4.4650 | 4.4960 |
| 2048 | phi8 | 6 | 13.4512 | 15.5445 | 17.7181 | 20.2481 | 13.4295 | 35.8981 | 35.8902 | 19.5078 | 55.4207 | 14.5354 | 5.1075 | 4.3212 | 5.1179 | 4.4588 | 4.4743 |
| 2048 | s7 | 6 | 31.2883 | 35.9324 | 17.2258 | 20.2477 | 17.2072 | 35.8745 | 35.9096 | 19.5441 | 55.4515 | 14.5168 | 5.1095 | 4.3271 | 5.1177 | 4.4526 | 4.4884 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 0.8792 | 1.0125 | 0.8686 | 2.9589 | 0.8706 | 1.0041 | 1.0057 | 0.8547 | 0.8533 | 0.9072 | 1.0000 | 0.8494 | 1.0041 | 0.8754 | 0.8801 |
| 2048 | phi4 | 6 | 3.5070 | 4.0528 | 3.4418 | 3.9623 | 3.4378 | 7.0214 | 7.0303 | 3.8250 | 10.8606 | 2.8402 | 1.0000 | 0.8469 | 1.0005 | 0.8736 | 0.8797 |
| 2048 | phi8 | 6 | 2.6336 | 3.0435 | 3.4690 | 3.9644 | 2.6294 | 7.0285 | 7.0270 | 3.8194 | 10.8509 | 2.8459 | 1.0000 | 0.8460 | 1.0020 | 0.8730 | 0.8760 |
| 2048 | s7 | 6 | 6.1236 | 7.0325 | 3.3714 | 3.9628 | 3.3677 | 7.0212 | 7.0281 | 3.8251 | 10.8527 | 2.8412 | 1.0000 | 0.8469 | 1.0016 | 0.8714 | 0.8784 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 2048 | phi4 | -1 | 3 | gmp24 | 4.6464 | 18.5596 | 3.6316 |
| 2048 | phi4 | -1 | 3 | gmp31 | 13.6408 | 54.4666 | 10.6576 |
| 2048 | phi4 | 1 | 3 | gmp24 | 5.1415 | 20.5383 | 4.0184 |
| 2048 | phi4 | 1 | 3 | gmp31 | 14.1553 | 56.5468 | 11.0636 |
| 2048 | phi8 | -1 | 3 | gmp24 | 4.6344 | 18.5689 | 3.6256 |
| 2048 | phi8 | -1 | 3 | gmp31 | 13.6466 | 54.5177 | 10.6446 |
| 2048 | phi8 | 1 | 3 | gmp24 | 5.1212 | 20.4466 | 4.0144 |
| 2048 | phi8 | 1 | 3 | gmp31 | 14.1185 | 56.3238 | 11.0583 |
| 2048 | s7 | -1 | 3 | gmp24 | 4.6500 | 18.5728 | 3.6337 |
| 2048 | s7 | -1 | 3 | gmp31 | 13.6438 | 54.4594 | 10.6547 |
| 2048 | s7 | 1 | 3 | gmp24 | 5.1350 | 20.5154 | 4.0166 |
| 2048 | s7 | 1 | 3 | gmp31 | 14.1447 | 56.4436 | 11.0509 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 2048 | 18 | 0.9986 | 1.1475 | 1.1520 |
