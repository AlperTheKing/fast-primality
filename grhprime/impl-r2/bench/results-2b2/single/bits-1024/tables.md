# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.1590 | 0.1814 | 0.1531 | 0.5852 | 0.1568 | 0.1924 | 0.1776 | 0.1648 | 0.1649 | 0.1786 | 0.1910 | 0.1630 | 0.1756 | 0.1530 | 0.1753 |
| 1024 | phi4 | 6 | 0.6337 | 0.7307 | 0.6980 | 0.7601 | 0.6337 | 1.3493 | 1.2400 | 0.8083 | 2.1656 | 0.5523 | 0.1918 | 0.1625 | 0.1738 | 0.1536 | 0.1752 |
| 1024 | phi8 | 6 | 0.4738 | 0.5450 | 0.7013 | 0.7614 | 0.4751 | 1.3464 | 1.2368 | 0.8161 | 2.1621 | 0.5610 | 0.1907 | 0.1640 | 0.1748 | 0.1527 | 0.1750 |
| 1024 | s7 | 6 | 1.0929 | 1.2338 | 0.6570 | 0.7609 | 0.6585 | 1.3384 | 1.2319 | 0.8194 | 2.1603 | 0.5626 | 0.1903 | 0.1629 | 0.1746 | 0.1523 | 0.1730 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.6377 | 0.7265 | 0.6275 | 2.3409 | 0.6286 | 0.7712 | 0.7117 | 0.6617 | 0.6611 | 0.7159 | 0.7662 | 0.6528 | 0.7045 | 0.6141 | 0.7028 |
| 1024 | phi4 | 6 | 2.5338 | 2.9263 | 2.7927 | 3.0369 | 2.5344 | 5.3952 | 4.9628 | 3.2810 | 8.6651 | 2.2437 | 0.7688 | 0.6517 | 0.7074 | 0.6164 | 0.7042 |
| 1024 | phi8 | 6 | 1.8946 | 2.1854 | 2.8103 | 3.0412 | 1.8991 | 5.3808 | 4.9409 | 3.2718 | 8.6427 | 2.2483 | 0.7647 | 0.6573 | 0.7031 | 0.6121 | 0.7040 |
| 1024 | s7 | 6 | 4.3748 | 4.9432 | 2.6301 | 3.0400 | 2.6300 | 5.3732 | 4.9320 | 3.2759 | 8.6299 | 2.2540 | 0.7629 | 0.6539 | 0.7029 | 0.6106 | 0.7033 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.8324 | 0.9482 | 0.8189 | 3.0553 | 0.8204 | 1.0066 | 0.9289 | 0.8636 | 0.8629 | 0.9344 | 1.0000 | 0.8520 | 0.9194 | 0.8016 | 0.9173 |
| 1024 | phi4 | 6 | 3.2958 | 3.8064 | 3.6326 | 3.9503 | 3.2967 | 7.0179 | 6.4554 | 4.2678 | 11.2713 | 2.9186 | 1.0000 | 0.8477 | 0.9202 | 0.8018 | 0.9160 |
| 1024 | phi8 | 6 | 2.4776 | 2.8580 | 3.6753 | 3.9772 | 2.4836 | 7.0369 | 6.4616 | 4.2787 | 11.3028 | 2.9402 | 1.0000 | 0.8596 | 0.9195 | 0.8005 | 0.9207 |
| 1024 | s7 | 6 | 5.7348 | 6.4799 | 3.4477 | 3.9851 | 3.4475 | 7.0435 | 6.4652 | 4.2942 | 11.3127 | 2.9547 | 1.0000 | 0.8572 | 0.9214 | 0.8005 | 0.9219 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 1024 | phi4 | -1 | 3 | gmp24 | 0.7641 | 3.1141 | 4.0503 |
| 1024 | phi4 | -1 | 3 | gmp31 | 2.1201 | 8.4928 | 11.0461 |
| 1024 | phi4 | 1 | 3 | gmp24 | 0.8525 | 3.4479 | 4.4854 |
| 1024 | phi4 | 1 | 3 | gmp31 | 2.2112 | 8.8374 | 11.4965 |
| 1024 | phi8 | -1 | 3 | gmp24 | 0.7745 | 3.1094 | 4.0479 |
| 1024 | phi8 | -1 | 3 | gmp31 | 2.1237 | 8.4997 | 11.0652 |
| 1024 | phi8 | 1 | 3 | gmp24 | 0.8578 | 3.4342 | 4.5117 |
| 1024 | phi8 | 1 | 3 | gmp31 | 2.2005 | 8.7858 | 11.5425 |
| 1024 | s7 | -1 | 3 | gmp24 | 0.7786 | 3.1134 | 4.0827 |
| 1024 | s7 | -1 | 3 | gmp31 | 2.1195 | 8.4707 | 11.1080 |
| 1024 | s7 | 1 | 3 | gmp24 | 0.8602 | 3.4383 | 4.5056 |
| 1024 | s7 | 1 | 3 | gmp31 | 2.2011 | 8.7890 | 11.5171 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 1024 | 18 | 1.0865 | 1.1491 | 1.1422 |
