# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 0.4690 | 0.5265 | 0.4937 | 1.5665 | 0.4944 | 0.5664 | 0.5229 | 0.4883 | 0.4882 | 0.5202 | 0.5632 | 0.4845 | 0.5208 | 0.4621 | 0.5098 |
| 1536 | phi4 | 2 | 1.8681 | 2.0813 | 1.8555 | 2.0649 | 1.8478 | 3.8852 | 3.5829 | 2.3237 | 6.1969 | 1.6903 | 0.5510 | 0.4835 | 0.5103 | 0.4622 | 0.5072 |
| 1536 | phi8 | 2 | 1.4246 | 1.6214 | 1.9083 | 2.1073 | 1.4263 | 4.0215 | 3.7169 | 2.3473 | 6.3658 | 1.6931 | 0.5724 | 0.4885 | 0.5291 | 0.4696 | 0.5255 |
| 1536 | s7 | 2 | 3.2720 | 3.6692 | 1.8340 | 2.0923 | 1.8261 | 3.9550 | 3.6581 | 2.3326 | 6.2981 | 1.6901 | 0.5648 | 0.4824 | 0.6822 | 0.4635 | 0.5114 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 1.8761 | 2.1059 | 1.9739 | 6.2619 | 1.9758 | 2.2656 | 2.0920 | 1.9529 | 1.9531 | 2.0792 | 2.2537 | 1.9389 | 2.0844 | 1.8512 | 2.0415 |
| 1536 | phi4 | 2 | 7.4679 | 8.3063 | 7.4048 | 8.2511 | 7.3787 | 15.5257 | 14.3150 | 9.2815 | 24.7879 | 6.7569 | 2.2088 | 1.9319 | 2.0422 | 1.8494 | 2.0291 |
| 1536 | phi8 | 2 | 5.6935 | 6.4782 | 7.6451 | 8.4199 | 5.7018 | 16.0727 | 14.8475 | 9.3824 | 25.4327 | 6.7681 | 2.2896 | 1.9542 | 2.1171 | 1.8787 | 2.1012 |
| 1536 | s7 | 2 | 13.0703 | 14.6490 | 7.3312 | 8.3525 | 7.2930 | 15.8066 | 14.6144 | 9.3233 | 25.1591 | 6.7559 | 2.2519 | 1.9370 | 2.7310 | 1.8546 | 2.0456 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 0.8325 | 0.9344 | 0.8758 | 2.7784 | 0.8767 | 1.0053 | 0.9283 | 0.8665 | 0.8666 | 0.9226 | 1.0000 | 0.8603 | 0.9249 | 0.8214 | 0.9059 |
| 1536 | phi4 | 2 | 3.3810 | 3.7605 | 3.3524 | 3.7355 | 3.3406 | 7.0290 | 6.4809 | 4.2021 | 11.2223 | 3.0591 | 1.0000 | 0.8747 | 0.9246 | 0.8373 | 0.9187 |
| 1536 | phi8 | 2 | 2.4866 | 2.8294 | 3.3391 | 3.6774 | 2.4903 | 7.0198 | 6.4847 | 4.0978 | 11.1079 | 2.9560 | 1.0000 | 0.8535 | 0.9246 | 0.8205 | 0.9177 |
| 1536 | s7 | 2 | 5.8041 | 6.5052 | 3.2555 | 3.7091 | 3.2386 | 7.0192 | 6.4898 | 4.1402 | 11.1724 | 3.0001 | 1.0000 | 0.8602 | 1.2127 | 0.8236 | 0.9084 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 1536 | phi4 | -1 | 1 | gmp24 | 2.2085 | 8.8154 | 3.9892 |
| 1536 | phi4 | -1 | 1 | gmp31 | 6.0614 | 24.3017 | 10.9971 |
| 1536 | phi4 | 1 | 1 | gmp24 | 2.4389 | 9.7476 | 4.4151 |
| 1536 | phi4 | 1 | 1 | gmp31 | 6.3323 | 25.2740 | 11.4477 |
| 1536 | phi8 | -1 | 1 | gmp24 | 2.2233 | 8.8864 | 3.8933 |
| 1536 | phi8 | -1 | 1 | gmp31 | 6.2316 | 24.8895 | 10.9045 |
| 1536 | phi8 | 1 | 1 | gmp24 | 2.4714 | 9.8783 | 4.3010 |
| 1536 | phi8 | 1 | 1 | gmp31 | 6.4999 | 25.9759 | 11.3100 |
| 1536 | s7 | -1 | 1 | gmp24 | 2.2071 | 8.8220 | 3.9189 |
| 1536 | s7 | -1 | 1 | gmp31 | 6.1696 | 24.6356 | 10.9437 |
| 1536 | s7 | 1 | 1 | gmp24 | 2.4580 | 9.8245 | 4.3612 |
| 1536 | s7 | 1 | 1 | gmp31 | 6.4265 | 25.6827 | 11.4008 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 1536 | 6 | 0.9797 | 1.2342 | 1.1221 |
