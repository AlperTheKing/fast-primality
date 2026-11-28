# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 7.9670 | 9.0375 | 7.9139 | 25.9134 | 7.8857 | 9.0066 | 9.0320 | 7.8836 | 7.8822 | 8.0059 | 9.0062 | 7.8511 | 9.0231 | 7.9483 | 7.9674 |
| 4096 | phi4 | 6 | 31.8462 | 36.3070 | 28.6010 | 34.8461 | 28.6712 | 63.2729 | 63.3849 | 30.9065 | 94.1811 | 23.5400 | 9.0212 | 7.8604 | 9.0300 | 7.9539 | 7.9824 |
| 4096 | phi8 | 6 | 23.8964 | 27.2589 | 28.7104 | 34.8611 | 23.8857 | 63.3334 | 63.3084 | 30.8324 | 94.3947 | 23.5861 | 9.0309 | 7.8851 | 9.0484 | 7.9564 | 7.9845 |
| 4096 | s7 | 6 | 55.6416 | 63.1671 | 28.1994 | 34.8171 | 28.3664 | 63.1568 | 63.2276 | 30.7709 | 94.0973 | 23.5647 | 9.0273 | 7.8642 | 9.0250 | 7.9553 | 7.9764 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 31.7808 | 36.0557 | 31.4452 | 102.7822 | 31.3946 | 35.9077 | 36.0017 | 31.4618 | 31.4404 | 31.9818 | 35.9562 | 31.3520 | 35.9698 | 31.7285 | 31.8369 |
| 4096 | phi4 | 6 | 126.9186 | 144.6558 | 113.6360 | 138.7064 | 113.5406 | 252.0841 | 252.4206 | 123.3201 | 375.4494 | 93.8844 | 36.0083 | 31.3559 | 36.0509 | 31.7202 | 31.8429 |
| 4096 | phi8 | 6 | 95.3644 | 108.4779 | 114.3390 | 138.9406 | 95.2994 | 252.2774 | 252.6004 | 122.9457 | 375.6288 | 94.1028 | 36.0376 | 31.4368 | 36.0685 | 31.7733 | 31.8753 |
| 4096 | s7 | 6 | 221.9721 | 252.1965 | 112.3013 | 138.8296 | 112.3284 | 252.0059 | 252.0987 | 122.6587 | 374.7014 | 94.0498 | 36.0324 | 31.3850 | 36.0129 | 31.7141 | 31.8217 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 0.8839 | 1.0028 | 0.8745 | 2.8585 | 0.8731 | 0.9987 | 1.0013 | 0.8750 | 0.8744 | 0.8895 | 1.0000 | 0.8720 | 1.0004 | 0.8824 | 0.8854 |
| 4096 | phi4 | 6 | 3.5247 | 4.0173 | 3.1558 | 3.8521 | 3.1532 | 7.0007 | 7.0101 | 3.4248 | 10.4268 | 2.6073 | 1.0000 | 0.8708 | 1.0012 | 0.8809 | 0.8843 |
| 4096 | phi8 | 6 | 2.6462 | 3.0101 | 3.1728 | 3.8554 | 2.6444 | 7.0004 | 7.0094 | 3.4116 | 10.4233 | 2.6112 | 1.0000 | 0.8723 | 1.0009 | 0.8817 | 0.8845 |
| 4096 | s7 | 6 | 6.1604 | 6.9992 | 3.1167 | 3.8529 | 3.1174 | 6.9939 | 6.9964 | 3.4041 | 10.3990 | 2.6101 | 1.0000 | 0.8710 | 0.9995 | 0.8802 | 0.8831 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 4096 | phi4 | -1 | 3 | gmp24 | 29.3876 | 117.1748 | 3.2492 |
| 4096 | phi4 | -1 | 3 | gmp31 | 92.7857 | 369.8939 | 10.2571 |
| 4096 | phi4 | 1 | 3 | gmp24 | 32.4255 | 129.4653 | 3.6008 |
| 4096 | phi4 | 1 | 3 | gmp31 | 95.5765 | 381.0048 | 10.5969 |
| 4096 | phi8 | -1 | 3 | gmp24 | 29.4759 | 117.5681 | 3.2659 |
| 4096 | phi8 | -1 | 3 | gmp31 | 92.9101 | 369.7987 | 10.2725 |
| 4096 | phi8 | 1 | 3 | gmp24 | 32.1889 | 128.3233 | 3.5570 |
| 4096 | phi8 | 1 | 3 | gmp31 | 95.8792 | 381.4589 | 10.5737 |
| 4096 | s7 | -1 | 3 | gmp24 | 29.2759 | 116.7119 | 3.2421 |
| 4096 | s7 | -1 | 3 | gmp31 | 92.5748 | 368.5553 | 10.2381 |
| 4096 | s7 | 1 | 3 | gmp24 | 32.2659 | 128.6056 | 3.5658 |
| 4096 | s7 | 1 | 3 | gmp31 | 95.6197 | 380.8476 | 10.5596 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 4096 | 18 | 0.9995 | 1.1358 | 1.1375 |
