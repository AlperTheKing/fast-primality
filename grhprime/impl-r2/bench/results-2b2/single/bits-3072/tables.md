# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 3.7458 | 4.2803 | 3.7087 | 12.2276 | 3.7233 | 4.5854 | 4.2720 | 4.0153 | 4.0207 | 4.0997 | 4.5998 | 3.9827 | 4.2817 | 3.7365 | 3.8412 |
| 3072 | phi4 | 2 | 15.0581 | 17.3200 | 13.5041 | 16.5688 | 13.5013 | 32.2947 | 30.1242 | 14.8876 | 47.2382 | 11.0434 | 4.6153 | 4.0103 | 4.3116 | 3.7489 | 3.8523 |
| 3072 | phi8 | 2 | 11.2696 | 12.9588 | 13.5713 | 16.5702 | 11.3092 | 32.2270 | 30.1590 | 14.8448 | 47.1631 | 11.0501 | 4.6003 | 4.0024 | 4.3104 | 3.7429 | 3.8690 |
| 3072 | s7 | 2 | 26.2857 | 30.1384 | 13.2708 | 16.5824 | 13.2962 | 32.2430 | 30.1413 | 14.8724 | 47.2324 | 11.0586 | 4.6147 | 4.0113 | 4.3146 | 3.7380 | 3.8584 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 14.9649 | 17.0926 | 14.8220 | 48.8032 | 14.8737 | 18.2941 | 17.0734 | 16.0605 | 16.0495 | 16.3848 | 18.3592 | 16.0115 | 17.1110 | 14.9170 | 15.3345 |
| 3072 | phi4 | 2 | 60.1085 | 69.1437 | 53.9417 | 66.1622 | 53.9335 | 128.9759 | 120.2436 | 59.4716 | 188.6029 | 44.1118 | 18.4282 | 16.0190 | 17.2279 | 14.9761 | 15.4320 |
| 3072 | phi8 | 2 | 45.0086 | 51.7507 | 54.2072 | 66.1882 | 45.1721 | 128.6236 | 120.3913 | 59.2720 | 188.1666 | 44.1442 | 18.3851 | 15.9896 | 17.2263 | 14.9529 | 15.4452 |
| 3072 | s7 | 2 | 104.9921 | 120.3391 | 53.0107 | 66.2131 | 53.0763 | 128.7416 | 120.3137 | 59.3973 | 188.4473 | 44.1703 | 18.4113 | 16.0212 | 17.2364 | 14.9321 | 15.4177 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 0.8151 | 0.9310 | 0.8073 | 2.6582 | 0.8101 | 0.9965 | 0.9300 | 0.8748 | 0.8742 | 0.8925 | 1.0000 | 0.8721 | 0.9320 | 0.8125 | 0.8352 |
| 3072 | phi4 | 2 | 3.2618 | 3.7521 | 2.9271 | 3.5903 | 2.9267 | 6.9988 | 6.5250 | 3.2272 | 10.2344 | 2.3937 | 1.0000 | 0.8693 | 0.9349 | 0.8127 | 0.8374 |
| 3072 | phi8 | 2 | 2.4481 | 2.8148 | 2.9484 | 3.6001 | 2.4570 | 6.9961 | 6.5483 | 3.2239 | 10.2347 | 2.4011 | 1.0000 | 0.8697 | 0.9370 | 0.8133 | 0.8401 |
| 3072 | s7 | 2 | 5.7026 | 6.5361 | 2.8792 | 3.5963 | 2.8828 | 6.9925 | 6.5348 | 3.2261 | 10.2354 | 2.3991 | 1.0000 | 0.8702 | 0.9362 | 0.8110 | 0.8374 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 3072 | phi4 | -1 | 1 | gmp24 | 14.1510 | 56.5356 | 3.0578 |
| 3072 | phi4 | -1 | 1 | gmp31 | 46.5517 | 185.8859 | 10.0539 |
| 3072 | phi4 | 1 | 1 | gmp24 | 15.6242 | 62.4077 | 3.3977 |
| 3072 | phi4 | 1 | 1 | gmp31 | 47.9248 | 191.3199 | 10.4162 |
| 3072 | phi8 | -1 | 1 | gmp24 | 14.1340 | 56.4319 | 3.0686 |
| 3072 | phi8 | -1 | 1 | gmp31 | 46.4054 | 185.2772 | 10.0750 |
| 3072 | phi8 | 1 | 1 | gmp24 | 15.5556 | 62.1121 | 3.3793 |
| 3072 | phi8 | 1 | 1 | gmp31 | 47.9207 | 191.0560 | 10.3945 |
| 3072 | s7 | -1 | 1 | gmp24 | 14.1227 | 56.4047 | 3.0651 |
| 3072 | s7 | -1 | 1 | gmp31 | 46.4233 | 185.2811 | 10.0685 |
| 3072 | s7 | 1 | 1 | gmp24 | 15.6221 | 62.3899 | 3.3870 |
| 3072 | s7 | 1 | 1 | gmp31 | 48.0414 | 191.6135 | 10.4022 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 3072 | 6 | 1.0684 | 1.1522 | 1.1481 |
