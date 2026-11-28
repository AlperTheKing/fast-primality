# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 51.3026 | 57.8440 | 51.0124 | 165.8701 | 50.9670 | 57.9648 | 57.9144 | 51.0163 | 51.0710 | 51.3124 | 58.0178 | 50.9250 | 57.8995 | 51.2109 | 51.2948 |
| 8192 | phi4 | 4 | 205.4757 | 232.7695 | 183.3389 | 225.0139 | 183.3463 | 408.1555 | 406.6186 | 188.5324 | 595.3611 | 144.2606 | 58.0487 | 51.1812 | 58.1394 | 51.4137 | 51.3684 |
| 8192 | phi8 | 4 | 153.9781 | 174.5349 | 183.8352 | 224.8702 | 154.6243 | 408.1770 | 406.9551 | 189.1179 | 595.6860 | 144.0160 | 58.0541 | 51.2125 | 58.2148 | 51.4032 | 51.4507 |
| 8192 | s7 | 4 | 359.3102 | 406.2571 | 182.1960 | 224.6059 | 182.0585 | 407.6050 | 406.6289 | 188.6368 | 596.4449 | 144.1460 | 58.0179 | 51.0854 | 58.1608 | 51.4473 | 51.4418 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 204.6639 | 230.9019 | 203.7372 | 662.2886 | 203.4599 | 231.4752 | 230.7930 | 203.7276 | 203.5931 | 204.8774 | 231.2990 | 203.3358 | 231.0334 | 204.4813 | 204.7825 |
| 8192 | phi4 | 4 | 819.6073 | 928.1906 | 731.6479 | 896.9313 | 731.7055 | 1627.7298 | 1622.7659 | 752.5225 | 2376.2843 | 575.2507 | 231.6394 | 204.3500 | 232.1268 | 205.2925 | 205.0795 |
| 8192 | phi8 | 4 | 614.6929 | 696.2741 | 733.6731 | 897.6867 | 616.8174 | 1628.9012 | 1623.9638 | 754.1979 | 2378.0611 | 574.8118 | 231.7485 | 204.2782 | 232.4022 | 205.1349 | 205.2885 |
| 8192 | s7 | 4 | 1433.7340 | 1621.7403 | 726.7629 | 896.7330 | 726.8225 | 1626.6029 | 1622.8562 | 752.3043 | 2379.3609 | 575.3477 | 231.5322 | 203.9942 | 232.2574 | 205.3259 | 205.3712 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 0.8848 | 0.9983 | 0.8808 | 2.8633 | 0.8796 | 1.0008 | 0.9978 | 0.8808 | 0.8802 | 0.8858 | 1.0000 | 0.8791 | 0.9989 | 0.8841 | 0.8854 |
| 8192 | phi4 | 4 | 3.5383 | 4.0071 | 3.1586 | 3.8721 | 3.1588 | 7.0270 | 7.0056 | 3.2487 | 10.2586 | 2.4834 | 1.0000 | 0.8822 | 1.0021 | 0.8863 | 0.8853 |
| 8192 | phi8 | 4 | 2.6524 | 3.0044 | 3.1658 | 3.8735 | 2.6616 | 7.0287 | 7.0074 | 3.2544 | 10.2614 | 2.4803 | 1.0000 | 0.8815 | 1.0028 | 0.8852 | 0.8858 |
| 8192 | s7 | 4 | 6.1924 | 7.0044 | 3.1389 | 3.8730 | 3.1392 | 7.0254 | 7.0092 | 3.2492 | 10.2766 | 2.4850 | 1.0000 | 0.8811 | 1.0031 | 0.8868 | 0.8870 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 8192 | phi4 | -1 | 2 | gmp24 | 179.4885 | 716.4208 | 3.0915 |
| 8192 | phi4 | -1 | 2 | gmp31 | 586.7521 | 2341.8198 | 10.1055 |
| 8192 | phi4 | 1 | 2 | gmp24 | 197.5764 | 788.6242 | 3.4060 |
| 8192 | phi4 | 1 | 2 | gmp31 | 603.9701 | 2410.7487 | 10.4117 |
| 8192 | phi8 | -1 | 2 | gmp24 | 180.2686 | 718.4562 | 3.0977 |
| 8192 | phi8 | -1 | 2 | gmp31 | 586.8705 | 2342.8850 | 10.1015 |
| 8192 | phi8 | 1 | 2 | gmp24 | 197.9672 | 789.9396 | 3.4113 |
| 8192 | phi8 | 1 | 2 | gmp31 | 604.5014 | 2413.2373 | 10.4215 |
| 8192 | s7 | -1 | 2 | gmp24 | 180.0576 | 717.8471 | 3.0993 |
| 8192 | s7 | -1 | 2 | gmp31 | 588.5860 | 2347.5724 | 10.1355 |
| 8192 | s7 | 1 | 2 | gmp24 | 197.2160 | 786.7615 | 3.3993 |
| 8192 | s7 | 1 | 2 | gmp31 | 604.3038 | 2411.1495 | 10.4178 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 8192 | 12 | 0.9973 | 1.1316 | 1.1319 |
