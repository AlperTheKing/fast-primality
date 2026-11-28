# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.0283 | 0.0299 | 0.0248 | 0.1027 | 0.0248 | 0.0338 | 0.0269 | 0.0297 | 0.0297 | 0.0328 | 0.0327 | 0.0289 | 0.0254 | 0.0229 | 0.0340 |
| 512 | phi4 | 2 | 0.1081 | 0.1177 | 0.1162 | 0.1294 | 0.1073 | 0.2396 | 0.1850 | 0.1614 | 0.3956 | 0.0923 | 0.0333 | 0.0286 | 0.0259 | 0.0235 | 0.0345 |
| 512 | phi8 | 2 | 0.0795 | 0.0886 | 0.1181 | 0.1316 | 0.0798 | 0.2379 | 0.1841 | 0.1602 | 0.3916 | 0.0949 | 0.0328 | 0.0289 | 0.0256 | 0.0232 | 0.0345 |
| 512 | s7 | 2 | 0.1794 | 0.1811 | 0.1069 | 0.1282 | 0.1070 | 0.2328 | 0.1786 | 0.1599 | 0.3868 | 0.0949 | 0.0323 | 0.0288 | 0.0249 | 0.0229 | 0.0343 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.1150 | 0.1219 | 0.1013 | 0.4129 | 0.1012 | 0.1371 | 0.1097 | 0.1212 | 0.1211 | 0.1331 | 0.1330 | 0.1178 | 0.1038 | 0.0935 | 0.1383 |
| 512 | phi4 | 2 | 0.4290 | 0.4724 | 0.4665 | 0.5189 | 0.4309 | 0.9598 | 0.7415 | 0.6471 | 1.5804 | 0.3708 | 0.1351 | 0.1167 | 0.1056 | 0.0962 | 0.1398 |
| 512 | phi8 | 2 | 0.3197 | 0.3561 | 0.4741 | 0.5242 | 0.3211 | 0.9529 | 0.7379 | 0.6426 | 1.5667 | 0.3814 | 0.1330 | 0.1177 | 0.1041 | 0.0949 | 0.1400 |
| 512 | s7 | 2 | 0.7173 | 0.7259 | 0.4289 | 0.5145 | 0.4298 | 0.9302 | 0.7158 | 0.6410 | 1.5476 | 0.3816 | 0.1311 | 0.1172 | 0.1015 | 0.0940 | 0.1391 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.8649 | 0.9169 | 0.7622 | 3.1056 | 0.7612 | 1.0308 | 0.8250 | 0.9117 | 0.9106 | 1.0008 | 1.0000 | 0.8860 | 0.7805 | 0.7029 | 1.0398 |
| 512 | phi4 | 2 | 3.1750 | 3.4956 | 3.4523 | 3.8401 | 3.1891 | 7.1030 | 5.4873 | 4.7885 | 11.6950 | 2.7438 | 1.0000 | 0.8636 | 0.7814 | 0.7117 | 1.0346 |
| 512 | phi8 | 2 | 2.4031 | 2.6768 | 3.5634 | 3.9402 | 2.4137 | 7.1624 | 5.5464 | 4.8303 | 11.7767 | 2.8670 | 1.0000 | 0.8846 | 0.7824 | 0.7133 | 1.0526 |
| 512 | s7 | 2 | 5.4713 | 5.5369 | 3.2717 | 3.9247 | 3.2785 | 7.0952 | 5.4598 | 4.8893 | 11.8046 | 2.9103 | 1.0000 | 0.8939 | 0.7742 | 0.7169 | 1.0607 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 512 | phi4 | -1 | 1 | gmp24 | 0.1497 | 0.6004 | 4.4423 |
| 512 | phi4 | -1 | 1 | gmp31 | 0.3849 | 1.5402 | 11.3968 |
| 512 | phi4 | 1 | 1 | gmp24 | 0.1731 | 0.6938 | 5.1348 |
| 512 | phi4 | 1 | 1 | gmp31 | 0.4063 | 1.6205 | 11.9932 |
| 512 | phi8 | -1 | 1 | gmp24 | 0.1500 | 0.6018 | 4.5270 |
| 512 | phi8 | -1 | 1 | gmp31 | 0.3816 | 1.5270 | 11.4877 |
| 512 | phi8 | 1 | 1 | gmp24 | 0.1704 | 0.6835 | 5.1331 |
| 512 | phi8 | 1 | 1 | gmp31 | 0.4015 | 1.6064 | 12.0652 |
| 512 | s7 | -1 | 1 | gmp24 | 0.1468 | 0.5890 | 4.5883 |
| 512 | s7 | -1 | 1 | gmp31 | 0.3680 | 1.4725 | 11.4720 |
| 512 | s7 | 1 | 1 | gmp24 | 0.1729 | 0.6931 | 5.1780 |
| 512 | s7 | 1 | 1 | gmp31 | 0.4056 | 1.6228 | 12.1235 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 512 | 6 | 1.2831 | 1.0916 | 1.0603 |
