# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 299.1895 | 337.1881 | 296.7912 | 961.1844 | 297.8249 | 335.2722 | 336.6001 | 301.1124 | 297.9684 | 300.4724 | 335.0175 | 299.0193 | 334.5002 | 298.1171 | 300.1224 |
| 16384 | phi4 | 2 | 1195.9007 | 1351.4333 | 1051.4784 | 1304.5728 | 1053.2526 | 2347.4804 | 2358.7838 | 1131.8986 | 3489.6532 | 849.3116 | 335.3734 | 297.1257 | 333.7368 | 298.4661 | 298.5551 |
| 16384 | phi8 | 2 | 899.0899 | 1013.0654 | 1056.5561 | 1297.8959 | 897.6933 | 2349.9990 | 2364.1209 | 1135.1338 | 3497.3831 | 847.8789 | 335.7954 | 298.5000 | 335.0611 | 298.6357 | 299.7244 |
| 16384 | s7 | 2 | 2092.6561 | 2359.4016 | 1043.5408 | 1296.6439 | 1048.3183 | 2348.8968 | 2360.3136 | 1135.5425 | 3491.9401 | 850.0131 | 335.3548 | 297.8655 | 333.6352 | 298.4182 | 298.9444 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 1192.6863 | 1333.9447 | 1183.8428 | 3831.5226 | 1186.8434 | 1334.1490 | 1334.9107 | 1187.8183 | 1188.3582 | 1192.9134 | 1336.6436 | 1188.9490 | 1331.0040 | 1189.8192 | 1192.3455 |
| 16384 | phi4 | 2 | 4764.1029 | 5343.9456 | 4187.3225 | 5169.4909 | 4179.6986 | 9353.3235 | 9337.8815 | 4475.5958 | 13834.0586 | 3379.0036 | 1334.0164 | 1186.1727 | 1331.0440 | 1190.5628 | 1191.8767 |
| 16384 | phi8 | 2 | 3576.5489 | 4015.8863 | 4204.6514 | 5167.8682 | 3582.6754 | 9359.5156 | 9346.1710 | 4503.2480 | 13873.4144 | 3371.6229 | 1336.3796 | 1190.5019 | 1334.4988 | 1190.5286 | 1192.8784 |
| 16384 | s7 | 2 | 8339.4898 | 9339.0295 | 4159.3084 | 5166.9561 | 4162.4535 | 9351.9659 | 9346.5116 | 4501.6140 | 13859.0091 | 3372.5118 | 1336.5201 | 1186.6037 | 1331.6016 | 1190.8361 | 1191.8985 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 0.8923 | 0.9980 | 0.8857 | 2.8665 | 0.8879 | 0.9981 | 0.9987 | 0.8887 | 0.8891 | 0.8925 | 1.0000 | 0.8895 | 0.9958 | 0.8902 | 0.8920 |
| 16384 | phi4 | 2 | 3.5712 | 4.0059 | 3.1389 | 3.8751 | 3.1332 | 7.0114 | 6.9998 | 3.3550 | 10.3702 | 2.5330 | 1.0000 | 0.8892 | 0.9978 | 0.8925 | 0.8934 |
| 16384 | phi8 | 2 | 2.6763 | 3.0050 | 3.1463 | 3.8671 | 2.6809 | 7.0036 | 6.9936 | 3.3697 | 10.3813 | 2.5230 | 1.0000 | 0.8908 | 0.9986 | 0.8909 | 0.8926 |
| 16384 | s7 | 2 | 6.2397 | 6.9876 | 3.1120 | 3.8660 | 3.1144 | 6.9973 | 6.9932 | 3.3682 | 10.3695 | 2.5234 | 1.0000 | 0.8878 | 0.9963 | 0.8910 | 0.8918 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 16384 | phi4 | -1 | 1 | gmp24 | 1080.0213 | 4259.7607 | 3.1983 |
| 16384 | phi4 | -1 | 1 | gmp31 | 3427.1903 | 13611.2404 | 10.2196 |
| 16384 | phi4 | 1 | 1 | gmp24 | 1183.7760 | 4691.4309 | 3.5111 |
| 16384 | phi4 | 1 | 1 | gmp31 | 3552.1162 | 14056.8768 | 10.5204 |
| 16384 | phi8 | -1 | 1 | gmp24 | 1089.9115 | 4299.8344 | 3.2252 |
| 16384 | phi8 | -1 | 1 | gmp31 | 3436.9111 | 13655.9215 | 10.2430 |
| 16384 | phi8 | 1 | 1 | gmp24 | 1180.3562 | 4706.6616 | 3.5136 |
| 16384 | phi8 | 1 | 1 | gmp31 | 3557.8552 | 14090.9072 | 10.5190 |
| 16384 | s7 | -1 | 1 | gmp24 | 1088.1947 | 4292.7205 | 3.2185 |
| 16384 | s7 | -1 | 1 | gmp31 | 3432.0578 | 13632.5397 | 10.2211 |
| 16384 | s7 | 1 | 1 | gmp24 | 1182.8903 | 4710.5075 | 3.5172 |
| 16384 | s7 | 1 | 1 | gmp31 | 3551.8223 | 14085.4784 | 10.5173 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 16384 | 6 | 1.0024 | 1.1190 | 1.1210 |
