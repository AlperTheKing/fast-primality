# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 304.8884 | 343.6971 | — | 343.9360 | 344.0914 | 307.2835 | 307.1290 | 306.7551 | 348.1452 | 304.2871 | 345.6619 | 307.9310 | 308.8609 |
| 16384 | phi4 | 2 | 1236.1643 | 1392.3195 | — | 2428.8328 | 2432.8641 | 1160.6272 | 3566.6657 | 871.0986 | 347.4481 | 305.1375 | 346.0942 | 302.8833 | 307.0331 |
| 16384 | phi8 | 2 | 927.2303 | 1042.3695 | — | 2406.3445 | 2422.9923 | 1162.4134 | 3567.5073 | 878.4724 | 348.7219 | 309.9682 | 346.9880 | 307.5409 | 308.8661 |
| 16384 | s7 | 2 | 2151.8695 | 2428.5143 | — | 2402.4666 | 2427.1739 | 1162.1947 | 3574.1664 | 869.3176 | 345.9904 | 307.3380 | 346.4370 | 303.7900 | 307.9534 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 1194.3254 | 1335.2271 | — | 1334.5524 | 1335.7507 | 1188.8234 | 1187.4406 | 1191.7209 | 1336.5162 | 1185.4268 | 1335.5254 | 1191.8941 | 1194.6364 |
| 16384 | phi4 | 2 | 4775.1717 | 5348.1003 | — | 9344.3525 | 9354.2798 | 4486.9539 | 13854.5769 | 3367.8900 | 1336.3919 | 1184.7427 | 1337.2392 | 1192.5053 | 1194.3046 |
| 16384 | phi8 | 2 | 3584.7319 | 4015.7163 | — | 9358.7380 | 9362.0562 | 4513.2799 | 13877.6017 | 3367.8349 | 1335.9088 | 1187.0301 | 1337.3989 | 1193.5184 | 1194.0008 |
| 16384 | s7 | 2 | 8354.5516 | 9347.5172 | — | 9347.2910 | 9348.3427 | 4510.1433 | 13881.0101 | 3370.7029 | 1337.0410 | 1185.1719 | 1335.4779 | 1191.8399 | 1192.1334 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16384 | composite | 2 | 0.8936 | 0.9990 | — | 0.9985 | 0.9994 | 0.8895 | 0.8885 | 0.8917 | 1.0000 | 0.8870 | 0.9993 | 0.8918 | 0.8938 |
| 16384 | phi4 | 2 | 3.5732 | 4.0019 | — | 6.9922 | 6.9997 | 3.3575 | 10.3672 | 2.5201 | 1.0000 | 0.8865 | 1.0006 | 0.8923 | 0.8937 |
| 16384 | phi8 | 2 | 2.6834 | 3.0060 | — | 7.0055 | 7.0080 | 3.3784 | 10.3881 | 2.5210 | 1.0000 | 0.8886 | 1.0011 | 0.8934 | 0.8938 |
| 16384 | s7 | 2 | 6.2485 | 6.9912 | — | 6.9910 | 6.9918 | 3.3732 | 10.3819 | 2.5210 | 1.0000 | 0.8864 | 0.9988 | 0.8914 | 0.8916 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 16384 | phi4 | -1 | 1 | gmp24 | 1108.8247 | 4264.7622 | 3.1935 |
| 16384 | phi4 | -1 | 1 | gmp31 | 3514.7676 | 13630.2060 | 10.2066 |
| 16384 | phi4 | 1 | 1 | gmp24 | 1212.4297 | 4709.1456 | 3.5213 |
| 16384 | phi4 | 1 | 1 | gmp31 | 3618.5637 | 14078.9478 | 10.5275 |
| 16384 | phi8 | -1 | 1 | gmp24 | 1106.4294 | 4301.4232 | 3.2233 |
| 16384 | phi8 | -1 | 1 | gmp31 | 3506.0818 | 13655.0106 | 10.2324 |
| 16384 | phi8 | 1 | 1 | gmp24 | 1218.3973 | 4725.1366 | 3.5333 |
| 16384 | phi8 | 1 | 1 | gmp31 | 3628.9329 | 14100.1927 | 10.5436 |
| 16384 | s7 | -1 | 1 | gmp24 | 1112.9442 | 4294.4917 | 3.2186 |
| 16384 | s7 | -1 | 1 | gmp31 | 3510.1858 | 13651.4694 | 10.2313 |
| 16384 | s7 | 1 | 1 | gmp24 | 1211.4453 | 4725.7948 | 3.5272 |
| 16384 | s7 | 1 | 1 | gmp31 | 3638.1471 | 14110.5509 | 10.5318 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 16384 | 6 | 0.9998 | 1.1208 | 1.1195 |
