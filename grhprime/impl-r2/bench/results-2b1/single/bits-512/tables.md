# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.0294 | 0.0311 | 0.0406 | 0.0349 | 0.0281 | 0.0310 | 0.0310 | 0.0341 | 0.0340 | 0.0300 | 0.0264 | 0.0237 | 0.0426 |
| 512 | phi4 | 2 | 0.1157 | 0.1211 | 0.1582 | 0.2450 | 0.1910 | 0.1669 | 0.4088 | 0.0957 | 0.0346 | 0.0298 | 0.0267 | 0.0244 | 0.0359 |
| 512 | phi8 | 2 | 0.0866 | 0.0923 | 0.1197 | 0.2437 | 0.1910 | 0.1660 | 0.4070 | 0.0983 | 0.0342 | 0.0301 | 0.0264 | 0.0242 | 0.0355 |
| 512 | s7 | 2 | 0.1882 | 0.1882 | 0.2681 | 0.2386 | 0.1836 | 0.1652 | 0.4001 | 0.0983 | 0.0338 | 0.0300 | 0.0256 | 0.0242 | 0.0356 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.1147 | 0.1212 | 0.1583 | 0.1374 | 0.1089 | 0.1215 | 0.1219 | 0.1344 | 0.1338 | 0.1187 | 0.1034 | 0.0947 | 0.1672 |
| 512 | phi4 | 2 | 0.4351 | 0.4704 | 0.6083 | 0.9532 | 0.7392 | 0.6486 | 1.5823 | 0.3711 | 0.1357 | 0.1175 | 0.1050 | 0.0965 | 0.1403 |
| 512 | phi8 | 2 | 0.3268 | 0.3546 | 0.4553 | 0.9449 | 0.7350 | 0.6434 | 1.5724 | 0.3814 | 0.1341 | 0.1183 | 0.1041 | 0.0948 | 0.1395 |
| 512 | s7 | 2 | 0.7193 | 0.7270 | 1.0284 | 0.9266 | 0.7137 | 0.6427 | 1.5488 | 0.3818 | 0.1315 | 0.1174 | 0.1011 | 0.0943 | 0.1391 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.8571 | 0.9060 | 1.1832 | 1.0274 | 0.8141 | 0.9083 | 0.9111 | 1.0046 | 1.0000 | 0.8874 | 0.7727 | 0.7078 | 1.2498 |
| 512 | phi4 | 2 | 3.2050 | 3.4649 | 4.4813 | 7.0219 | 5.4451 | 4.7780 | 11.6566 | 2.7336 | 1.0000 | 0.8654 | 0.7734 | 0.7112 | 1.0337 |
| 512 | phi8 | 2 | 2.4378 | 2.6449 | 3.3959 | 7.0477 | 5.4821 | 4.7985 | 11.7278 | 2.8447 | 1.0000 | 0.8820 | 0.7764 | 0.7068 | 1.0402 |
| 512 | s7 | 2 | 5.4693 | 5.5276 | 7.8195 | 7.0454 | 5.4268 | 4.8872 | 11.7771 | 2.9028 | 1.0000 | 0.8926 | 0.7690 | 0.7168 | 1.0579 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 512 | phi4 | -1 | 1 | gmp24 | 0.1541 | 0.6013 | 4.4095 |
| 512 | phi4 | -1 | 1 | gmp31 | 0.3973 | 1.5421 | 11.3081 |
| 512 | phi4 | 1 | 1 | gmp24 | 0.1797 | 0.6959 | 5.1498 |
| 512 | phi4 | 1 | 1 | gmp31 | 0.4202 | 1.6226 | 12.0084 |
| 512 | phi8 | -1 | 1 | gmp24 | 0.1553 | 0.6020 | 4.4883 |
| 512 | phi8 | -1 | 1 | gmp31 | 0.3947 | 1.5323 | 11.4244 |
| 512 | phi8 | 1 | 1 | gmp24 | 0.1767 | 0.6847 | 5.1088 |
| 512 | phi8 | 1 | 1 | gmp31 | 0.4193 | 1.6125 | 12.0313 |
| 512 | s7 | -1 | 1 | gmp24 | 0.1513 | 0.5898 | 4.5984 |
| 512 | s7 | -1 | 1 | gmp31 | 0.3802 | 1.4748 | 11.4987 |
| 512 | s7 | 1 | 1 | gmp24 | 0.1790 | 0.6957 | 5.1620 |
| 512 | s7 | 1 | 1 | gmp31 | 0.4200 | 1.6229 | 12.0420 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 512 | 6 | 1.2937 | 1.0863 | 1.0478 |
