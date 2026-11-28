# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 1.1394 | 1.3114 | 1.1517 | 1.2905 | 1.3014 | 1.1142 | 1.1155 | 1.1749 | 1.3014 | 1.1034 | 1.2951 | 1.1324 | 1.1276 |
| 2048 | phi4 | 6 | 4.5613 | 5.2789 | 4.6090 | 9.1641 | 9.1705 | 4.9851 | 14.2145 | 3.7024 | 1.3046 | 1.1029 | 1.2992 | 1.1306 | 1.1424 |
| 2048 | phi8 | 6 | 3.4031 | 3.9673 | 3.4507 | 9.1736 | 9.1949 | 4.9972 | 14.1980 | 3.7055 | 1.2999 | 1.0989 | 1.3015 | 1.1372 | 1.1586 |
| 2048 | s7 | 6 | 7.9851 | 9.1854 | 8.0266 | 9.1178 | 9.1823 | 4.9884 | 14.1698 | 3.6996 | 1.2916 | 1.1002 | 1.2995 | 1.1300 | 1.1407 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 4.4780 | 5.1149 | 4.4987 | 5.1155 | 5.1044 | 4.3742 | 4.3623 | 4.6049 | 5.0911 | 4.3266 | 5.0974 | 4.4381 | 4.4578 |
| 2048 | phi4 | 6 | 17.9198 | 20.7057 | 18.0487 | 35.8905 | 35.8718 | 19.5761 | 55.5442 | 14.5210 | 5.1082 | 4.3257 | 5.1104 | 4.4534 | 4.4876 |
| 2048 | phi8 | 6 | 13.4236 | 15.5184 | 13.5087 | 35.9103 | 35.8351 | 19.5473 | 55.4712 | 14.5463 | 5.1049 | 4.3235 | 5.1104 | 4.4482 | 4.5589 |
| 2048 | s7 | 6 | 31.2106 | 35.8556 | 31.5050 | 35.8632 | 35.8634 | 19.5477 | 55.4490 | 14.5303 | 5.1097 | 4.3220 | 5.1097 | 4.4475 | 4.4799 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2048 | composite | 2 | 0.8796 | 1.0047 | 0.8836 | 1.0048 | 1.0026 | 0.8592 | 0.8569 | 0.9045 | 1.0000 | 0.8498 | 1.0013 | 0.8718 | 0.8756 |
| 2048 | phi4 | 6 | 3.5081 | 4.0534 | 3.5333 | 7.0261 | 7.0224 | 3.8323 | 10.8736 | 2.8427 | 1.0000 | 0.8468 | 1.0004 | 0.8718 | 0.8785 |
| 2048 | phi8 | 6 | 2.6295 | 3.0399 | 2.6462 | 7.0344 | 7.0197 | 3.8291 | 10.8662 | 2.8495 | 1.0000 | 0.8469 | 1.0011 | 0.8714 | 0.8930 |
| 2048 | s7 | 6 | 6.1081 | 7.0171 | 6.1657 | 7.0186 | 7.0186 | 3.8256 | 10.8516 | 2.8436 | 1.0000 | 0.8458 | 1.0000 | 0.8704 | 0.8767 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 2048 | phi4 | -1 | 3 | gmp24 | 4.7246 | 18.5778 | 3.6349 |
| 2048 | phi4 | -1 | 3 | gmp31 | 13.9401 | 54.5262 | 10.6685 |
| 2048 | phi4 | 1 | 3 | gmp24 | 5.2457 | 20.5743 | 4.0299 |
| 2048 | phi4 | 1 | 3 | gmp31 | 14.4890 | 56.5621 | 11.0788 |
| 2048 | phi8 | -1 | 3 | gmp24 | 4.7364 | 18.5949 | 3.6375 |
| 2048 | phi8 | -1 | 3 | gmp31 | 13.9910 | 54.5228 | 10.6657 |
| 2048 | phi8 | 1 | 3 | gmp24 | 5.2579 | 20.4998 | 4.0212 |
| 2048 | phi8 | 1 | 3 | gmp31 | 14.4050 | 56.4195 | 11.0672 |
| 2048 | s7 | -1 | 3 | gmp24 | 4.7406 | 18.5635 | 3.6323 |
| 2048 | s7 | -1 | 3 | gmp31 | 13.9403 | 54.5079 | 10.6654 |
| 2048 | s7 | 1 | 3 | gmp24 | 5.2362 | 20.5319 | 4.0190 |
| 2048 | s7 | 1 | 3 | gmp31 | 14.3994 | 56.3901 | 11.0379 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 2048 | 18 | 0.9995 | 1.1484 | 1.1523 |
