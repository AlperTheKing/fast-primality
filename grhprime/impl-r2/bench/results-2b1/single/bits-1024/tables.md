# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.1648 | 0.1862 | 0.1866 | 0.1968 | 0.1819 | 0.1713 | 0.1707 | 0.1820 | 0.1972 | 0.1658 | 0.1802 | 0.1582 | 0.1787 |
| 1024 | phi4 | 6 | 0.6551 | 0.7520 | 0.7398 | 1.3844 | 1.2694 | 0.8405 | 2.2306 | 0.5751 | 0.1972 | 0.1679 | 0.1804 | 0.1585 | 0.1799 |
| 1024 | phi8 | 6 | 0.4905 | 0.5661 | 0.5529 | 1.3774 | 1.2652 | 0.8393 | 2.2226 | 0.5743 | 0.1956 | 0.1672 | 0.1797 | 0.1574 | 0.1801 |
| 1024 | s7 | 6 | 1.1253 | 1.2683 | 1.2831 | 1.3779 | 1.2628 | 0.8442 | 2.2190 | 0.5760 | 0.1962 | 0.1677 | 0.1804 | 0.1580 | 0.1796 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.6412 | 0.7247 | 0.7247 | 0.7702 | 0.7110 | 0.6651 | 0.6642 | 0.7136 | 0.7662 | 0.6542 | 0.7045 | 0.6149 | 0.7015 |
| 1024 | phi4 | 6 | 2.5415 | 2.9187 | 2.8753 | 5.3908 | 4.9505 | 3.2832 | 8.6612 | 2.2351 | 0.7685 | 0.6546 | 0.7057 | 0.6187 | 0.7047 |
| 1024 | phi8 | 6 | 1.9025 | 2.1839 | 2.1527 | 5.3771 | 4.9264 | 3.2759 | 8.6379 | 2.2403 | 0.7652 | 0.6545 | 0.7017 | 0.6144 | 0.7039 |
| 1024 | s7 | 6 | 4.3777 | 4.9324 | 4.9863 | 5.3655 | 4.9174 | 3.2754 | 8.6376 | 2.2451 | 0.7641 | 0.6536 | 0.7017 | 0.6136 | 0.7026 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | composite | 2 | 0.8368 | 0.9458 | 0.9457 | 1.0051 | 0.9280 | 0.8681 | 0.8669 | 0.9313 | 1.0000 | 0.8538 | 0.9194 | 0.8025 | 0.9155 |
| 1024 | phi4 | 6 | 3.3072 | 3.7981 | 3.7417 | 7.0151 | 6.4421 | 4.2725 | 11.2708 | 2.9086 | 1.0000 | 0.8518 | 0.9184 | 0.8051 | 0.9171 |
| 1024 | phi8 | 6 | 2.4862 | 2.8540 | 2.8132 | 7.0269 | 6.4379 | 4.2810 | 11.2882 | 2.9276 | 1.0000 | 0.8553 | 0.9170 | 0.8029 | 0.9199 |
| 1024 | s7 | 6 | 5.7288 | 6.4548 | 6.5253 | 7.0216 | 6.4351 | 4.2864 | 11.3036 | 2.9380 | 1.0000 | 0.8553 | 0.9182 | 0.8030 | 0.9195 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 1024 | phi4 | -1 | 3 | gmp24 | 0.7977 | 3.1168 | 4.0575 |
| 1024 | phi4 | -1 | 3 | gmp31 | 2.1846 | 8.4904 | 11.0530 |
| 1024 | phi4 | 1 | 3 | gmp24 | 0.8833 | 3.4497 | 4.4873 |
| 1024 | phi4 | 1 | 3 | gmp31 | 2.2766 | 8.8320 | 11.4885 |
| 1024 | phi8 | -1 | 3 | gmp24 | 0.7983 | 3.1141 | 4.0493 |
| 1024 | phi8 | -1 | 3 | gmp31 | 2.1835 | 8.4940 | 11.0450 |
| 1024 | phi8 | 1 | 3 | gmp24 | 0.8802 | 3.4376 | 4.5149 |
| 1024 | phi8 | 1 | 3 | gmp31 | 2.2617 | 8.7818 | 11.5338 |
| 1024 | s7 | -1 | 3 | gmp24 | 0.8024 | 3.1100 | 4.0753 |
| 1024 | s7 | -1 | 3 | gmp31 | 2.1741 | 8.4753 | 11.1059 |
| 1024 | s7 | 1 | 3 | gmp24 | 0.8860 | 3.4408 | 4.4969 |
| 1024 | s7 | 1 | 3 | gmp31 | 2.2638 | 8.7998 | 11.5007 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 1024 | 18 | 1.0895 | 1.1421 | 1.1375 |
