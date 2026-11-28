# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 8.0739 | 9.2180 | 8.1500 | 9.0364 | 9.1215 | 7.9501 | 7.9053 | 8.1197 | 9.1716 | 7.9511 | 9.1129 | 8.0937 | 8.0825 |
| 4096 | phi4 | 6 | 32.3800 | 36.8780 | 32.5066 | 64.4050 | 64.1978 | 31.2750 | 95.8298 | 23.9674 | 9.1281 | 7.9503 | 9.2099 | 8.0796 | 8.0650 |
| 4096 | phi8 | 6 | 24.1847 | 27.6161 | 24.2611 | 64.3681 | 64.2870 | 31.1956 | 95.8695 | 24.1735 | 9.1505 | 7.9760 | 9.1642 | 8.0830 | 8.0946 |
| 4096 | s7 | 6 | 56.6890 | 64.1923 | 56.6166 | 64.3077 | 64.4271 | 31.1555 | 95.7637 | 24.1371 | 9.1357 | 7.9731 | 9.0959 | 8.0400 | 8.0429 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 31.7765 | 36.0366 | 31.8606 | 35.9882 | 36.0056 | 31.4584 | 31.4536 | 32.0021 | 35.9479 | 31.3770 | 35.9788 | 31.7262 | 31.7930 |
| 4096 | phi4 | 6 | 126.9288 | 144.7846 | 127.4885 | 252.1143 | 252.3753 | 123.0911 | 375.6881 | 94.1208 | 36.0064 | 31.3888 | 36.0646 | 31.6997 | 31.8158 |
| 4096 | phi8 | 6 | 95.2898 | 108.5833 | 95.7230 | 252.6619 | 252.5300 | 122.8491 | 375.6098 | 94.5409 | 36.0299 | 31.4148 | 36.0690 | 31.7117 | 31.8747 |
| 4096 | s7 | 6 | 222.2716 | 252.1320 | 223.0801 | 252.1969 | 251.9651 | 122.5208 | 374.9122 | 94.2888 | 35.9845 | 31.3658 | 36.0108 | 31.7203 | 31.8290 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | composite | 2 | 0.8840 | 1.0025 | 0.8863 | 1.0011 | 1.0016 | 0.8751 | 0.8750 | 0.8902 | 1.0000 | 0.8728 | 1.0009 | 0.8826 | 0.8844 |
| 4096 | phi4 | 6 | 3.5252 | 4.0211 | 3.5407 | 7.0019 | 7.0092 | 3.4186 | 10.4339 | 2.6140 | 1.0000 | 0.8718 | 1.0016 | 0.8804 | 0.8836 |
| 4096 | phi8 | 6 | 2.6447 | 3.0137 | 2.6568 | 7.0126 | 7.0089 | 3.4096 | 10.4250 | 2.6240 | 1.0000 | 0.8719 | 1.0011 | 0.8802 | 0.8847 |
| 4096 | s7 | 6 | 6.1769 | 7.0067 | 6.1993 | 7.0085 | 7.0020 | 3.4048 | 10.4187 | 2.6203 | 1.0000 | 0.8716 | 1.0007 | 0.8815 | 0.8845 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 4096 | phi4 | -1 | 3 | gmp24 | 29.7405 | 116.9534 | 3.2420 |
| 4096 | phi4 | -1 | 3 | gmp31 | 94.2387 | 370.0304 | 10.2574 |
| 4096 | phi4 | 1 | 3 | gmp24 | 32.8095 | 129.2288 | 3.5958 |
| 4096 | phi4 | 1 | 3 | gmp31 | 97.4208 | 381.3459 | 10.6111 |
| 4096 | phi8 | -1 | 3 | gmp24 | 29.9698 | 117.3838 | 3.2602 |
| 4096 | phi8 | -1 | 3 | gmp31 | 94.4165 | 369.8942 | 10.2734 |
| 4096 | phi8 | 1 | 3 | gmp24 | 32.4213 | 128.3144 | 3.5589 |
| 4096 | phi8 | 1 | 3 | gmp31 | 97.3226 | 381.3255 | 10.5763 |
| 4096 | s7 | -1 | 3 | gmp24 | 29.6933 | 116.6620 | 3.2436 |
| 4096 | s7 | -1 | 3 | gmp31 | 93.8553 | 368.9706 | 10.2585 |
| 4096 | s7 | 1 | 3 | gmp24 | 32.6176 | 128.3797 | 3.5659 |
| 4096 | s7 | 1 | 3 | gmp31 | 97.6721 | 380.8538 | 10.5787 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 4096 | 18 | 0.9989 | 1.1368 | 1.1373 |
