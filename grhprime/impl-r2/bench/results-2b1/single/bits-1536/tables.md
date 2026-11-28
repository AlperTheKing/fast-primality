# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 0.4835 | 0.5391 | 0.5315 | 0.5772 | 0.5365 | 0.5030 | 0.4999 | 0.5358 | 0.5822 | 0.4973 | 0.5308 | 0.4753 | 0.5162 |
| 1536 | phi4 | 2 | 1.9295 | 2.1429 | 2.1076 | 3.9838 | 3.6809 | 2.3750 | 6.3854 | 1.7317 | 0.5632 | 0.4953 | 0.5217 | 0.4708 | 0.5196 |
| 1536 | phi8 | 2 | 1.4725 | 1.6922 | 1.6370 | 4.1250 | 3.8459 | 2.4128 | 6.5393 | 1.7381 | 0.5856 | 0.5025 | 0.5412 | 0.4849 | 0.5362 |
| 1536 | s7 | 2 | 3.3813 | 3.7533 | 3.6888 | 4.0475 | 3.7855 | 2.4028 | 6.4832 | 1.7360 | 0.5748 | 0.4971 | 0.5365 | 0.4731 | 0.5235 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 1.8780 | 2.1007 | 2.0664 | 2.2503 | 2.0886 | 1.9542 | 1.9526 | 2.0902 | 2.2582 | 1.9387 | 2.0823 | 1.8504 | 2.0375 |
| 1536 | phi4 | 2 | 7.4834 | 8.3310 | 8.1913 | 15.4278 | 14.2942 | 9.2867 | 24.7870 | 6.7577 | 2.2068 | 1.9347 | 2.0392 | 1.8456 | 2.0284 |
| 1536 | phi8 | 2 | 5.6960 | 6.4683 | 6.3541 | 16.0004 | 14.8576 | 9.3878 | 25.4290 | 6.7723 | 2.2869 | 1.9577 | 2.1162 | 1.8814 | 2.1011 |
| 1536 | s7 | 2 | 13.0587 | 14.6141 | 14.3816 | 15.7538 | 14.6048 | 9.3223 | 25.1656 | 6.7545 | 2.2533 | 1.9400 | 2.0843 | 1.8558 | 2.0375 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1536 | composite | 2 | 0.8316 | 0.9303 | 0.9151 | 0.9965 | 0.9249 | 0.8654 | 0.8647 | 0.9256 | 1.0000 | 0.8585 | 0.9221 | 0.8194 | 0.9023 |
| 1536 | phi4 | 2 | 3.3910 | 3.7751 | 3.7118 | 6.9910 | 6.4773 | 4.2082 | 11.2320 | 3.0622 | 1.0000 | 0.8767 | 0.9241 | 0.8363 | 0.9191 |
| 1536 | phi8 | 2 | 2.4907 | 2.8284 | 2.7785 | 6.9965 | 6.4969 | 4.1050 | 11.1194 | 2.9613 | 1.0000 | 0.8561 | 0.9253 | 0.8227 | 0.9187 |
| 1536 | s7 | 2 | 5.7954 | 6.4857 | 6.3825 | 6.9915 | 6.4816 | 4.1372 | 11.1684 | 2.9976 | 1.0000 | 0.8610 | 0.9250 | 0.8236 | 0.9043 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 1536 | phi4 | -1 | 1 | gmp24 | 2.2528 | 8.8132 | 3.9953 |
| 1536 | phi4 | -1 | 1 | gmp31 | 6.2565 | 24.3037 | 11.0176 |
| 1536 | phi4 | 1 | 1 | gmp24 | 2.4973 | 9.7602 | 4.4209 |
| 1536 | phi4 | 1 | 1 | gmp31 | 6.5143 | 25.2703 | 11.4463 |
| 1536 | phi8 | -1 | 1 | gmp24 | 2.2656 | 8.8727 | 3.8976 |
| 1536 | phi8 | -1 | 1 | gmp31 | 6.3746 | 24.8612 | 10.9211 |
| 1536 | phi8 | 1 | 1 | gmp24 | 2.5599 | 9.9029 | 4.3106 |
| 1536 | phi8 | 1 | 1 | gmp31 | 6.7039 | 25.9969 | 11.3160 |
| 1536 | s7 | -1 | 1 | gmp24 | 2.2661 | 8.7979 | 3.9013 |
| 1536 | s7 | -1 | 1 | gmp31 | 6.2952 | 24.6254 | 10.9197 |
| 1536 | s7 | 1 | 1 | gmp24 | 2.5395 | 9.8466 | 4.3735 |
| 1536 | s7 | 1 | 1 | gmp31 | 6.6712 | 25.7057 | 11.4175 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 1536 | 6 | 1.0813 | 1.1177 | 1.1210 |
