# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.0769 | 0.0833 | 0.1004 | 0.0989 | 0.0800 | 0.0866 | 0.0866 | 0.0941 | 0.0981 | 0.0858 | 0.0784 | 0.0712 | 0.0945 |
| 768 | phi4 | 2 | 0.3148 | 0.3437 | 0.4078 | 0.7003 | 0.5599 | 0.4256 | 1.1180 | 0.2892 | 0.0996 | 0.0864 | 0.0795 | 0.0731 | 0.0976 |
| 768 | phi8 | 2 | 0.2365 | 0.2603 | 0.3137 | 0.7040 | 0.5641 | 0.4256 | 1.1201 | 0.2884 | 0.0999 | 0.0868 | 0.0793 | 0.0748 | 0.1002 |
| 768 | s7 | 2 | 0.5210 | 0.5593 | 0.6791 | 0.6952 | 0.5563 | 0.4231 | 1.1105 | 0.2858 | 0.0987 | 0.0849 | 0.0788 | 0.0718 | 0.0944 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.2999 | 0.3246 | 0.3887 | 0.3870 | 0.3126 | 0.3379 | 0.3382 | 0.3681 | 0.3837 | 0.3359 | 0.3069 | 0.2781 | 0.3682 |
| 768 | phi4 | 2 | 1.2060 | 1.3155 | 1.5720 | 2.7222 | 2.1780 | 1.6543 | 4.3488 | 1.1194 | 0.3893 | 0.3376 | 0.3098 | 0.2862 | 0.3807 |
| 768 | phi8 | 2 | 0.9177 | 0.9894 | 1.2029 | 2.7377 | 2.1866 | 1.6527 | 4.3523 | 1.1176 | 0.3897 | 0.3398 | 0.3098 | 0.2898 | 0.3899 |
| 768 | s7 | 2 | 2.0241 | 2.1748 | 2.6290 | 2.7041 | 2.1603 | 1.6457 | 4.3133 | 1.1063 | 0.3859 | 0.3325 | 0.3075 | 0.2811 | 0.3681 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.7817 | 0.8460 | 1.0129 | 1.0085 | 0.8147 | 0.8807 | 0.8813 | 0.9593 | 1.0000 | 0.8755 | 0.7997 | 0.7247 | 0.9596 |
| 768 | phi4 | 2 | 3.0978 | 3.3790 | 4.0379 | 6.9922 | 5.5945 | 4.2493 | 11.1705 | 2.8753 | 1.0000 | 0.8671 | 0.7957 | 0.7352 | 0.9778 |
| 768 | phi8 | 2 | 2.3550 | 2.5389 | 3.0870 | 7.0256 | 5.6114 | 4.2412 | 11.1692 | 2.8681 | 1.0000 | 0.8721 | 0.7951 | 0.7438 | 1.0005 |
| 768 | s7 | 2 | 5.2445 | 5.6349 | 6.8117 | 7.0063 | 5.5975 | 4.2640 | 11.1759 | 2.8664 | 1.0000 | 0.8614 | 0.7968 | 0.7283 | 0.9537 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 768 | phi4 | -1 | 1 | gmp24 | 0.3992 | 1.5532 | 4.0007 |
| 768 | phi4 | -1 | 1 | gmp31 | 1.0898 | 4.2393 | 10.9198 |
| 768 | phi4 | 1 | 1 | gmp24 | 0.4520 | 1.7555 | 4.4965 |
| 768 | phi4 | 1 | 1 | gmp31 | 1.1462 | 4.4584 | 11.4197 |
| 768 | phi8 | -1 | 1 | gmp24 | 0.3999 | 1.5531 | 3.9756 |
| 768 | phi8 | -1 | 1 | gmp31 | 1.0959 | 4.2548 | 10.8916 |
| 768 | phi8 | 1 | 1 | gmp24 | 0.4514 | 1.7523 | 4.5082 |
| 768 | phi8 | 1 | 1 | gmp31 | 1.1442 | 4.4498 | 11.4482 |
| 768 | s7 | -1 | 1 | gmp24 | 0.3950 | 1.5379 | 3.9834 |
| 768 | s7 | -1 | 1 | gmp31 | 1.0837 | 4.2115 | 10.9086 |
| 768 | s7 | 1 | 1 | gmp24 | 0.4513 | 1.7534 | 4.5448 |
| 768 | s7 | 1 | 1 | gmp31 | 1.1373 | 4.4151 | 11.4434 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 768 | 6 | 1.2565 | 1.0817 | 1.0800 |
