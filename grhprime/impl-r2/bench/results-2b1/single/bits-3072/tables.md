# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 3.8004 | 4.3014 | 3.8713 | 4.6067 | 4.2882 | 4.0612 | 4.0554 | 4.1425 | 4.6051 | 4.0203 | 4.2975 | 3.7472 | 3.8384 |
| 3072 | phi4 | 2 | 15.2723 | 17.4990 | 15.6715 | 32.8776 | 30.4818 | 15.0161 | 48.1689 | 11.1719 | 4.6385 | 4.0050 | 4.3186 | 3.7674 | 3.8978 |
| 3072 | phi8 | 2 | 11.3633 | 13.1866 | 11.7643 | 32.8185 | 30.3600 | 14.9984 | 48.1225 | 11.1099 | 4.6296 | 4.0151 | 4.3250 | 3.7748 | 3.8822 |
| 3072 | s7 | 2 | 26.5697 | 30.6930 | 27.3399 | 32.6830 | 30.5411 | 15.0504 | 47.7610 | 11.2507 | 4.6453 | 4.0276 | 4.3499 | 3.7739 | 3.8983 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 14.9908 | 17.1016 | 15.3342 | 18.3950 | 17.0691 | 16.0508 | 16.0530 | 16.3732 | 18.3175 | 15.9345 | 17.0484 | 14.9025 | 15.3304 |
| 3072 | phi4 | 2 | 60.2102 | 69.1462 | 61.8692 | 129.2240 | 120.3296 | 59.4018 | 188.9866 | 44.1698 | 18.4147 | 15.9793 | 17.1622 | 15.0030 | 15.4263 |
| 3072 | phi8 | 2 | 45.1739 | 51.8719 | 46.3439 | 129.2657 | 120.4352 | 59.3212 | 189.0369 | 44.2216 | 18.4077 | 15.9547 | 17.1384 | 14.9815 | 15.4479 |
| 3072 | s7 | 2 | 105.3218 | 120.5840 | 108.0465 | 129.2329 | 120.4881 | 59.3840 | 188.8368 | 44.3417 | 18.3664 | 15.9394 | 17.1853 | 14.9813 | 15.4164 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3072 | composite | 2 | 0.8184 | 0.9336 | 0.8371 | 1.0042 | 0.9318 | 0.8763 | 0.8764 | 0.8939 | 1.0000 | 0.8699 | 0.9307 | 0.8136 | 0.8369 |
| 3072 | phi4 | 2 | 3.2697 | 3.7550 | 3.3598 | 7.0174 | 6.5344 | 3.2258 | 10.2628 | 2.3986 | 1.0000 | 0.8677 | 0.9320 | 0.8147 | 0.8377 |
| 3072 | phi8 | 2 | 2.4541 | 2.8179 | 2.5176 | 7.0224 | 6.5426 | 3.2226 | 10.2694 | 2.4023 | 1.0000 | 0.8667 | 0.9310 | 0.8139 | 0.8392 |
| 3072 | s7 | 2 | 5.7345 | 6.5655 | 5.8828 | 7.0364 | 6.5602 | 3.2333 | 10.2816 | 2.4143 | 1.0000 | 0.8679 | 0.9357 | 0.8157 | 0.8394 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 3072 | phi4 | -1 | 1 | gmp24 | 14.3161 | 56.4340 | 3.0561 |
| 3072 | phi4 | -1 | 1 | gmp31 | 47.4132 | 186.5164 | 10.1004 |
| 3072 | phi4 | 1 | 1 | gmp24 | 15.7161 | 62.3696 | 3.3965 |
| 3072 | phi4 | 1 | 1 | gmp31 | 48.9245 | 191.4569 | 10.4262 |
| 3072 | phi8 | -1 | 1 | gmp24 | 14.2657 | 56.4155 | 3.0676 |
| 3072 | phi8 | -1 | 1 | gmp31 | 47.2724 | 186.0210 | 10.1148 |
| 3072 | phi8 | 1 | 1 | gmp24 | 15.7312 | 62.2269 | 3.3774 |
| 3072 | phi8 | 1 | 1 | gmp31 | 48.9727 | 192.0528 | 10.4237 |
| 3072 | s7 | -1 | 1 | gmp24 | 14.2685 | 56.3510 | 3.0766 |
| 3072 | s7 | -1 | 1 | gmp31 | 46.4627 | 185.4651 | 10.1257 |
| 3072 | s7 | 1 | 1 | gmp24 | 15.8324 | 62.4170 | 3.3892 |
| 3072 | s7 | 1 | 1 | gmp31 | 49.0593 | 192.2085 | 10.4367 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 3072 | 6 | 1.0719 | 1.1450 | 1.1466 |
