# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2. The reference decision series ends at 4096 bits.

## Mean minimum thread CPU time (ms)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 52.4758 | 59.0331 | — | 59.4618 | 59.2526 | 51.6150 | 52.0931 | 52.2941 | 59.3001 | 52.0578 | 58.9703 | 52.0038 | 52.5497 |
| 8192 | phi4 | 4 | 210.4812 | 237.7264 | — | 417.4972 | 416.6889 | 193.2031 | 609.2541 | 146.9969 | 59.4828 | 52.2500 | 59.4235 | 52.1704 | 52.4815 |
| 8192 | phi8 | 4 | 157.5410 | 178.6496 | — | 416.7645 | 417.0798 | 192.7235 | 610.0199 | 147.1882 | 59.6924 | 52.1196 | 58.9912 | 52.5594 | 52.4550 |
| 8192 | s7 | 4 | 368.4426 | 416.8472 | — | 416.3670 | 416.5828 | 192.9546 | 609.6825 | 146.9414 | 59.4213 | 52.2967 | 59.3578 | 52.0580 | 52.5460 |

## Mean minimum cycles (millions)

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 204.6474 | 231.4000 | — | 230.8968 | 231.4879 | 203.2039 | 203.2677 | 204.7244 | 231.6047 | 203.0098 | 231.1842 | 204.2004 | 204.6895 |
| 8192 | phi4 | 4 | 820.9016 | 930.9987 | — | 1627.6691 | 1625.1892 | 753.0270 | 2383.7553 | 574.7910 | 232.3749 | 203.6433 | 232.0726 | 205.2640 | 205.4111 |
| 8192 | phi8 | 4 | 615.8234 | 697.4828 | — | 1625.0708 | 1626.6035 | 752.7641 | 2382.6740 | 574.3051 | 232.7493 | 203.6992 | 231.8758 | 205.1021 | 205.2364 |
| 8192 | s7 | 4 | 1437.2184 | 1626.1751 | — | 1625.8785 | 1627.3131 | 750.9294 | 2380.4399 | 575.0438 | 232.4614 | 203.4842 | 231.9377 | 204.8997 | 205.3381 |

## Ratio to the wide unit, from cycles

Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or 6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 unconditionally. The GMP and FLINT columns have no proven numeric bound. The five unit columns measure arithmetic and have no verdict.

| Bits | Class | Inputs | ours-short | ours-wide | ours-short-ref | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8192 | composite | 2 | 0.8836 | 0.9991 | — | 0.9969 | 0.9995 | 0.8774 | 0.8776 | 0.8839 | 1.0000 | 0.8765 | 0.9982 | 0.8817 | 0.8838 |
| 8192 | phi4 | 4 | 3.5327 | 4.0065 | — | 7.0045 | 6.9938 | 3.2406 | 10.2582 | 2.4735 | 1.0000 | 0.8764 | 0.9987 | 0.8833 | 0.8840 |
| 8192 | phi8 | 4 | 2.6459 | 2.9967 | — | 6.9821 | 6.9887 | 3.2342 | 10.2371 | 2.4675 | 1.0000 | 0.8752 | 0.9962 | 0.8812 | 0.8818 |
| 8192 | s7 | 4 | 6.1826 | 6.9955 | — | 6.9942 | 7.0004 | 3.2303 | 10.2402 | 2.4737 | 1.0000 | 0.8753 | 0.9977 | 0.8814 | 0.8833 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 8192 | phi4 | -1 | 2 | gmp24 | 185.2449 | 717.4296 | 3.0857 |
| 8192 | phi4 | -1 | 2 | gmp31 | 600.8273 | 2350.7681 | 10.1106 |
| 8192 | phi4 | 1 | 2 | gmp24 | 201.1613 | 788.6244 | 3.3957 |
| 8192 | phi4 | 1 | 2 | gmp31 | 617.6810 | 2416.7425 | 10.4060 |
| 8192 | phi8 | -1 | 2 | gmp24 | 183.9620 | 716.2012 | 3.0761 |
| 8192 | phi8 | -1 | 2 | gmp31 | 601.8890 | 2342.9839 | 10.0632 |
| 8192 | phi8 | 1 | 2 | gmp24 | 201.4851 | 789.3270 | 3.3925 |
| 8192 | phi8 | 1 | 2 | gmp31 | 618.1508 | 2422.3640 | 10.4111 |
| 8192 | s7 | -1 | 2 | gmp24 | 184.9637 | 715.7831 | 3.0747 |
| 8192 | s7 | -1 | 2 | gmp31 | 601.9138 | 2345.3015 | 10.0745 |
| 8192 | s7 | 1 | 2 | gmp24 | 200.9456 | 786.0756 | 3.3864 |
| 8192 | s7 | 1 | 2 | gmp31 | 617.4512 | 2415.5784 | 10.4063 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 8192 | 12 | 1.0024 | 1.1310 | 1.1325 |
