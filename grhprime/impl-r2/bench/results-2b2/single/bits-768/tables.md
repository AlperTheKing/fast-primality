# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.0742 | 0.0808 | 0.0684 | 0.2704 | 0.0683 | 0.0965 | 0.0774 | 0.0844 | 0.0848 | 0.0911 | 0.0952 | 0.0806 | 0.0761 | 0.0690 | 0.0914 |
| 768 | phi4 | 2 | 0.3010 | 0.3274 | 0.3140 | 0.3459 | 0.2992 | 0.6842 | 0.5431 | 0.4140 | 1.0922 | 0.2797 | 0.0967 | 0.0840 | 0.0768 | 0.0709 | 0.0922 |
| 768 | phi8 | 2 | 0.2287 | 0.2468 | 0.3278 | 0.3445 | 0.2270 | 0.6862 | 0.5459 | 0.4138 | 1.0931 | 0.2775 | 0.0968 | 0.0843 | 0.0769 | 0.0720 | 0.0969 |
| 768 | s7 | 2 | 0.5086 | 0.5427 | 0.2952 | 0.3437 | 0.2956 | 0.6785 | 0.5271 | 0.4121 | 1.0841 | 0.2758 | 0.0959 | 0.0827 | 0.0764 | 0.0698 | 0.0915 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.2987 | 0.3250 | 0.2753 | 1.0825 | 0.2751 | 0.3878 | 0.3113 | 0.3399 | 0.3409 | 0.3660 | 0.3829 | 0.3352 | 0.3063 | 0.2781 | 0.3678 |
| 768 | phi4 | 2 | 1.2052 | 1.3103 | 1.2567 | 1.3843 | 1.1985 | 2.7361 | 2.1729 | 1.6564 | 4.3666 | 1.1194 | 0.3882 | 0.3376 | 0.3091 | 0.2853 | 0.3796 |
| 768 | phi8 | 2 | 0.9150 | 0.9868 | 1.3120 | 1.3739 | 0.9093 | 2.7440 | 2.1813 | 1.6558 | 4.3701 | 1.1111 | 0.3889 | 0.3389 | 0.3092 | 0.2900 | 0.3898 |
| 768 | s7 | 2 | 2.0344 | 2.1707 | 1.1817 | 1.3757 | 1.1832 | 2.7128 | 2.1588 | 1.6486 | 4.3327 | 1.1045 | 0.3856 | 0.3325 | 0.3078 | 0.2812 | 0.3678 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 768 | composite | 2 | 0.7801 | 0.8488 | 0.7191 | 2.8273 | 0.7186 | 1.0128 | 0.8131 | 0.8876 | 0.8904 | 0.9560 | 1.0000 | 0.8756 | 0.8000 | 0.7263 | 0.9605 |
| 768 | phi4 | 2 | 3.1046 | 3.3752 | 3.2373 | 3.5659 | 3.0873 | 7.0481 | 5.5972 | 4.2668 | 11.2481 | 2.8835 | 1.0000 | 0.8696 | 0.7962 | 0.7350 | 0.9778 |
| 768 | phi8 | 2 | 2.3529 | 2.5374 | 3.3737 | 3.5328 | 2.3380 | 7.0557 | 5.6087 | 4.2577 | 11.2370 | 2.8570 | 1.0000 | 0.8715 | 0.7951 | 0.7456 | 1.0022 |
| 768 | s7 | 2 | 5.2754 | 5.6288 | 3.0643 | 3.5674 | 3.0681 | 7.0346 | 5.5979 | 4.2751 | 11.2352 | 2.8642 | 1.0000 | 0.8623 | 0.7982 | 0.7293 | 0.9538 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 768 | phi4 | -1 | 1 | gmp24 | 0.3896 | 1.5589 | 4.0234 |
| 768 | phi4 | -1 | 1 | gmp31 | 1.0657 | 4.2607 | 10.9968 |
| 768 | phi4 | 1 | 1 | gmp24 | 0.4383 | 1.7539 | 4.5092 |
| 768 | phi4 | 1 | 1 | gmp31 | 1.1187 | 4.4725 | 11.4984 |
| 768 | phi8 | -1 | 1 | gmp24 | 0.3894 | 1.5581 | 3.9928 |
| 768 | phi8 | -1 | 1 | gmp31 | 1.0697 | 4.2770 | 10.9603 |
| 768 | phi8 | 1 | 1 | gmp24 | 0.4382 | 1.7536 | 4.5245 |
| 768 | phi8 | 1 | 1 | gmp31 | 1.1165 | 4.4633 | 11.5156 |
| 768 | s7 | -1 | 1 | gmp24 | 0.3856 | 1.5427 | 3.9997 |
| 768 | s7 | -1 | 1 | gmp31 | 1.0577 | 4.2287 | 10.9633 |
| 768 | s7 | 1 | 1 | gmp24 | 0.4386 | 1.7545 | 4.5506 |
| 768 | s7 | 1 | 1 | gmp31 | 1.1105 | 4.4367 | 11.5072 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 768 | 6 | 1.2555 | 1.0812 | 1.0754 |
