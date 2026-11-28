# Single-thread timings on the certified corpus

Each input has equal weight in its class. Cycle ratios divide the class means of the per-input minima. Each unit uses exponent (N−1)/2.

## Mean minimum thread CPU time (ms)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.0280 | 0.0300 | 0.0247 | 0.1021 | 0.0248 | 0.0339 | 0.0268 | 0.0300 | 0.0299 | 0.0329 | 0.0327 | 0.0290 | 0.0255 | 0.0229 | 0.0339 |
| 512 | phi4 | 2 | 0.1073 | 0.1181 | 0.1159 | 0.1296 | 0.1066 | 0.2386 | 0.1853 | 0.1616 | 0.3969 | 0.0933 | 0.0333 | 0.0289 | 0.0258 | 0.0236 | 0.0347 |
| 512 | phi8 | 2 | 0.0795 | 0.0885 | 0.1191 | 0.1306 | 0.0802 | 0.2367 | 0.1851 | 0.1606 | 0.3938 | 0.0961 | 0.0330 | 0.0290 | 0.0256 | 0.0230 | 0.0343 |
| 512 | s7 | 2 | 0.1800 | 0.1819 | 0.1067 | 0.1274 | 0.1067 | 0.2313 | 0.1787 | 0.1602 | 0.3885 | 0.0959 | 0.0325 | 0.0289 | 0.0248 | 0.0230 | 0.0344 |
| 1536 | composite | 2 | 0.4694 | 0.5255 | 0.4935 | 1.5649 | 0.4929 | 0.5630 | 0.5234 | 0.4635 | 0.4885 | 0.5052 | 0.5629 | 0.4805 | 0.5209 | 0.4620 | 0.5110 |
| 1536 | phi4 | 2 | 1.8675 | 2.0813 | 1.8528 | 2.0670 | 1.8437 | 3.8857 | 3.5811 | 2.3262 | 6.2150 | 1.6817 | 0.5451 | 0.4838 | 0.5079 | 0.4620 | 0.5073 |
| 1536 | phi8 | 2 | 1.4271 | 1.6162 | 1.9081 | 2.0994 | 1.4132 | 4.0094 | 3.7215 | 2.3418 | 6.3706 | 1.6985 | 0.5699 | 0.4876 | 0.5233 | 0.4696 | 0.5255 |
| 1536 | s7 | 2 | 3.2730 | 3.6625 | 1.8242 | 2.0912 | 1.8289 | 3.9548 | 3.6600 | 2.3345 | 6.3016 | 1.6931 | 0.5602 | 0.4843 | 0.5210 | 0.4637 | 0.5100 |

## Mean minimum cycles (millions)

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.1143 | 0.1219 | 0.1008 | 0.4102 | 0.1013 | 0.1374 | 0.1092 | 0.1219 | 0.1219 | 0.1338 | 0.1333 | 0.1185 | 0.1042 | 0.0938 | 0.1380 |
| 512 | phi4 | 2 | 0.4315 | 0.4741 | 0.4656 | 0.5201 | 0.4282 | 0.9557 | 0.7431 | 0.6481 | 1.5883 | 0.3743 | 0.1355 | 0.1174 | 0.1053 | 0.0964 | 0.1411 |
| 512 | phi8 | 2 | 0.3198 | 0.3561 | 0.4784 | 0.5239 | 0.3228 | 0.9478 | 0.7418 | 0.6434 | 1.5759 | 0.3862 | 0.1339 | 0.1179 | 0.1044 | 0.0943 | 0.1395 |
| 512 | s7 | 2 | 0.7219 | 0.7291 | 0.4284 | 0.5116 | 0.4286 | 0.9263 | 0.7155 | 0.6423 | 1.5548 | 0.3857 | 0.1320 | 0.1178 | 0.1014 | 0.0944 | 0.1395 |
| 1536 | composite | 2 | 1.8780 | 2.1012 | 1.9725 | 6.2557 | 1.9700 | 2.2587 | 2.0924 | 1.9536 | 1.9543 | 2.0812 | 2.2529 | 1.9389 | 2.0865 | 1.8491 | 2.0451 |
| 1536 | phi4 | 2 | 7.4630 | 8.3068 | 7.3861 | 8.2572 | 7.3687 | 15.5062 | 14.2995 | 9.2907 | 24.8072 | 6.7630 | 2.2097 | 1.9354 | 2.0401 | 1.8485 | 2.0295 |
| 1536 | phi8 | 2 | 5.6927 | 6.4606 | 7.6270 | 8.3914 | 5.6901 | 16.0474 | 14.8668 | 9.3696 | 25.4558 | 6.7896 | 2.2857 | 1.9552 | 2.1176 | 1.8787 | 2.1030 |
| 1536 | s7 | 2 | 13.0757 | 14.6237 | 7.2837 | 8.3516 | 7.2965 | 15.8035 | 14.6197 | 9.3298 | 25.1715 | 6.7574 | 2.2491 | 1.9371 | 2.0841 | 1.8554 | 2.0404 |

## Ratio to the wide unit, from cycles

The short bounds under GRH are 6.15243506890e-5 for Phi8, 6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 (unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). Best inherits its selected procedure’s bound. GMP and FLINT have no proven numerical bound. Units measure a single power.

| Bits | Class | Inputs | ours-short | ours-wide | sqft3 | rqft | best | mr7 | mr7-neon | gmp24 | gmp31 | flint | unit-mpz-wide | unit-mpz-base2 | unit-neon-wide | unit-neon-short | unit-ref-short |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 512 | composite | 2 | 0.8577 | 0.9140 | 0.7558 | 3.0768 | 0.7595 | 1.0308 | 0.8188 | 0.9146 | 0.9147 | 1.0034 | 1.0000 | 0.8891 | 0.7813 | 0.7038 | 1.0352 |
| 512 | phi4 | 2 | 3.1849 | 3.4997 | 3.4372 | 3.8389 | 3.1610 | 7.0549 | 5.4854 | 4.7841 | 11.7243 | 2.7631 | 1.0000 | 0.8663 | 0.7775 | 0.7117 | 1.0412 |
| 512 | phi8 | 2 | 2.3887 | 2.6592 | 3.5728 | 3.9126 | 2.4107 | 7.0781 | 5.5404 | 4.8050 | 11.7695 | 2.8846 | 1.0000 | 0.8809 | 0.7794 | 0.7046 | 1.0420 |
| 512 | s7 | 2 | 5.4686 | 5.5228 | 3.2454 | 3.8756 | 3.2466 | 7.0167 | 5.4201 | 4.8654 | 11.7774 | 2.9215 | 1.0000 | 0.8924 | 0.7682 | 0.7151 | 1.0569 |
| 1536 | composite | 2 | 0.8336 | 0.9327 | 0.8755 | 2.7767 | 0.8744 | 1.0026 | 0.9287 | 0.8671 | 0.8674 | 0.9237 | 1.0000 | 0.8606 | 0.9261 | 0.8208 | 0.9078 |
| 1536 | phi4 | 2 | 3.3773 | 3.7592 | 3.3425 | 3.7367 | 3.3346 | 7.0172 | 6.4711 | 4.2044 | 11.2263 | 3.0606 | 1.0000 | 0.8758 | 0.9232 | 0.8365 | 0.9184 |
| 1536 | phi8 | 2 | 2.4906 | 2.8266 | 3.3369 | 3.6713 | 2.4895 | 7.0209 | 6.5044 | 4.0993 | 11.1372 | 2.9705 | 1.0000 | 0.8554 | 0.9265 | 0.8219 | 0.9201 |
| 1536 | s7 | 2 | 5.8137 | 6.5019 | 3.2384 | 3.7132 | 3.2441 | 7.0265 | 6.5001 | 4.1482 | 11.1916 | 3.0045 | 1.0000 | 0.8613 | 0.9266 | 0.8249 | 0.9072 |

## GMP by symbol (5/N)

Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.

| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |
|---:|---|---:|---:|---|---:|---:|---:|
| 512 | phi4 | -1 | 1 | gmp24 | 0.1501 | 0.6021 | 4.4149 |
| 512 | phi4 | -1 | 1 | gmp31 | 0.3865 | 1.5475 | 11.3462 |
| 512 | phi4 | 1 | 1 | gmp24 | 0.1732 | 0.6940 | 5.1582 |
| 512 | phi4 | 1 | 1 | gmp31 | 0.4073 | 1.6291 | 12.1077 |
| 512 | phi8 | -1 | 1 | gmp24 | 0.1503 | 0.6027 | 4.4937 |
| 512 | phi8 | -1 | 1 | gmp31 | 0.3835 | 1.5347 | 11.4432 |
| 512 | phi8 | 1 | 1 | gmp24 | 0.1710 | 0.6841 | 5.1172 |
| 512 | phi8 | 1 | 1 | gmp31 | 0.4041 | 1.6171 | 12.0967 |
| 512 | s7 | -1 | 1 | gmp24 | 0.1470 | 0.5896 | 4.5798 |
| 512 | s7 | -1 | 1 | gmp31 | 0.3692 | 1.4774 | 11.4767 |
| 512 | s7 | 1 | 1 | gmp24 | 0.1735 | 0.6950 | 5.1372 |
| 512 | s7 | 1 | 1 | gmp31 | 0.4079 | 1.6321 | 12.0635 |
| 1536 | phi4 | -1 | 1 | gmp24 | 2.2082 | 8.8263 | 3.9973 |
| 1536 | phi4 | -1 | 1 | gmp31 | 6.0968 | 24.3287 | 11.0181 |
| 1536 | phi4 | 1 | 1 | gmp24 | 2.4442 | 9.7550 | 4.4112 |
| 1536 | phi4 | 1 | 1 | gmp31 | 6.3332 | 25.2858 | 11.4342 |
| 1536 | phi8 | -1 | 1 | gmp24 | 2.2071 | 8.8410 | 3.8700 |
| 1536 | phi8 | -1 | 1 | gmp31 | 6.2348 | 24.9097 | 10.9037 |
| 1536 | phi8 | 1 | 1 | gmp24 | 2.4765 | 9.8981 | 4.3284 |
| 1536 | phi8 | 1 | 1 | gmp31 | 6.5064 | 26.0019 | 11.3706 |
| 1536 | s7 | -1 | 1 | gmp24 | 2.2042 | 8.8079 | 3.9199 |
| 1536 | s7 | -1 | 1 | gmp31 | 6.1649 | 24.6299 | 10.9615 |
| 1536 | s7 | 1 | 1 | gmp24 | 2.4648 | 9.8518 | 4.3760 |
| 1536 | s7 | 1 | 1 | gmp31 | 6.4382 | 25.7130 | 11.4213 |

Per-input minima, medians and counts appear in [summary.csv](summary.csv).
Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).

## Dividends from cycles on certified primes

Each ratio divides the means of the per-prime minimum cycles in the same size. The first two ratios compare arithmetic units. The decision ratio compares unconditional 1/16384 wide bound with the GRH short bounds of 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).

| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |
|---:|---:|---:|---:|---:|
| 512 | 6 | 1.2902 | 1.0910 | 1.0584 |
| 1536 | 6 | 1.0805 | 1.1181 | 1.1205 |
