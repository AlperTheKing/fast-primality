# Independent vector decisions

Each method has 756 requested composite decisions (63 inputs × 12 configurations). The 64 prime inputs require 10,464 decisions per method. The last column gives the number of positive verdicts on the 2,924-bit regression prime within those decisions.

| Method | Composite rejections / requested | Prime positive verdicts / requested | Regression prime positives |
|---|---:|---:|---:|
| `ours` | 756 / 756 | 10,464 / 10,464 | 240 |
| `mr7` | 756 / 756 | 10,464 / 10,464 | 240 |
| `mr7-neon` | 756 / 756 | 10,464 / 10,464 | 240 |
| `gmp24` | 756 / 756 | 10,464 / 10,464 | 240 |
| `gmp31` | 756 / 756 | 10,464 / 10,464 | 240 |
| `flint` | 756 / 756 | 10,464 / 10,464 | 240 |
| `miller` | 756 / 756 | 28 / 10,464 | 2 |

The size breakdown counts actual calls across both requested kernels and base laws, with serial gated, three-worker gated and three-worker eager scheduling. Each non-Miller method has the same requested denominator.

| Bits | Certified primes | Requested per method | Six non-Miller calls completed | Deterministic calls completed |
|---:|---:|---:|---:|---:|
| 1024 | 12 | 2,880 | 17,280 | 24 |
| 2048 | 15 | 3,600 | 21,600 | 2 |
| 2924 | 1 | 240 | 1,440 | 2 |
| 4096 | 12 | 2,880 | 17,280 | 0 |
| 8192 | 12 | 432 | 2,592 | 0 |
| 16384 | 12 | 432 | 2,592 | 0 |

| Reported rejection branch | Composite verdicts |
|---|---:|
| `Phi4` | 60 |
| `Phi8` | 120 |
| `S7` | 192 |
| `discriminant16` | 72 |
| `exact` | 1,428 |
| `flint` | 552 |
| `gmp24` | 552 |
| `gmp31` | 552 |
| `miller` | 324 |
| `mr7` | 552 |
| `mr7-neon` | 552 |
| `perfect_power` | 48 |
| `square` | 96 |
| `triangular` | 192 |

Completed decisions had 0 label disagreements.
