# Complete primality decisions

Each cell gives the minimum / median thread CPU milliseconds over 9 interleaved repetitions. The semiprimes have distinct certified factors of equal bit length.

The wide procedure has an unconditional worst-case bound of 0.000064 and seven independent wide strong tests have bound 1/16384. Under GRH, the short procedure has a fixed-composite bound of 0.000067759165 using the local paper estimate for the discrete prime law. The three native library columns carry no numerical fixed-composite bound here. [Character estimate](../../REVIEW_bias.md) · [Independent review](../../evidence/bias_review.md)

| Bits | Input | Ours short | Ours wide | mr7 | gmp24 | gmp31 | flint |
|---:|---|---:|---:|---:|---:|---:|---:|
| 16384 | phi8 | 1229.028 / 1291.347 | 1370.781 / 1458.806 | 3232.680 / 3331.029 | 1585.201 / 1667.700 | 4774.570 / 4922.387 | 1170.438 / 1237.659 |
| 16384 | phi4 | 1632.980 / 1719.512 | 1796.191 / 1852.822 | 3146.228 / 3348.638 | 1413.686 / 1497.370 | 4627.485 / 4784.815 | 1160.348 / 1225.192 |
| 16384 | s7 | 2908.944 / 2968.764 | 3261.431 / 3306.510 | 3219.455 / 3321.524 | 1595.122 / 1675.138 | 4654.649 / 4842.300 | 1148.714 / 1204.331 |
| 16384 | semiprime | 400.402 / 413.424 | 453.408 / 474.043 | 450.110 / 465.953 | 393.963 / 412.562 | 395.266 / 421.559 | 396.458 / 422.350 |
