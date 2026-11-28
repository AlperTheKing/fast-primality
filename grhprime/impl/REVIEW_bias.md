# Independent draft estimate for the short-prime law

**Status.** This is a separate paper derivation under GRH for the character L-functions. The rational arithmetic at the end is checked by a script. The argument has not been formally verified or reconciled with the shared theorem file. Its candidate upper bound is `0.000254` for the supremum requested in §2.5. It uses the complex smoothed explicit formula, including for characters induced from smaller moduli.

## A bound for the logarithmic smoothing

Let `T=2^64`. Suppose `2^64<N<2^131072`, and let `χ` be a nonprincipal character modulo `N`, extended by zero off the units. For `2≤x≤T` put

```
S(x) = ∑_{m≤x} Λ(m) χ(m) log(x/m).
```

All logarithms are natural. We claim `|S(x)| ≤ 120000 √x + 140000000` on this whole interval. The proof uses the first (complex) identity of Lemma 2.2, Lemma 2.3 and equation (2.4) of *Conditional bounds for the least quadratic non-residue and related problems*. [Primary source, §§2 and 4.1](https://arxiv.org/pdf/1309.3595)

Let `χ*` be the inducing primitive character, of conductor `q≥3`. Write `C=|(ξ′/ξ)(0,χ*)|` for the completed function in the source. Its equation (2.4) gives `|Re B(χ*)|≤C`. At zero the logarithmic derivatives attached to `χ*` and its conjugate have equal moduli. Taking the absolute bound in Lemma 2.3 at `x=100` gives

```
(1−1/100−2/10) C ≤ ½ |log(q/π)| + ∑_{m≤100} Λ(m)/m + |Eₐ(100)|.
```

The parity series of that lemma give `|Eₐ(100)|<3` for both parities. In the even case the geometric tail is bounded by `100^(−3)/(1−100^(−2))`; in the odd case it is at most `100^(−2)/(1−100^(−2))`. The remaining terms satisfy the displayed estimate using `0<γ<1` and `log 100<5`. Also `∑ Λ(m)/m ≤ log(100)(1+log(100))<30`. Since `|log(q/π)|<91800` (including `q=3`) this gives `C<60000`. Here `log N < 131072 log 2 < 91800`.

For the primitive character the complex identity in Lemma 2.2 bounds the sum by

```
(2√x+2) C + C log x + ½|log(q/π)| log x + |Ẽₐ(x)|.
```

On `2≤x≤T`, the parity terms in that lemma have `|Ẽₐ(x)|<1200`. Indeed `log x<45`, the quadratic term is at most `45²/2`, the linear term is at most `2·45`, the constant term has modulus less than 2, and the decreasing power series has modulus less than 2. For the induced character, removing the extra prime-power terms costs at most `ω(N)(log x)²/2`. For each prime `p|N` the sum of `log(p)(log x−k log p)` over positive `k≤log(x)/log(p)` is bounded by the area of the triangle of base and height `log x`. Finally `ω(N)≤131072`. Adding these estimates gives the claimed uniform bound. In particular it holds down to `x=2` and applies to the modulus of a potentially complex sum.

## The prime weight and the integral

Write `u=log x`, `U=log T`, `y=e^u/T`, `g=(1−y)²`, and `F(u)=g/u` on `[log 2,U]`. Since `F(U)=F′(U)=0`, twice integrating its second derivative on `[v,U]` gives `F(v)=∫ᵁ_v (u−v) F″(u) du`. Applying this identity to each summand of a finite sum gives exactly

```
∑_{2≤m≤T} Λ(m) χ(m) (1−m/T)² / log m  =  ∫_{log 2}^U F″(u) S(e^u) du.
```

There is no integral at zero and no end term at `T`. The `1/log m` factor enters the kernel itself. The resulting coefficients on `m=p^k` are `1/k` times the squared weight. Derivatives here are with respect to `u`. We have `|g′|≤2y` and `|g″|=|−2y+4y²|≤2y`, so

```
|F″(u)| ≤ 2y/u + 4y/u² + 2/u³.
```

For `a=69/100<log 2`, `∫|F″(u)|du ≤ 2/a+5/a²`, using `∫y du≤1`. To bound the integral against `e^(u/2)`, split at `x=2^32`.

- Below the split, `y≤2^(−32)`, `u≥a` and `∫e^(u/2)du ≤ 2·2^16`. This gives `I_low = 2·2^16 [(2/a+4/a²)2^(−32)+2/a³]` as an upper bound.
- Above the split, `u≥b=22`. The integrals of `y e^(u/2)` and of `e^(u/2)` are at most `(2/3)√T` and `2√T`. This gives `I_high=√T[(2/3)(2/b+4/b²)+4/b³]`.

Consequently, the modulus of the prime-power sum is at most `120000(I_low+I_high)+140000000(2/a+5/a²)`. Removing all `k≥2` costs at most `2^32+62·2^22`, by counting all integers up to `T^(1/2)` for squares and all integers up to `T^(1/3)<2^22` for each `k=3,…,64`. Omitting 2 costs at most one. For each prime the actual normalized discrete weight is

```
w(p)/(3T²) = (1−p/T)² − (1−p/T)/T + 1/(3T²).
```

Its difference from the squared weight is less than `1/T` in modulus for all sampled primes. There are fewer than `T` terms, so the total change costs at most one. These bounds give the numerator estimate for the exact discrete measure.

## Denominator and ratio

The published explicit estimate `π(x)>x/log x` for `x≥17` implies the following bound by integration of the counting function. [Primary source, (3.5)](https://doi.org/10.1215/ijm/1255631807)

```
∑_{p<T} (1−p/T)² = (2/T) ∫₀ᵀ (1−t/T) π(t) dt
                 ≥ (2/(T log T)) ∫₁₇ᵀ (1−t/T)t dt
                 ≥ T/(3 log T) − 17²/(T log T).
```

There is no endpoint prime at `T`. Removing 2 and the primes dividing `N` costs at most `1+131072` since each weight is at most one. Changing to the exact normalized discrete weights costs at most another one. With `log T<45`, the denominator exceeds `T/135−131075`. It is positive, as required for conditioning on units.

The ratio is invariant under the factor `3T²`. The numerator is less than `34371574770471`, and the denominator exceeds `136642548694013751`. Thus the draft upper bound is smaller than `0.000254` throughout the specified range. All constants after the explicit formula and prime-count inequalities can be reproduced using rational arithmetic. [Arithmetic check](evidence/bias_arithmetic.py) · [Recorded output](evidence/bias_arithmetic.txt)
