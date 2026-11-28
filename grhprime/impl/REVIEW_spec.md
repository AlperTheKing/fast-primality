# Review of §2, specification v0

The procedure is one-sided. The two discriminant screens are exact on their stated domain. The old counting and transfer arguments apply to the discrete weighted prime law. The independently checked draft estimate gives `δ<0.000254` under the specified zero hypothesis, within the `0.0004` target. Reconciliation with the paper’s shared theorem document is pending. There is one wording error in §2.5. Uniform sampling on `[2,N−2]`, conditioned on being a unit, need not have zero character bias. Its claimed acceptance bounds nevertheless hold, for the reasons below.

## Sampling and the required analytic estimate

For `T = 2^64`, there are `(T−m)^3` triples of words with minimum at least `m`. Subtracting the count at `m+1` gives the exact integer weight

```
w(m) = (T−m)^3 − (T−m−1)^3 = 3(T−m)^2 − 3(T−m) + 1.
```

Rejection until the minimum is an odd prime normalizes these weights over exactly the odd primes below `T`. Each retry consumes three fresh words. Repeating a prime across successful draws is allowed. The argument assumes independent uniform words. A high-bit requirement or rounding a continuous density would change the law.

Write `G = (Z/NZ)*`, and extend its characters by zero on nonunits. The estimate required as stated in §2.5 is

```
D(N) = sum_{odd prime p<T, p∤N} w(p) > 0,
|sum_{odd prime p<T} w(p) χ(p)| / D(N) ≤ 0.0004.
```

It must hold for each nonprincipal character of `G`, including complex characters and characters induced from smaller conductors. The exponentiation checks alone only use characters in the corresponding subgroup annihilators and the quadratic sign character, but the stated supremum includes all nonprincipal characters. A primitive estimate must account for the primes dividing `N` on passage to their induced characters. The denominator is the weighted principal sum with those primes removed. The numerator and denominator must both exclude 2 and must concern primes without logarithmic weights or contributions of higher prime powers. A continuous quadratic smoothing or a sum over prime powers requires explicit conversion error bounds.

The target lemma covers every odd `2^64 < N < 2^131072`. For program correctness it suffices to prove it on surviving nonsquare composites routed to short witnesses and, for almost sure sampling termination, to have positive mass on retained draws for primes routed there. An odd input of exactly 131072 bits is still below the strict upper endpoint. No estimate on short bases is required above it. An earlier estimate for uniform primes between `2^127` and `2^128` establishes no numerical bound for this law. An independent draft using the logarithmically smoothed explicit formula gives `δ<0.000254` under the stated zero hypothesis. A second source-and-arithmetic review checked that derivation. The local numerical bounds below use the specification’s more conservative `0.0004`. [Draft estimate](REVIEW_bias.md) · [Independent cross-check](evidence/bias_review.md)

If a prime divides `N`, it is a proper factor. For the anchored procedures denote the masses of a factor, a negative-sign unit, and a passing subset of the negative-sign units by `q₀`, `q₋`, `q_E`. Repeating the positive-sign draws gives pass probability `q_E/(q₀+q₋) ≤ q_E/q₋`. The latter is the law conditioned on both being a unit and having negative sign. For a nonsquare `N` the sign `J` is a nonprincipal character, so under the hypothesized bias bound, `Pr(J=−1 | unit) ≥ (1−δ)/2`. For S7 a nonunit rejects immediately. Independence across rounds also holds when a round uses a variable number of draws, with fresh independent words for each retry.

## The screens and prime acceptance

An odd square `8N+1 = (2k+1)^2` gives `N=k(k+1)/2`. Halving the even factor leaves two integers greater than one for `N>3`. If `16N+9` is a square, its positive root is `3` or `5 mod 8`, hence is `8j±3`. Expanding gives `N=j(4j±3)`. Above `2^64` both factors exceed one. The identity needs no residue restriction on `N`, although §2.2 uses it only on `1 mod 8`. The small-input dispatch must precede all four screens, including trial division. In the probabilistic domain, every rejected small divisor is proper. In §2.1 the two verdicts use `composite` for a nonprime input of 1, and for nonpositive integers admitted by the CLI. In ordinary terminology these inputs are neither prime nor composite. Literal claims of compositeness therefore apply for `N≥2`.

For a prime, the usual field power criterion gives `a^((N−1)/2)=J(a)` for each nonzero base. For a retained base this is `−1`. In the quartic branch the two possible values of `a^((N−1)/4)` are the stored root and its negative. In the octic branch the four possibilities are exactly the odd powers of its first primitive eighth root. These tests and the strong test therefore accept every prime on a completed run.

## Uniform counts and transfer

Write `N=∏ pᵢ^eᵢ`, `N−1=2^s d`, `pᵢ−1=2^tᵢ uᵢ` with `d,uᵢ` odd, and `r` the number of distinct primes. All local unit groups are cyclic. The factorization is used for the proof only.

**S7.** Put `t=min tᵢ`. All strong liars lie in the subgroup `H={a : a^(2^(t−1)d) ∈ {1,−1}}`. A stage that reaches `−1` must do so before stage `t` upon reduction at a factor with minimal valuation. Lifting local cyclic factors and counting the two diagonal signs gives

```
[G:H] = 2^(r−1) ∏ 2^(tᵢ−t) pᵢ^(eᵢ−1) uᵢ/gcd(uᵢ,d).
```

For `r≥3` the index is at least four. For `r=2`, the only smaller possibility would be index two, with distinct primes `p,q` and both `p−1,q−1` dividing `N−1`. This forces `p−1 | q−1` and the reverse. For `r=1` a surviving composite has a repeated prime, giving index at least `p`. The subgroup indicator is the average of the characters trivial on `H`. Under the conditional unit law this bounds `Pr(H)` by `1/4+3δ/4`, which implies the stated `(1/4+δ)^7` bound for seven independent rounds.

**Phi4 and Phi8.** The first condition in either branch is `a^((N−1)/2)=−1`. It is impossible if some `tᵢ<s`. Otherwise define

```
D = ∏ pᵢ^(eᵢ−1) 2^(tᵢ−s) uᵢ/gcd(uᵢ,d),     A = 2^(1−r)/D.
```

At each prime power the displayed equation has `2^(s−1) gcd(uᵢ,d)` solutions. Their generator exponents have 2-adic valuation `tᵢ−s`. The local quadratic sign is negative exactly for `tᵢ=s`. Expansion of `N mod 2^(s+1)` shows that the sum of `eᵢ` over these indices is odd. Thus every solution has global sign `−1`. Dividing the size of the solution set by `|G|/2` gives first-pass probability `A` under uniform negative-sign units.

Write `h=2` for Phi4 and `h=4` for Phi8. On the first-pass set, the power `z=a^((N−1)/(2h))` can take all `h` primitive local roots at each factor, with equal fiber sizes. Indeed the local power map has image with 2-part of order at least `2h`. A fixed passing anchor selects exactly `h` of `h^r` global roots. The later pass probability is therefore `C=A h^(1−r)`.

For `r=1`, nonsquareness implies `e₁≥3`, giving `A=C≤1/25` after small-factor screening. For `r≥3`, `A≤1/4`, and `C≤1/16` or `1/64`, respectively. For `r=2` and a repeated factor, `D≥5`. For two distinct primes, parity forces exactly one valuation to equal `s`, so `D` is even. If `D=2` or `4`, the valuations must be `s,s+j` for `j=1` or `2` and both odd parts must divide `d`. Reduction of `N−1` modulo each odd part shows each divides the other. Thus `q=2^j(p−1)+1`. The `j=1` case yields `8N+1=(4p−1)^2`, while `j=2` yields `16N+9=(8p−3)^2`. The screens give `D≥4` for squarefree Phi4 semiprimes and `D≥6` for squarefree Phi8 semiprimes. These inequalities recover the (slightly looser) bounds in §2.5. The algebra above only needs the remaining prime factors to be at least 5. The claim in §2.2 that the proofs need trial division through 97 is unnecessarily strong for these counting bounds. Checking through 997 is sound and implements the specified screen.

**Transfer.** The first-pass set is a power-map fiber. For a fixed successful anchor `z₁`, the subsequent target is the coset `z₁⟨z₁²⟩` and its nonempty inverse image is also a single coset of a subgroup of `G`. Each pass set lies wholly in `J=−1`. For one such coset of uniform whole-group density `b`, expand its indicator in characters. Its `1/b` nonzero coefficients have magnitude `b`, with principal and `J` coefficients `b` and `−b`. For the conditional unit law `ν` this gives

```
ν(E) ≤ b(1−Eν[J])+(1−2b)δ,
ν(E | J=−1) ≤ x+2(1−x)δ/(1−δ),    x=2b.
```

At the target value of δ, the slope `(1−3δ)/(1−δ)` is positive, so upper bounds on `x` can be substituted. The inequality is uniform in the observed anchor, so the products of the initial and subsequent bounds follow, even if the anchor itself is unevenly distributed. Scheduling independent draws concurrently leaves the acceptance event unchanged.

**Wide endpoints.** The actual unit law is uniform on `G` with `±1` removed. An even nonprincipal character has conditional mean `−2/(|G|−2)`, in general nonzero. On both anchored branches `J(±1)=+1`; the retained law conditional on a unit is exactly uniform on the negative half. For S7, `±1∈H`, hence conditioning away both endpoints can only decrease `Pr(H)`. Nonunits reject on all branches. The same uniform S7 upper bound applies to `mr7` on each surviving odd composite, and direct strong-liar bounds apply to the baseline when screens are omitted.

| Procedure | Wide upper bound | Short upper bound if δ ≤ 0.0004, rounded up |
|---|---:|---:|
| S7 | 0.00006103515625 | 0.000061722041 |
| Phi4 | 0.00006103515625 | 0.000063411680 |
| Phi8, one distinct factor | 0.000064 | 0.000067759165 |
| Phi8, two distinct factors | 0.0000625 | 0.000066941171 |
| Phi8, at least three distinct factors | 0.00006103515625 | 0.000067506819 |

All three short procedures meet `7×10⁻⁵` under the stated bias hypothesis. Finite random verdict counts and timing experiments cannot establish that hypothesis.
