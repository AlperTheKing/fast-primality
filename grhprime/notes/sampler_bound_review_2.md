# Bias lemma for the base law μ: referee report 2 (numbers and attacks)

Date: 27 Nov 2026. Reviewed: `notes/sampler_bound_A.md` (derivation A) and `notes/sampler_bound_B.md` (derivation B),
against SPEC sections 1 and 2. All my code is in `notes/sampler_review_2/` and was written from the statements
in the two notes; nothing was imported or copied from `sampler_bound_A_check.py` or `sampler_bound_B_check.py`.

## 0. Verdict

**Both lemmas are confirmed as stated, with their constants.** I tried to refute them step by step and by
experiment and did not succeed.

* Every proof step of A and of B was re-derived by hand (section 2). No step fails. One displayed digit in A is
  wrong and harmless (section 8).
* Every constant of both notes was recomputed with my own script at 50 digits, the integrals by direct
  quadrature in t = log u instead of li: all printed digits agree (section 3). Both tables for T = 2^64 and all
  four thresholds are reproduced (section 4).
* Attack experiment with my own code (section 5): 674 835 518 character sums at T' = 2^16, 2^18, 2^20, 2^22,
  2^24 and at the primes T' = 65537 and 1000003; every nonprincipal character of about 1 580 (T' = 2^24) to
  6 080 (T' = 2^16) moduli per T' (all q' up to 1500..6000, prime powers, primorials, moduli above T'), plus an
  adversarial family of imprimitive characters and 1500 real characters of conductor near 2^61. **No violation.** Largest ratio
  true bias / claimed bound:

  | form of the bound | A | B |
  |---|---:|---:|
  | in terms of q' and T' only (A (2.2), B Corollary B1) | 0.3781 | 0.3856 |
  | Lemma with conductor, parity, ω; moduli not chosen adversarially | 0.3811 | 0.3913 |
  | Lemma with conductor, parity, ω; adversarial imprimitive family F3 | **0.8645** | **0.8449** |

  The value 0.86 is reached where the bound is dominated by its term 3ωT², which is sharp by construction;
  it shows that items 5 and 7 (primes dividing q, denominator) are handled without hidden slack, not that the
  zero-sum term is nearly attained.
* Sharper statements implied by the same proofs were attacked too (section 6): with the exact value of
  Re L′/L(σ,χ) in place of its majorant the ratio rises to 0.43 (A) and 0.66 (B); with true denominators and
  exact lower-order terms to 0.72 and 0.76; with the true zero sums computed from 13 sets of zeros (FLINT) the
  pointwise bounds reach 0.74 (A, Corollary 8) and **0.91** (B, Corollary 4.2), the integrated bounds 0.61
  (A, Proposition 9) and 0.68 (B, Proposition 6.1). None exceeds 1. The identities behind the bounds hold to
  10⁻¹⁰ (the two log-removal identities) and to between 10⁻⁷ and 10⁻³ of the natural scale (explicit formulas
  and zero-sum identity, limited by the truncation of the zero sums).
* Scaling (section 7): for q ≤ T' the true worst bias over all characters modulo q is, to good accuracy,
  (0.86·log q + 0.3)/√T' at every T' tested; the claimed shape (a·log q + c)/√T is therefore the right one
  there, and at T = 2^64, q ≈ T the two bounds should be within a factor of about 1.8 to 2 of the truth
  (heuristic extrapolation). For q far above T the true bias grows only like √(log T·log q)/√T; at the top of
  the program's domain the bounds are roughly 45 to 50 times larger than the expected truth. They are
  correct there, just not tight.

**Which statement to use.** Corollary B2/B3 for the program domain (smaller slope), with Corollary A as an
independent confirmation obtained by a different kernel, a different explicit formula and a different
treatment of the denominator:

    T = 2^64, χ nonprincipal modulo q, GRH for L(s,χ*):
        b(χ) ≤ (1.3023·log q + 10.9)/2^32    for log q ≤ 2^25·log 2        (B)
        b(χ) ≤ (1.465·log q + 8.1)/2^32      for every q ≥ 3               (A)
    hence for odd N, 2^64 < N < 2^131072:   δ(N) < 2.7551·10⁻⁵  (B),   δ(N) ≤ 3.0992·10⁻⁵  (A).

The target δ(N) ≤ 4·10⁻⁴ of SPEC 2.5 holds with a factor 14.5 (B) or 12.9 (A) to spare. If the paper wants one
number that both derivations support independently, it is δ(N) ≤ 3.1·10⁻⁵. The exact statement I would sign
is in section 10.

## 1. What was run

| file in `notes/sampler_review_2/` | purpose | CPU / wall on this machine |
|---|---|---|
| `r2_constants.py` → `r2_constants.out` | all constants, both T = 2^64 tables, thresholds (mpmath, 50 digits) | 12 s / 90 s |
| `r2_attack.py` → `r2_attack_T{16,18,20,22,24,65537,1000003}.out` | attack experiment, families F1 to F4 | 15 to 80 s wall each |
| `r2_small_moduli.py` → `r2_small_moduli.out`, `r2_tables.py` → `r2_tables.out` | moduli below 100; fits of the scaling ladders | seconds |
| `r2_crosscheck.py` → `r2_crosscheck.out` | reproduces the individual values quoted in A and B; family F5 | 75 s / 10 min |
| `r2_sharp.py` → `r2_sharp_part1.out`, `r2_sharp_T{16,20,24}.out` | log-removal identities with real data (`part1`); levels 2 and 3 | 20 s CPU / 2 min wall each |
| `r2_zeros.c`, `run_zeros.sh` → `zeros/z_q_m.txt` | zeros and special values of 13 L-functions with FLINT 3.5.0 (Arb); the binary is built by the script | 0.5 to 2.5 min CPU each |
| `r2_zero_checks.py` → `r2_zero_checks.out` | identities and bounds against those zeros | 6 s / 45 s |
| `r2_heuristic.py` → `r2_heuristic.out` | heuristic model for the size of the true bias (not a proof) | seconds |

Machine load average was 115 to 160 throughout; every process is single-threaded. Cut short or reduced:
the zero computation for conductor 1009 was dropped and the one for 163 limited to |γ| ≤ 100 (too slow under
the load); levels 2 and 3 were run for T' = 2^16, 2^20, 2^24 and prime moduli up to 3 150 001 only; at
T' = 2^24 the family "all moduli" stops at q' = 1500. For about two minutes seven of my single-threaded
processes ran at once (the limit is four); I stopped three of them and reran them later. All `.out` files in
the folder were produced by the final versions of the scripts (the five power-of-two attack runs were repeated
after the last edit and are identical to the first runs).

The self-tests of my character code do not use characters to test characters: for q ≤ 60 the multiset
{|N(χ)|} from the FFT is compared with the eigenvalue moduli of the matrix M[s,t] = v[t·s⁻¹] (regular
representation), and for 70 moduli up to 144 the conductor and parity assigned to every character are
compared with their definitions.

## 2. Step-by-step verdicts

"Hand" means I redid the algebra myself. Numerical evidence is listed where it exists; details in sections 3
to 6.

### 2.1 Derivation A

| step | content | verdict | evidence |
|---|---|---|---|
| 1 | W(u), (W1) to (W3) | correct | hand |
| 4.1 | imprimitive χ, primes dividing q; N(χ) = N* − Σ_{p∈P_q} χ*(p)W(p), D = Z − W_q | correct | hand; F1, F2 (67 million sums for imprimitive characters), F3 |
| 4.2 | prime powers, p = 2, the term m = T; Π₂(T) < P(T) | correct | hand; Π₂ ≤ P checked exactly at seven T'; runs at prime T' (the term [T prime] is then present) |
| 4.3 | two partial summations (4.4); g(T) = 1/L, 0 < g′(T) < 3/L, −g′(2) < 3T²/(2 log²2), g″ > 0 | correct; one digit slip (section 8) | hand; (4.4) verified with real data at T = 2^16 for four characters, relative error ≤ 1.1·10⁻¹⁰; min g″ = 0.54 on a grid |
| 4.4 | explicit formula for ψ₁ (Proposition 4), Lemma 5, Corollary 6 | correct | all residues redone by hand, both parities, both double poles; the published Lemma 2.1 (Dudek, Grenié, Molteni) read in arXiv:1606.08616v2, pages 3 and 4: statement and residues agree with the note; against zeros: section 6.3 |
| 4.5 | zero sum (Proposition 7): identity (4.8), kernel inequality, σ₀ | correct | hand; (4.8) holds to 1.5·10⁻⁶ .. 6.9·10⁻⁵ for 13 characters; C_χ ≤ (4.6) ≤ C(f,a) for all 13; level 2 |
| 4.6 | pointwise bound (Corollary 8) | correct | hand; with the true C_χ: largest ratio 0.744 over all integers n ≤ 2^22, 13 characters |
| 4.7 | integration against g″ (Proposition 9); constants 36.04 and 26.62 | correct | hand; constants recomputed (36.0340864 + 0.0021298, 25.5166398 + 0.0001198 + 1.0995388); with the true C_χ: largest \|N_Λ\|/bound 0.607 over 1601 integers T in [2^16, 2^24] |
| 4.8 | denominator Z ≥ Z₀(T) | correct | hand; Z₀/Z = 0.8945 .. 0.9318 at the T' tested; Rosser–Schoenfeld (3.5) for all real x in [17, 2^24 − 1) |
| 4.9, 5 | assembly, T = 2^64, Corollary A for every q ≥ 3 | correct | section 3 and 4; the two cases log q ≤ 2.94·10⁹ and log q > 2.932·10⁹ overlap and both are verified |
| 6 | places where GRH is used | correct and complete | (4.8), Lemma 5, Corollary 6, 4.7, 4.8 are unconditional; GRH enters only in Proposition 7 (twice) and Corollary 8 |

### 2.2 Derivation B

| step | content | verdict | evidence |
|---|---|---|---|
| 2.1, 2.2 | discrete weight, p = 2, primes dividing 2q; (2.1) | correct | hand (both parities of T); runs at odd T' |
| 2.3 | denominator, D ≥ Den(ω(2q),T) | correct | hand; Den₀/D₀ = 0.8242 .. 0.8837 at the T' tested |
| 2.4 | prime powers, PP(T) | correct | hand |
| 3 | Taylor kernel (Lemma 3.1), moments (3.2), J(T) (3.3) | correct | h‴ recomputed by hand; Lemma 3.1 verified with real data at T = 2^16, relative error ≤ 5.2·10⁻¹⁰; moments to 10⁻³¹; the two expressions for J(2^64) agree to 10⁻²⁵ |
| 4 | explicit formula (4.1) by termwise integration of the partial fractions | correct | hand, including the majorant of Step 4 (it needs Σ\|ρ\|^(−3/2) < ∞, which holds) and Step 5; against zeros: section 6.3 |
| 4.2 | Corollary 4.2 | correct | with the true Z₃, Z₂: largest LHS/RHS 0.9065 over all integers n ≤ 2^22 |
| 5 | Lemma 5.1, kernel constants (5.2), Corollary 5.3 | correct | five polynomial identities expanded by hand; suprema on a grid equal κ to 12 digits; Z₃ ≤ sharp ≤ A₃ and Z₂ ≤ sharp ≤ A₂ for all 13 characters, Z₃/sharp up to 0.90 |
| 6 | Proposition 6.1 including the trivial zeros (all case distinctions) | correct | hand; with the true Z₃, Z₂: largest \|S_Λ\|/bound 0.679 over 1601 integers T |
| 7 | J ≤ J*, PP ≤ PP*, Corollary B2 | correct | hand (b₀, b₁, b₂ also by quadrature); J ≤ J* and PP ≤ PP* at the seven T' of the experiment, J ≤ J* also at 2^64; grid of 4001 values of log q: max δ*/δ_lin = 0.99995 |
| 8 | table and thresholds | correct | section 4 |
| 0, 1 | where GRH is used (Corollaries 4.2 and 5.3 only) | correct and complete | Proposition 4.1 and Lemma 5.1 are unconditional |

### 2.3 Do A and B agree?

They are two different upper bounds, not two values of one quantity, so they need not coincide. They are
consistent: the same weight integral appears in both (I(T)·L/(3.2·T^(5/2)) = 1.077498319 in A,
J(T)·λ/T^(5/2) = 1.077498456 in B at T = 2^64; the difference 1.4·10⁻⁷ is the lower-end term of J and the
discrete correction of W). A loses the factor 1/|ρ+2| by estimating ψ₁ pointwise, B keeps it; A keeps the
weight 1/log u in the denominator, B replaces it by 1/log T. Net effect: slope 1.465 against 1.3023, constant
8.1 against 10.9; B's linear bound is the smaller one for log q > 17.3, hence on the whole program domain.
At small T' neither dominates: for T' ≤ 2^22 the q-only bound of B is the smaller one for small q' and that
of A for q' above roughly 10³ to 10⁴; at T' = 2^24 B is the smaller one over the whole ladder.

## 3. Constants recomputed (`r2_constants.out`)

mpmath, 50 digits. −ζ′/ζ by two methods (derivative of ζ; numerical derivative of log ζ; plus a crude prime
sum as a sanity check). I, Z₀ and J by quadrature in t = log u on unit pieces, then compared with the closed
forms through Ei.

| quantity | mine | note |
|---|---|---|
| σ₀, ℓ₀ = −ζ′/ζ(σ₀), ℓ = −ζ′/ζ(2) | 1.36602540378444, 2.21720754048746, 0.569960993094533 | 1.3660254038, 2.2172075405, 0.5699609931 |
| ψ(σ₀/2), ψ((σ₀+1)/2) | −1.269116517, −0.3107851553 | −1.2691165, −0.3107852 |
| c₀, c₁ (A, Prop. 7) | 1.16657587, 1.71986874 | 1.1665759, 1.7198688 (Lemma uses 1.7199) |
| boundary constants at u = 2 (A, 4.7) | 36.0340864, 25.51663979; −3 log log 2 = 1.099538762 | 36.03409, 25.51664, 1.09954 |
| I(2^64), I·L/T^(5/2) | 1.13595323022·10⁴⁷, 3.4479946211 | 1.135953230·10⁴⁷, 3.4479946211 |
| Z₀(2^64), Z₀·L/T³ | 1.44236167033·10⁵⁶, 1.0193432241 | 1.442361670·10⁵⁶, 1.0193432241 |
| P·L/√T, M·L/T^(5/2), R·L/T^(5/2) | 1.26384435, 2.58599634, 3.79153349 | 1.2638444, 2.5859963, 3.7915335 |
| a, c of Corollary A | 1.46469381, 8.0828404 | 1.4646938, 8.0828404 |
| c_H2, c_H1, c_H0 (B) | 2.021732599, 3.062417089, 3.494245831 | 2.02173259, 3.06241708, 3.49424583 |
| −ζ′/ζ at 5/4, 3/2 | 3.466654481, 1.505235356 | 3.46665448, 1.50523535 |
| A₃ constants, odd | 1.08001728, 0.436876611, 0.0126728297 | 1.0800173, 0.4368767, 0.0126729 |
| A₂ constants, odd | 1.09219153, 0.0316820743 | 1.0921916, 0.0316821 |
| A₃ constants, even | 0.867174062, 0.207967986, −0.232809426 | 0.8671741, 0.2079680, −0.2328094 |
| A₂ constants, even | 0.519919964, −0.582023565 | 0.5199200, −0.5820235 |
| c_BDY, c₁, c₂, c₃ | 13.22322155, 6.065197796, 30.15272625, 5.974751472 | ≤ 13.2233, 6.0652, 30.1528, 5.9748 |
| J/(T^(5/2)/λ), J*/(T^(5/2)/λ), PP*/(T^(5/2)/λ) at 2^64 | 1.0774984557, 1.0851974706, 1.266228489 | 1.07749846, 1.08519748, 1.26622849 |
| V₀ at 2^64 | 6.5809097 | ≤ 6.5810 |
| a₀, c₀ of Corollary B2 | 1.30223721333, 10.8308784 | 1.30223721331, 10.8308783203 |
| density constants | 0.536591, 0.17598828 | 0.5366, 0.17599 |

Every rounded constant of the notes is a rounding in the safe direction of my value. The only difference in a
last digit is c₀ of B (10.8308784 against 10.8308783): I fed in the 7-digit upper roundings printed in the note
(1.0800173 and so on), the note's script the unrounded values; 6·1.0852·1.7·10⁻⁸ = 1.1·10⁻⁷ explains it. Both
are below 10.9.

The kernel inequalities were also checked on a grid of 2·10⁶ values of γ in [0, 200]: sup (3/4+γ²)/|ρ(ρ+1)| = 1
(A); sup of (t²+γ²)/(t·|ρ(ρ+1)(ρ+2)|) = 0.4, 0.5333…, 0.8 at t = 3/4, 1, 3/2 and of (t²+γ²)/(t·|ρ(ρ+1)|)
= 1.3333…, 2 at t = 1, 3/2 (B), all attained at γ = 0.

## 4. The tables for T = 2^64 (`r2_constants.out`)

Recomputed from the Lemmas, not from the Corollaries. All entries of both notes agree with mine to the printed
digits (relative difference below 2·10⁻⁶).

| log₂ q | log q | A: Lemma A (2.2) | A: (1.465 log q + 8.1)/2^32 | B: δ_lin | B: δ* | B: δ_int |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 709.7827129 | 2.439360·10⁻⁷ | 2.439906·10⁻⁷ | 2.177549·10⁻⁷ | 2.177284·10⁻⁷ | 2.161900·10⁻⁷ |
| 4096 | 2839.130852 | 9.700982·10⁻⁷ | 9.703046·10⁻⁷ | 8.634059·10⁻⁷ | 8.633483·10⁻⁷ | 8.572295·10⁻⁷ |
| 16384 | 11356.52341 | 3.874747·10⁻⁶ | 3.875561·10⁻⁶ | 3.446010·10⁻⁶ | 3.445828·10⁻⁶ | 3.421388·10⁻⁶ |
| 65536 | 45426.09363 | 1.549334·10⁻⁵ | 1.549659·10⁻⁵ | 1.377643·10⁻⁵ | 1.377575·10⁻⁵ | 1.367802·10⁻⁵ |
| 131072 | 90852.18725 | 3.098480·10⁻⁵ | 3.099128·10⁻⁵ | 2.755032·10⁻⁵ | 2.754897·10⁻⁵ | 2.735353·10⁻⁵ |
| 2^20 | 726817.498 | 2.478653·10⁻⁴ | 2.479171·10⁻⁴ | 2.203848·10⁻⁴ | 2.203741·10⁻⁴ | 2.188107·10⁻⁴ |
| 2^24 | 11629079.97 | 3.965816·10⁻³ | 3.966645·10⁻³ | 3.526118·10⁻³ | 3.525948·10⁻³ | 3.500933·10⁻³ |

In every row Lemma ≤ Corollary (A) and δ_int ≤ δ* ≤ δ_lin (B).

Largest log q with the bound below a threshold:

| threshold | A, Lemma A | A, Corollary A | B, δ_lin | B, δ* | B, δ_int |
|---|---:|---:|---:|---:|---:|
| 4·10⁻⁴ | 1 172 926.95 (log₂ q = 1 692 175.9) | 1 172 681.79 (1 691 822.2) | 1 319 186.07 (1 903 183.2) | 1 319 249.73 | 1 328 676.16 (1 916 874.5) |
| 5·10⁻³ | 14 661 650.27 (21 152 290.1) | 14 658 585.93 (21 147 869.2) | 16 489 922.12 (23 789 928.9) | 16 490 717.23 | 16 608 547.84 (23 961 069.6) |

On the program domain (log q < 131072·log 2 = 90852.18725): A 3.0984804·10⁻⁵ (Lemma), 3.0991285·10⁻⁵
(Corollary), margin 12.91; B 2.7550315·10⁻⁵ (linear), 2.7548971·10⁻⁵ (δ*), margin 14.52. The task text says
"about 90852.5" for 131072·log 2; the correct value is 90852.19 (B already noted this).

## 5. Attack experiment (`r2_attack.py`)

For a modulus q the class sums v[r] = Σ w(p) over odd primes p < T', p ≡ r (mod q), are transformed over the
group (Z/q)^*; classes with gcd(r,q) > 1 contain only primes dividing q, so the restriction to units is the
conditioning on p ∤ q. Conductor and parity of each character are computed from its index. Five forms of
the bounds are evaluated for each character: A (2.1) (conductor, parity, ω = number of odd primes < T'
dividing q), A (2.2) (q and ω), Lemma B (conductor, parity, ω(2q), J by quadrature, PP exact), Corollary B1
(q only), Corollary B1 with the closed forms J*, PP*.

Families. F1: every q' from 3 to 6000 (T' = 2^16), 5000 (2^18), 4000 (2^20), 2500 (2^22), 1500 (2^24 and the two
prime T'). F2: 56 special moduli: primes just above 2^10 .. 2^23; 3^7 .. 3^13, 5^5 .. 5^9, 7^5, 7^7, 11^4, 11^6, 13^5,
17^4, 101², 101³, 1009²; 2^12 .. 2^22; the primorials 2310 .. 9699690 and their odd parts; 21600, 907200, 720720,
675675; and a few products with large primes. F4: 26 to 30 primes q' from 5 to 16 796 161 (ladder for the
scaling, up to 256·T' at T' = 2^16). F3 and F5: below.

| T' | character sums F1+F2+F4 | A (2.1) | A (2.2) | B Lemma | B Cor. B1 | B1 with J*, PP* | F3: A (2.1) | F3: B Lemma |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2^16 | 91 656 576 | 0.2492 | 0.2492 | 0.2174 | 0.2125 | 0.1212 | 0.5917 | 0.6194 |
| 65537 (prime) | 81 402 094 | 0.2415 | 0.2415 | 0.2152 | 0.2106 | 0.1197 | 0.5917 | 0.6194 |
| 2^18 | 93 011 886 | 0.2773 | 0.2770 | 0.2544 | 0.2499 | 0.1399 | 0.6972 | 0.7102 |
| 1000003 (prime) | 92 357 558 | 0.3270 | 0.3270 | 0.3116 | 0.3074 | 0.1773 | 0.7716 | 0.7712 |
| 2^20 | 109 033 038 | 0.3278 | 0.3278 | 0.3129 | 0.3087 | 0.1782 | 0.7738 | 0.7730 |
| 2^22 | 105 479 746 | 0.3499 | 0.3499 | 0.3485 | 0.3457 | 0.2056 | 0.8267 | 0.8146 |
| 2^24 | 101 894 620 | 0.3811 | 0.3781 | 0.3913 | 0.3856 | 0.2432 | 0.8645 | 0.8449 |

Where the maxima sit (F1+F2+F4):

* T' = 2^16: q' = 2787 = 3·929, the odd real primitive character, b = 3.830388·10⁻² (bounds 0.15372 and 0.17622).
* T' = 2^18: A at q' = 2^20, an odd character of conductor 2^16, b = 2.183967·10⁻²; B at q' = 4099.
* T' = 2^20: q' = 2 097 169 (prime, twice T'), odd, b = 1.363555·10⁻².
* T' = 2^22: q' = 524 309 (prime), odd, b = 6.203642·10⁻³.
* T' = 2^24: Lemma forms at q' = 2 097 169, even, b = 3.234286·10⁻³ (bounds 8.485782·10⁻³ and 8.265995·10⁻³);
  q-only forms at q' = 16 796 161, max b = 3.700313·10⁻³ (bounds 9.787422·10⁻³ and 9.596722·10⁻³).

By type of character or modulus (largest ratios, A (2.1) / Lemma B):

* imprimitive characters only: 0.3671 / 0.3747 (T' = 2^24, q' = 3^13, conductor 3^11);
* real characters only: 0.3252 / 0.3682 (T' = 2^24, q' = 1175, conductor 235, odd);
* moduli below 100 (`r2_small_moduli.out`): 0.2382 / 0.3167 at T' = 2^24 (q' = 59; q' = 55 with conductor 5);
  at T' = 2^16: 0.1684 / 0.1866;
* moduli above T': in the ladder F4 at T' = 2^16 the largest ratio for q' > T' is 0.2272 / 0.1882
  (q' = 8 408 401 = 128·T'), against 0.2068 / 0.1727 at q' = 65537; the ratio no longer grows with q' beyond
  q' ≈ T' (section 7).

`r2_crosscheck.out` recomputes, with my code, 14 individual values quoted in the two notes (true bias and bound
at the reported maxima, among them A's 0.3314 at T' = 2^24, q' = 20011 and B's 0.3897 at T' = 2^26,
q' = 4 194 319): all agree to the printed digits. So the two authors' experiments and mine measure the same
quantities.

**F3, adversarial imprimitive characters.** Take a primitive χ* of small conductor f and q = f·p₁⋯p_k, where
p₁ < p₂ < … are the smallest primes on which χ* takes the value pointing against N* = Σ χ*(p)W(p). Removing
them moves N(χ) away from 0 by Σ W(p_i) and lowers D by the same amount. χ is a nonprincipal character
modulo q of conductor f, so (2.1) and Lemma B apply with ω = k + (number of primes of f), while log q is
enormous, so the q-only forms are far above 1 and say nothing. For f in {3, 4, 5, 7, 8, 11, 12, 13, 15, 16, 24, 29,
60, 101, 163, 1009} and every k: the ratio stays below 1 and reaches 0.8645 (A) at T' = 2^24, f = 5 (even),
k = 20 809 (primes up to 501 511; b = 5.66089·10⁻², bound 6.54814·10⁻²) and 0.8449 (B) at k = 12 316. Restricted
to the range where the bound is at most three times its value at k = 0 the maxima are 0.68 and 0.69. As T
grows the ratio obtainable in this family approaches Z₀/Z (A) and Den₀/D₀ (B), about 0.98 and 0.96 at
T = 2^64: in the variable ω both lemmas are essentially sharp. For the application ω(N) ≤ 82 697 and the term
3ωT²/Z₀ is below 6·10⁻¹³.

**F5, conductors far above T'.** 1500 real characters (p/q), q prime ≡ 1 (mod 4) near 2^61, T' = 2^16
(log q = 42.3 = 3.8·log T'): N/D has mean −0.0004 and standard deviation 0.01599 (independent random signs
would give 0 ± 0.0004 and 0.01626); max b = 0.0504 against bounds 0.5135 (A) and 0.6292 (B): ratio 0.098 and
0.080. In this regime, which is the regime of the application (q = N > T), the bounds are loose (section 7).

## 6. Sharper tests of the proofs

### 6.1 The two devices that remove log p, with real data (`r2_sharp.py part1`)

At T = 2^16, for χ₋₃, the odd character modulo 5 with χ(2) = i, χ₅ and the cubic character modulo 7, the
directly computed N_Λ and S_Λ are compared with the right sides of A (4.4) and B Lemma 3.1, the integrals by
8-point Gauss–Legendre on each unit interval (ψ₁ is linear and Ψ₂ quadratic there): relative errors between
1.4·10⁻¹¹ and 5.2·10⁻¹⁰. This confirms both identities with all boundary terms, in particular that nothing is
lost at u = T or at u = 2.

### 6.2 Levels 2 and 3 (`r2_sharp_T*.out`)

Prime moduli 5 ≤ q ≤ 3 150 001 (32 moduli, 10 485 772 characters per T'). Re L′/L(σ,χ) for all χ modulo q from
Hurwitz zeta values and one FFT (checked against mpmath and against the FLINT values for q = 5). Level 2
replaces the majorant −ζ′/ζ(σ) by the exact Re L′/L(σ,χ) in A (4.6) and in B Lemma 5.1. Level 3 also uses the
true D, the exact prime-power sums and the exact boundary quantities ((4.12) of A; H(1), H′(1), h″(2) of B).
These are consequences of the same proofs; an error hidden by the slack of the majorant would show here.

| T' | A level 1 | A level 2 | A level 3 | B level 1 | B level 2 | B level 3 |
|---|---:|---:|---:|---:|---:|---:|
| 2^16 | 0.2225 | 0.2705 | 0.4544 | 0.1855 | 0.3829 | 0.5115 |
| 2^20 | 0.3089 | 0.3671 | 0.6208 | 0.2952 | 0.5507 | 0.6711 |
| 2^24 | 0.3543 | 0.4270 | 0.7197 | 0.3626 | 0.6618 | 0.7625 |

The level 2 and 3 maxima of B and the level 3 maximum of A are at q = 5 (the even real character, whose bias
is the prime-square bias; this tests items 1 and 6). For large q (q = 1 584 001, T' = 2^24) the values are
0.3543, 0.4270, 0.5163 (A) and 0.3626, 0.4979, 0.5640 (B). Positivity of Σ Re 1/(σ−ρ) = ½log(q/π) + ½ψ + Re L′/L
was asserted for every character and every σ and never failed.

### 6.3 Against actual zeros (`r2_zero_checks.out`)

Zeros by sign changes of the Hardy Z-function in FLINT (grid 0.02, bisection), 13 primitive characters; the
number of zeros found agrees with the main term of the counting formula within 2 in every case. L′/L at
σ = 5/4, σ₀, 3/2, 2 and the Taylor jets of L at s = 0 and s = −1 come from `acb_dirichlet_l_jet`. Tails beyond
the height H are estimated with the density (1/π)·log(qγ/2π).

| q | order | parity | zeros, \|γ\| ≤ H | (4.8) = L. 5.1: max rel. diff. | EF ψ₁: max \|diff\|/u^1.5 | EF Ψ₂: max \|diff\|/x^2.5 | C_χ = Z₂ ≤ sharp ≤ C(f,a) | Z₃ ≤ sharp ≤ A₃ | pointwise: A Cor. 8; B Cor. 4.2 | integrated: A Prop. 9; B Prop. 6.1 |
|---:|---:|---:|---:|---:|---:|---:|---|---|---|---|
| 3 | 2 | odd | 890, 600 | 5.0·10⁻⁶ | 8.2·10⁻⁵ | 2.9·10⁻⁷ | 0.1126, 0.1129, 2.354 | 0.00693, 0.0339, 0.452 | 0.401; 0.895 | 0.084; 0.255 |
| 4 | 2 | odd | 946, 600 | 2.3·10⁻⁵ | 7.6·10⁻⁵ | 4.2·10⁻⁷ | 0.1538, 0.1547, 2.520 | 0.01284, 0.0465, 0.567 | 0.543; 0.876 | 0.118; 0.386 |
| 5 | 4 | odd | 988, 600 | 9.1·10⁻⁶ | 8.3·10⁻⁵ | 2.4·10⁻⁷ | 0.1990, 0.2010, 2.649 | 0.02149, 0.0605, 0.656 | 0.499; 0.836 | 0.146; 0.433 |
| 5 | 2 | even | 986, 600 | 1.6·10⁻⁵ | 1.0·10⁻⁴ | 3.3·10⁻⁷ | 0.1552, 0.1559, 2.096 | 0.01162, 0.0468, 0.411 | 0.627; 0.868 | 0.221; 0.459 |
| 7 | 3 | even | 1051, 600 | 1.6·10⁻⁶ | 9.5·10⁻⁵ | 2.8·10⁻⁷ | 0.2137, 0.2156, 2.290 | 0.02168, 0.0649, 0.546 | 0.529; 0.818 | 0.181; 0.392 |
| 7 | 6 | odd | 1052, 600 | 3.5·10⁻⁶ | 9.9·10⁻⁵ | 2.9·10⁻⁷ | 0.3175, 0.3268, 2.843 | 0.05315, 0.0993, 0.791 | 0.600; 0.878 | 0.234; 0.507 |
| 8 | 2 | odd | 1076, 600 | 1.1·10⁻⁵ | 9.6·10⁻⁵ | 1.9·10⁻⁷ | 0.3044, 0.3099, 2.920 | 0.04345, 0.0936, 0.844 | 0.602; 0.907 | 0.183; 0.440 |
| 8 | 2 | even | 1076, 600 | 7.6·10⁻⁶ | 1.8·10⁻⁴ | 2.1·10⁻⁷ | 0.2313, 0.2333, 2.367 | 0.02389, 0.0702, 0.599 | 0.596; 0.851 | 0.184; 0.498 |
| 11 | 10 | odd | 707, 400 | 1.5·10⁻⁶ | 1.7·10⁻⁴ | 6.8·10⁻⁷ | 0.3578, 0.3644, 3.104 | 0.05255, 0.1102, 0.972 | 0.545; 0.840 | 0.191; 0.460 |
| 13 | 12 | odd | 728, 400 | 5.5·10⁻⁶ | 1.9·10⁻⁴ | 5.9·10⁻⁷ | 0.4324, 0.4454, 3.201 | 0.07499, 0.1354, 1.039 | 0.644; 0.880 | 0.206; 0.417 |
| 13 | 6 | even | 728, 400 | 2.9·10⁻⁶ | 1.3·10⁻⁴ | 6.5·10⁻⁷ | 0.3257, 0.3301, 2.647 | 0.04174, 0.0996, 0.793 | 0.574; 0.805 | 0.152; 0.371 |
| 101 | 100 | odd | 250, 120 | 6.9·10⁻⁵ | 8.8·10⁻⁴ | 1.3·10⁻⁵ | 1.2077, 1.2935, 4.384 | 0.29981, 0.4046, 1.668 | 0.598; 0.791 | 0.336; 0.514 |
| 163 | 2 | odd | 218, 100 | 4.0·10⁻⁵ | 1.4·10⁻³ | 2.6·10⁻⁵ | 3.2308, 3.3350, 4.661 | 1.11777, 1.2396, 1.795 | 0.744; 0.687 | 0.607; 0.679 |

Reading of the columns.

* **(4.8) of A = Lemma 5.1 of B**: Σ_ρ Re 1/(σ−ρ) = ½log(f/π) + ½ψ((σ+a)/2) + Re L′/L(σ,χ), at four values of σ.
  This identity carries the whole dependence on the conductor. It holds to between 1.5·10⁻⁶ and 6.9·10⁻⁵
  (the accuracy of the tail estimate) for conductors from 3 to 163, where ½log(f/π) varies from −0.02 to 1.97.
  With the logarithmic derivatives taken from FLINT this is independent of mpmath and of both notes.
* **Explicit formulas** at u = x = 97.3, 1234.5, 30011.7, 4·10⁵, 3.3·10⁶, 1.6·10⁷, zero sums truncated at H.
  A's Proposition 4 (constants λ₀, b₁, b₀, λ₋₁ from the FLINT jets, not from zeros): |difference| ≤ 1.4·10⁻³·u^1.5,
  at most 5.0% of the worst-case truncation u^1.5·Σ_{|γ|>H}γ⁻², where |ψ₁|/u^1.5 is between 0.003 and 2.3.
  B's formula (4.1) with all its terms: |difference| ≤ 2.6·10⁻⁵·x^2.5 (≤ 6.8·10⁻⁷·x^2.5 for the eleven characters
  of conductor up to 13), at most 9.7% of the worst-case truncation, where |Ψ₂|/x^2.5 is up to 1.8. For the
  conductors up to 13 the difference is at most 2.1·10⁻⁵ of the size 2Z₃x^(5/2) of the zero term, up to
  x = 1.6·10⁷; the authors' own pointwise tests used u ≤ 50 with zeros to height 60 (A) and x ≤ 200 with zeros to
  height 80 (B).
* **Lemma 5 of A** (the four constants in terms of Σ₁, Σ₂): differences 10⁻⁶ to 2·10⁻⁴, again the tail accuracy.
* **Pointwise bounds with the true zero sums**, all integers n ≤ 2^22: A's Corollary 8 with C = C_χ reaches
  0.744; B's Corollary 4.2 reaches 0.9065 (odd real character modulo 8, n = 3 365 219), and the zero part of Ψ₂
  alone reaches 0.910 of 2Z₃n^(5/2). So the coefficient of the main term of B's pointwise bound cannot be
  lowered by more than 9%.
* **Integrated bounds with the true zero sums**, 1601 integers T from 2^16 to 2^24 (the lemmas hold for every
  integer T ≥ 2^16): Proposition 9 of A reaches 0.607 and Proposition 6.1 of B 0.679, both for χ₋₁₆₃ at
  T = 2^24. That character has a zero at γ = 0.2029, which gives 87% of Z₃; there Z₃ is 0.90 of the bound of
  Corollary 5.3 in its sharp form and 0.62 of the uniform A₃. For this conductor the chain
  true value ≤ Proposition 6.1 ≤ Lemma B has no factor larger than 1.6 in any link.

What these tests do not reach: conductors with log f ≈ 10⁵. There the two bounds rest on the identity (4.8)
(an identity for every character, verified above for 13 of them), on the trivial inequality
|L′/L(σ,χ)| ≤ −ζ′/ζ(σ), on the exact kernel inequalities and on GRH.

## 7. Scaling of the true bias; is the shape (a·log q + c)/√T right?

Data: family F4, all nonprincipal characters modulo primes q from 5 to 16 796 161 (`r2_tables.py`).

Least-squares fits of max_χ b(χ)·√T' = s·log q + i:

| T' | q ≤ T': s, i | q > T': s, i | A (2.2)·√T': s, i | B Cor. B1·√T': s, i |
|---|---|---|---|---|
| 2^16 | 0.875, 0.16 | 0.59, 3.7 | 2.76, 17.3 | 4.15, 12.0 |
| 2^18 | 0.853, 0.43 | 0.77, 1.4 | 2.32, 14.7 | 3.15, 9.8 |
| 2^20 | 0.870, 0.25 | 0.62, 3.9 | 2.04, 12.9 | 2.56, 8.4 |
| 2^22 | 0.872, 0.13 | 0.71, 2.7 | 1.87, 11.7 | 2.21, 7.5 |
| 2^24 | 0.849, 0.27 | (no data) | 1.76, 10.9 | 2.01, 6.9 |
| 2^64 (claimed) | | | 1.465, 8.1 | 1.3023, 10.9 |

Observations.

1. For q ≤ T' the worst bias over the characters modulo q is linear in log q with a slope 0.85 to 0.875 that
   does not depend on T' (five values over a factor 256), and 1/√T' is the right power of T'. So the claimed
   shape is the true shape in this range, and the slopes of the bounds (1.76 and 2.01 at 2^24, decreasing
   towards 1.465 and 1.3023) are above the true slope by a factor that shrinks from 3.2 and 4.7 at T' = 2^16
   to 2.1 and 2.4 at 2^24.
2. The root mean square over the characters modulo q grows like √(log q) for q ≤ T' (1.05, 2.30, 3.61, 4.60,
   5.13 at log q = 1.6, 5.5, 9.7, 13.9, 16.6 for T' = 2^24) and saturates for q > T' at
   (Σ w(p)²)^(1/2)/Σ w(p)·√T' (measured 4.1617 at q = 16 796 161 for T' = 2^16; the formula gives 4.162).
3. For q > T' the maximum grows more slowly (slope about 0.6 to 0.75 and decreasing), as expected if the
   values χ(p), p < T', behave like independent random points of the unit circle: the maximum over about q
   characters is then about √(log q) times the saturated root mean square.
4. A heuristic model (`r2_heuristic.out`; independent phases T^(iγ), zero density (1/2π)log(q|γ|/2π), about q
   characters, large deviations) predicts max ≈ 0.85·Σ|c_ρ| with c_ρ = 6/|ρ(ρ+1)(ρ+2)|, that is a slope
   0.85·6·0.176 = 0.90 times a normalisation factor close to 1. It reproduces the measured maxima at
   T' = 2^24 for log q ≥ 9 within 15% (12.2 against 12.16 at log q = 13.9; 15.1 against 15.16 at 16.6). This is a
   model, not a proof, and its normalisation at small T' is uncertain by the factor J(T')·λ/T'^(5/2) (1.33 at
   2^24, 1.08 at 2^64).

Consequences for T = 2^64 (extrapolation, not proved):

* q ≈ T (log q ≈ 44): true max of 2^32·b about 0.86·44.4 ≈ 38 (model: 39); bounds 73.1 (A) and 68.7 (B). The
  bounds are within a factor 1.8 to 1.9 of the expected truth. A leading constant below about 0.9 would
  contradict the extrapolated measurements; the claimed 1.3023 and 1.465 are above that by 45% and 63%.
  Conversely an error of more than a factor of about 2 in the unsafe direction in either leading constant
  would probably have been visible at T' = 2^24 (levels 2 and 3 reach 0.43 to 0.56 there for large q').
* q far above T (the program's domain): expected max of 2^32·b about 8.8·√(log q), i.e. b ≈ 5.4·10⁻⁸ at
  log₂ q = 1024 and 6.2·10⁻⁷ at log₂ q = 131072, against bounds 2.2·10⁻⁷ .. 2.4·10⁻⁷ and 2.8·10⁻⁵ .. 3.1·10⁻⁵. The
  bounds are larger by factors of about 4 and 45 to 50. The GRH bound cannot see the cancellation among zeros
  that occurs when log q exceeds log T; this is a property of the method (triangle inequality over zeros),
  not an error.

One structural remark that explains part of the low ratios at small T': both proofs bound the contribution
of a zero by its value at γ = 0 inside the weight integral (I(T) in A, J(T) in B). For an oscillating term the
weight 1/log u acts like 1/log T, so the true main term has the factor T^(5/2)/λ where the bounds have
J = 1.0775·T^(5/2)/λ at T = 2^64, but 1.33 at 2^24 and 2.09 at 2^16. This is slack, legitimately taken.

## 8. Errors and inaccuracies found

| # | where | what | severity | fix |
|---|---|---|---|---|
| 1 | A, section 4.3, display of −g′(2) | "3T²/(2 log²2) − 6.953…·T − 1.867…": the coefficient of T is 6/log 2 − 15/(2 log²2) = −6.9541, so the digits should read 6.954…; the constant −1.86742 is right | cosmetic; only the sign is used | write 6.954… |
| 2 | task text (not the notes) | 131072·log 2 is 90852.19, not "about 90852.5" | none | already noted by B |
| 3 | B, section 7, c₀ | 10.8308783203 is computed from unrounded inputs; with the 7-digit constants printed in section 1 one gets 10.8308784 | none (both < 10.9) | none needed |
| 4 | A and B, sanity experiments | largest ratios reported (0.3314 at T' ≤ 2^24 in A; 0.3436 at T' ≤ 2^24 and 0.3897 at 2^26 in B) are not the largest obtainable in the range 2^16 .. 2^24: I find 0.3811 (A) and 0.3913 (B) for ordinary moduli and 0.86 / 0.84 in family F3 | not an error; the experiments were less wide | quote the values of this report if a maximum is quoted |

I found no error in SPEC sections 1 and 2 as far as this lemma is concerned. I found no false statement, no
missing term and no wrong constant in either proof.

## 9. External statements: what I could check

| statement | used by | status |
|---|---|---|
| GRH for L(s,χ*) | A, B | hypothesis. `DirichletLZerosOnLine` read in `sources/lean_src/lean/src/Statements.lean`: it is quoted correctly in both notes. The Lean proof was not rechecked. |
| Partial fractions of L′/L and Re B(χ) = −Σ Re 1/ρ (Davenport, Multiplicative Number Theory, ch. 12, (17), (18)) | A (E3), B (H1, H2) | The book was not opened by anyone; the equation numbers stay UNVERIFIED. I read the content in N. D. Elkies, lecture notes Math 259, "The asymptotic formula for primes in arithmetic progressions; the Extended Riemann Hypothesis", https://people.math.harvard.edu/~elkies/M259.06/pnt_q.pdf (text extracted from the PDF): formula (3) is the partial-fraction formula with −½log(q/π) − ½Γ′/Γ((s+a)/2), and Exercise 1 is Re B = −Σ Re(1/ρ), attributed to "Davenport 1967, page 85". Numerically the consequence (4.8) holds for 13 characters (section 6.3). |
| Σ\|ρ\|^(−1−ε) < ∞ (order 1) | A (E2), B (H3) | standard; not checked in a source. Consistent with the zero counts found. |
| Explicit formula for ψ₁: Dudek, Grenié, Molteni, "Explicit short intervals for primes in arithmetic progressions on GRH", arXiv:1606.08616v2 (Int. J. Number Theory 2019, DOI 10.1142/S1793042119500441), (2.2), (2.3), Lemma 2.1 | A (E4) | read in the arXiv PDF (pages 3 and 4): quoted correctly, including r, r′, R^(1) and the two double-pole residues "1 − α + log x" and "x(1 + β − log x)". Confirmed numerically (section 6.3). |
| Rosser, Schoenfeld, Illinois J. Math. 6 (1962), Corollary 1: (3.5) x/log x < π(x) for x ≥ 17, (3.6) π(x) < 1.25506·x/log x for x > 1 | A (E5), B (E1) | primary source not opened by me (B reports having read an OCR of page 69). Secondary source read: Wikipedia, "Prime-counting function" (same inequalities, same ranges, same attribution). Checked by sieve: (3.5) for all real x in [17, 2^24 − 1) and (3.6) for all integers below 2^24. At T = 2^64 the denominator rests on the published theorem. |
| digamma values and series (DLMF 5.4, 5.5, 5.7.6) | A, B | not reread; every value used was recomputed numerically, and Lemma 5 of A and the trivial-zero terms of B's (4.1) are confirmed against zeros. |
| Lamzouri, Li, Soundararajan, arXiv:1309.3595 | B (model only) | not used in the proof; not checked. |

## 10. The statement I would sign

Setting as in the task: T ≥ 2^16 an integer, w(m) = (T−m)³ − (T−m−1)³, q ≥ 3, χ a nonprincipal character
modulo q induced by the primitive χ* of conductor f ≥ 3 and parity a, b(χ) the conditional mean defined in
the task, formed over the odd primes p < T with p ∤ q.

**Lemma (general T).** Assume that every zero of L(s,χ*) with 0 < Re s < 1 has real part 1/2. Then, whenever
the respective denominator is positive, b(χ) is defined and

* (A) b(χ) ≤ ( C(f,a)·M(T) + R(T) + 3ωT² ) / ( Z₀(T) − 3ωT² ), with ω the number of odd primes below T dividing q,
  C(f,a) = (1/√3)·log f + c_a, c₀ = 1.1665759, c₁ = 1.7198688, and I, Z₀, P, M, R exactly as in section 2 of
  `sampler_bound_A.md`;
* (B) b(χ) ≤ δ_a(f, ω(2q), T) exactly as in Lemma B of `sampler_bound_B.md` (with J(T), PP(T), or with their
  closed forms J*(T), PP*(T)).

Both remain true with f replaced by q and the parity constants replaced by the larger ones ((2.2) of A,
Corollary B1 of B, where ω ≤ log q/log 3 in A and ω(2q) ≤ 1 + log q/log 3 in B).

**Corollary (T = 2^64).** Under the same hypothesis, for every q ≥ 3 and every nonprincipal χ modulo q for
which b(χ) is defined,

    b(χ) ≤ (1.465·log q + 8.1)/2^32,
    b(χ) ≤ (1.3023·log q + 10.9)/2^32      if log q ≤ 2^25·log 2.

In particular, for every odd N with 2^64 < N < 2^131072 and every nonprincipal character χ modulo N,

    |E_μ[χ(p) | p ∤ N]| ≤ (1.3023·log N + 10.9)/2^32 < 2.7551·10⁻⁵,

so δ(N) < 2.7551·10⁻⁵ ≤ 4·10⁻⁴. The first bound alone gives δ(N) ≤ 3.0992·10⁻⁵. The bound is below 4·10⁻⁴ for
log q ≤ 1 319 186 and below 5·10⁻³ for log q ≤ 16 489 922 (B); from A: 1 172 681 and 14 658 585.

Hypotheses and inputs, complete list: GRH for the single L-function L(s,χ*) (used by A in Proposition 7 and
Corollary 8, by B in Corollaries 4.2 and 5.3, and nowhere else); the Hadamard partial fractions with
Re B(χ) = −Σ Re 1/ρ and Σ|ρ|^(−3/2) < ∞; Rosser–Schoenfeld (3.5) and (3.6); for A in addition the published
explicit formula for ψ₁ (which the note also proves). The proofs are those of the two notes; I have no step to
repair.

Recommended constants for the program and the paper: a = 1.3023, c = 10.9 (B), or the common value
δ(N) ≤ 3.1·10⁻⁵ that both derivations support. Nothing in SPEC 2.5 needs δ smaller than 4·10⁻⁴, so the
theorem can also be stated with 4·10⁻⁴ and cite this lemma with a factor 12.9 to spare.

## 11. Limits of this review

* My lens was numbers and attacks. I did recheck every proof step by hand, but I did not write out an
  independent third derivation, and I did not formalise anything.
* No interval arithmetic. The constants at T = 2^64 rest on 50-digit floating point with two independent
  evaluations of each integral (quadrature in log u against Ei) agreeing to 10⁻⁴⁹; the rounding margins of the
  corollaries are 2·10⁻⁴ (A) and 5·10⁻⁵ (B) relative in the slope, far above any rounding effect.
* The experiment cannot reach T = 2^64 or conductors with log f ≈ 10⁵. At the scales tested the largest ratio
  for the q-only bounds is 0.39, so the experiment alone excludes only an error larger than a factor 2.6 in
  the final bound. The sharper tests narrow this: the pointwise main term of B is attained to 91%, the
  integrated bounds with true zero sums to 61% (A) and 68% (B), the zero-sum bound of B in its sharp form to
  90%, and the conductor dependence sits in an identity verified to 10⁻⁵.
* Davenport's book and the original paper of Rosser and Schoenfeld were not opened by me (section 9).
* The heuristic of section 7 is not a proof and is not used in the verdict.
* The lemma concerns the exact law μ of SPEC 2.3 conditioned on p ∤ q and the first moment of χ(p) only; an
  implementation that samples differently is outside it.
