# Bias lemma for the base law μ: derivation A (two partial summations, explicit formula for ψ₁)

Date: 27 Nov 2026. Companion script: `notes/sampler_bound_A_check.py` (its full output is section 7).
This note was written without looking at the other derivation.

## 0. Result

Notation as in SPEC 2.3 and 2.5: T a positive integer, w(m) = (T−m)³ − (T−m−1)³, μ(p) ∝ w(p) on odd primes
p < T, and for a nonprincipal Dirichlet character χ modulo q

    b(χ) = | Σ_{p odd prime < T, p ∤ q} χ(p) w(p) |  /  Σ_{p odd prime < T, p ∤ q} w(p).

**Corollary A (T = 2^64).** Assume GRH for Dirichlet L-functions (E1 below). For every integer q ≥ 3 and
every nonprincipal character χ modulo q (primitive or not) for which b(χ) is defined,

    b(χ) ≤ (1.465·log q + 8.1) / 2^32 .

Consequences (exact values of the sharper Lemma A in brackets):

| statement | value |
|---|---|
| bound on the domain log q < 131072·log 2 = 90852.19 | 3.0992·10⁻⁵ [3.0985·10⁻⁵] |
| margin to the target 4·10⁻⁴ of SPEC 2.5 | factor 12.9 |
| bound stays below 4·10⁻⁴ for | log q ≤ 1 172 681 (q < 2^1691822) [log q ≤ 1 172 926, q < 2^1692175] |
| bound stays below 5·10⁻³ for | log q ≤ 14 658 585 (q < 2^21147869) [log q ≤ 14 661 650, q < 2^21152290] |

The general statement (any T ≥ 2^16, with conductor, parity and the primes dividing q made explicit) is
Lemma A in section 2. The sanity experiment at T' = 2^20, 2^22, 2^24 (1 067 625 character sums, 663 moduli
up to 51051, of which 325 578 sums for imprimitive characters) never exceeds 0.332 of the bound; sharper
tests of the individual steps reach 0.84 (pointwise bound for ψ₁) and 0.72 (all auxiliary estimates replaced
by exact values), and the exact identities used are confirmed to 10⁻¹⁰ (calculus) and to about 10⁻⁴
(explicit formula against computed zeros, limited by the truncation of the zero sum). Section 7.

GRH is used in exactly one way: every zero ρ of the completed L-function of the primitive character χ*
inducing χ has Re ρ = 1/2. The places are listed in section 6.

## 1. Notation

* T ≥ 2^16 is an integer, L = log T.
* W(u) = 3(T−u)² − 3(T−u) + 1 = 3u² − (6T−3)u + (3T²−3T+1), so that W(m) = w(m) for integers m. The proof
  works with this exact polynomial; no approximation of the weight is made (item 6 of the task).
  W′(u) = 3 − 6(T−u), W″ = 6. Elementary facts used below:
  - (W1) W(T) = W(T−1) = 1, W′(T) = 3.
  - (W2) W is decreasing on (−∞, T − 1/2]; 1/4 ≤ W ≤ 1 on [T−1, T]; W > 0 everywhere.
  - (W3) W(2) = 3T² − 15T + 19, W(3) = 3T² − 21T + 37, W(4) = 3T² − 27T + 61; hence 0 < W(u) < 3T² for
    2 ≤ u ≤ T, W(2) + 1 < 3T², and W(m) ≤ W(4) < 3T² for integers 4 ≤ m ≤ T.
* g(u) = W(u)/log u for u > 1.
* Λ is the von Mangoldt function, ψ(u,χ) = Σ_{m ≤ u} Λ(m)χ(m), ψ₁(u,χ) = ∫₀ᵘ ψ(t,χ) dt = Σ_{m ≤ u} Λ(m)χ(m)(u−m).
  Without character: ψ(u), π(u).
* χ is a nonprincipal character modulo q ≥ 3, χ* the primitive character inducing it, f its conductor
  (f | q; f ≥ 3, since a nonprincipal character has conductor > 1 and no character has conductor 2),
  a ∈ {0,1} the parity: χ(−1) = χ*(−1) = (−1)^a.
* P_q = set of odd primes p < T with p | q; ω = #P_q. Always ω ≤ log q / log 3 (q ≥ 3^ω).
* N(χ) = Σ_{3 ≤ p < T, p ∤ q} χ(p)W(p), D = Σ_{3 ≤ p < T, p ∤ q} W(p), Z = Σ_{3 ≤ p < T} W(p); b(χ) = |N(χ)|/D.
* ξ(s,χ*) = (f/π)^{(s+a)/2} Γ((s+a)/2) L(s,χ*). In every sum Σ_ρ the variable ρ runs over the zeros of
  ξ(s,χ*) with multiplicity ("nontrivial zeros"); by E2 these are the zeros of L(s,χ*) in 0 < Re s < 1.
* ψ_Γ = Γ′/Γ (digamma). li(x) = ∫₀ˣ dt/log t (principal value); only differences li(y) − li(x) = ∫ₓʸ dt/log t
  with 1 < x < y occur, and d/du li(u^α) = u^{α−1}/log u for α > 0.
* Constants: σ₀ = (1+√3)/2 = 1.3660254038, ℓ₀ = −ζ′(σ₀)/ζ(σ₀) = 2.2172075405, ℓ = −ζ′(2)/ζ(2) = 0.5699609931.

## 2. Statements

Define, for an integer T ≥ 2^16,

    I(T)  = ∫₂ᵀ u^{−1/2} W(u) du / log u
          = 3[li(T^{5/2}) − li(2^{5/2})] − (6T−3)[li(T^{3/2}) − li(2^{3/2})] + (3T²−3T+1)[li(T^{1/2}) − li(2^{1/2})],
    Z₀(T) = ∫₁₇^{T−1} (u/log u − 1)(6(T−u) − 3) du
          = (6T−3)[li((T−1)²) − li(17²)] − 6[li((T−1)³) − li(17³)] − 3(T−17)(T−18),
    P(T)  = (1.25506·T^{1/2} + 3.76518·T^{1/3}·log L) / L,
    M(T)  = (3/4)·I(T) + 36.05·T²,
    R(T)  = T²·(3P(T) + 3 log L + 29.7),
    C(f,a) = (2/√3)·[ ½ log(f/π) + ½ ψ_Γ((σ₀+a)/2) + ℓ₀ ] = (1/√3) log f + c_a,
             c₀ = 1.1665759 (even characters), c₁ = 1.7198688 (odd characters),
    C(q)  = (1/√3) log q + 1.7199.

(The closed forms follow from d/du li(u^α) = u^{α−1}/log u and ∫₁₇^{T−1}(6(T−u)−3)du = 3(T−17)(T−18).
Asymptotically I(T) ~ (16/5)T^{5/2}/L and Z₀(T) ~ T³/L, so M/Z₀ ~ (12/5)/√T.)

**Lemma A.** Let T ≥ 2^16 be an integer, q ≥ 3 an integer, χ a nonprincipal character modulo q with
conductor f and parity a, and ω the number of odd primes below T that divide q. Assume that all zeros of
L(s,χ*) in the strip 0 < Re s < 1 lie on the line Re s = 1/2 (this is E1 applied to χ*). If
Z₀(T) > 3ωT², then b(χ) is defined and

    b(χ) ≤ δ_A(f,a,ω;T) := ( C(f,a)·M(T) + R(T) + 3ωT² ) / ( Z₀(T) − 3ωT² ).              (2.1)

In particular, since f ≤ q and c_a ≤ 1.7199,

    b(χ) ≤ δ(q,T) := ( C(q)·M(T) + R(T) + 3ωT² ) / ( Z₀(T) − 3ωT² ),   ω ≤ log q / log 3.     (2.2)

No relation between q and T is assumed. If Z₀(T) ≤ 3ωT² put δ = 1 (trivially b ≤ 1 whenever it is defined).
The right-hand sides are increasing in C and in ω.

**Corollary A.** For T = 2^64, every q ≥ 3 and every nonprincipal χ modulo q with D > 0:
b(χ) ≤ (1.465·log q + 8.1)/2^32. (Proof in section 5; D > 0 is automatic when log q < 2.9·10⁹.)

**Table (T = 2^64).** δ(q,T) from (2.2) with the worst case ω = ⌊log q / log 3⌋, and the Corollary:

| log₂ q | log q | δ(q, 2^64), Lemma A | (1.465 log q + 8.1)/2^32 |
|---:|---:|---:|---:|
| 1024 | 709.7827 | 2.439360·10⁻⁷ | 2.439906·10⁻⁷ |
| 4096 | 2839.131 | 9.700982·10⁻⁷ | 9.703046·10⁻⁷ |
| 16384 | 11356.52 | 3.874747·10⁻⁶ | 3.875561·10⁻⁶ |
| 65536 | 45426.09 | 1.549334·10⁻⁵ | 1.549659·10⁻⁵ |
| 131072 | 90852.19 | 3.098480·10⁻⁵ | 3.099128·10⁻⁵ |
| 2^20 | 726817.5 | 2.478653·10⁻⁴ | 2.479171·10⁻⁴ |
| 2^24 | 11629080 | 3.965816·10⁻³ | 3.966645·10⁻³ |

Largest log q with δ(q, 2^64) < 4·10⁻⁴: 1 172 926.9 (log₂ q = 1 692 175.9).
Largest log q with δ(q, 2^64) < 5·10⁻³: 14 661 650.3 (log₂ q = 21 152 290.1).
(From the Corollary alone: 1 172 681.8 and 14 658 585.9.)

Where the seven required points are treated: prime powers 4.2; removal of log p and all boundary terms 4.3
and 4.7; explicit formula with all terms and both parities 4.4; zero sum 4.5; imprimitive characters 4.1;
the prime 2 and the discrete weight 4.2 and section 1; denominator 4.8.

## 3. External results used

Verification status is stated for each. "Read" means I read the statement in the source itself during this
work; UNVERIFIED parts are marked.

**E1 (GRH, now a theorem).** Lean 4, `sources/lean_src/lean/src/Statements.lean`
(read):

    def DirichletLZerosOnLine : Prop :=
      ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N) (s : ℂ),
        0 < s.re → s.re < 1 → DirichletCharacter.LFunction χ s = 0 → s.re = 1 / 2

proved as `theorem LFunction_eq_zero_re : DirichletLZerosOnLine` in `Main.lean`. (The same file states
`DirichletLNonvanishingRightOfHalf`: L(s,χ) ≠ 0 for Re s > 1/2 unless χ = 1 and s = 1.) I use it for the
modulus N = f and the primitive character χ* only. I did not re-check the Lean proof; it is taken as the
hypothesis the task allows.

**E2 (classical facts on L(s,χ) for a primitive χ modulo f ≥ 3).** L(s,χ) is entire; ξ(s,χ) is entire of
order 1 and ξ(1−s, χ̄) = (i^a f^{1/2}/τ(χ)) ξ(s,χ) with |τ(χ)| = f^{1/2}; the zeros of L(s,χ) are the simple
"trivial" zeros s = −a − 2k (k = 0, 1, 2, …) and the zeros of ξ(s,χ), which lie in 0 < Re s < 1;
Σ_ρ |ρ|^{−1−ε} < ∞ for every ε > 0. In particular L(0,χ) ≠ 0 if a = 1 and L(−1,χ) ≠ 0 if a = 0, and ρ ≠ 0.
Reference: H. Davenport, Multiplicative Number Theory, 3rd ed. (revised by H. L. Montgomery), Graduate Texts
in Mathematics 74, Springer 2000, chapters 9, 12 and 14; H. L. Montgomery and R. C. Vaughan, Multiplicative
Number Theory I, Cambridge 2007, sections 10.1 and 10.3. Standard textbook material; not re-read (no access
to the books), chapter numbers from memory.

**E3 (partial fractions).** For χ primitive modulo f ≥ 3 there is a constant B(χ) with

    (L′/L)(s,χ) = −½ log(f/π) − ½ ψ_Γ((s+a)/2) + B(χ) + Σ_ρ ( 1/(s−ρ) + 1/ρ ),        (E3a)
    Re B(χ) = − Σ_ρ Re(1/ρ),                                                          (E3b)

the sum in (E3a) converging absolutely and locally uniformly away from the zeros. Reference: Davenport,
op. cit., chapter 12, equations (17) and (18) (the equation numbers are from memory: UNVERIFIED). The
content was read in N. D. Elkies, lecture notes "Math 259: Introduction to Analytic Number Theory, The
asymptotic formula for primes in arithmetic progressions; the Extended Riemann Hypothesis",
https://people.math.harvard.edu/~elkies/M259.06/pnt_q.pdf : formula (3) there is (E3a) and Exercise 1 is
(E3b), attributed to "Davenport 1967, page 85". Both are also confirmed numerically in section 7 [5]
(the consequence (4.9) holds to 3·10⁻⁴ for six characters).

**E4 (explicit formula for ψ₁).** A. W. Dudek, L. Grenié, G. Molteni, "Explicit short intervals for primes in
arithmetic progressions on GRH", Int. J. Number Theory (2019), DOI 10.1142/S1793042119500441,
arXiv:1606.08616v2 (read in the arXiv version of 14 Jan 2019), formula (2.2) and Lemma 2.1. With
ψ^{(1)}_χ(x) = Σ_{n≤x} χ(n)Λ(n)(x−n), a_χ = (1−χ(−1))/2, χ* primitive:

    (2.2)  ψ^{(1)}_χ(x) = −(1/2πi) ∫_{2−i∞}^{2+i∞} (L′/L)(s,χ) x^{s+1}/(s(s+1)) ds   for all x ≥ 1;
    (2.3)  ψ^{(1)}_{χ*}(x) = (x²/2) δ_{χ*=1} − Σ_{ρ∈Z_{χ*}} x^{ρ+1}/(ρ(ρ+1)) − x r_{χ*} + r′_{χ*} + R^{(1)}_{χ*}(x),
           r_{χ*}  = (L′/L)(0,χ*)(a_χ δ_{χ*≠1} + δ_{χ*=1}) − (1+β)(1−a_χ) δ_{χ*≠1},
           r′_{χ*} = (1−α) a_χ + (L′/L)(−1,χ*)(1−a_χ),
           R^{(1)}_{χ*}(x) = − Σ_{n≥1} x^{1−2n−a_χ}/((2n+a_χ)(2n+a_χ−1)) + a_χ log x − (1−a_χ) δ_{χ*≠1} x log x,

where Z_{χ*} is the set of nontrivial zeros of L(s,χ*), −(L′/L)(−1+ε,χ*) = −1/ε + α + O(ε) (a_χ = 1) and
−(L′/L)(ε,χ*) = −1/ε + β + O(ε) (a_χ = 0, χ* nontrivial). This is Proposition 4 below with α = −b₁, β = −b₀.
I re-derived every residue (4.4) and checked the formula numerically with computed zeros (section 7 [5]).

**E5 (primes).** J. B. Rosser and L. Schoenfeld, "Approximate formulas for some functions of prime numbers",
Illinois J. Math. 6 (1962), 64–94, DOI 10.1215/ijm/1255631807, Corollary 1:

    (3.5)  x/log x < π(x)            for 17 ≤ x,
    (3.6)  π(x) < 1.25506 x/log x    for 1 < x.

Status: the wording "COROLLARY 1. We have (3.5) x/log x < π(x) for 17 ≤ x, (3.6) π(x) < 1.25506 x/log x for
1 < x" was returned by a web search from an OCR of the Project Euclid PDF, and the two inequalities with the
same ranges and the same attribution are in the Wikipedia article "Prime-counting function"; I could not
open the PDF itself with the tools available. (3.5) enters the main term (denominator); (3.6) only the
prime-power term.

**E6 (digamma).** NIST Digital Library of Mathematical Functions, https://dlmf.nist.gov/5.4 and /5.5 (read):
(5.4.12) ψ_Γ(1) = −γ; (5.4.13) ψ_Γ(1/2) = −γ − 2 log 2; (5.5.2) ψ_Γ(z+1) = ψ_Γ(z) + 1/z;
(5.5.4) ψ_Γ(z) − ψ_Γ(1−z) = −π/tan(πz). Consequences: ψ_Γ(3/2) = 2 − γ − 2 log 2, ψ_Γ(−1/2) = 2 − γ − 2 log 2,
ψ_Γ(z) = −1/z − γ + O(z) as z → 0.

Nothing else is quoted. The bound ψ(T) ≤ T log T used once is proved in 4.3.

## 4. Proof of Lemma A

### 4.1 Imprimitive characters; the primes dividing q (item 5)

For a prime p ∤ q, χ(p) = χ*(p); for p | q, χ(p) = 0. Put

    N* = Σ_{3 ≤ p < T} χ*(p) W(p)        (all odd primes below T, whether or not they divide q),
    W_q = Σ_{p ∈ P_q} W(p).

Then N(χ) = N* − Σ_{p ∈ P_q} χ*(p)W(p) and D = Z − W_q, hence, by (W2), (W3) (W(p) ≤ W(3) < 3T² for 3 ≤ p < T),

    |N(χ)| ≤ |N*| + W_q,     D = Z − W_q,     0 ≤ W_q ≤ ω·W(3) < 3ωT².                 (4.1)

(Only the primes of P_q with p ∤ f contribute to the first correction; they are bounded all the same.)

### 4.2 Prime powers, the prime 2, the endpoint (items 1 and 6)

Put N_Λ = Σ_{2 ≤ m ≤ T} Λ(m) χ*(m) g(m). For m = p^k, Λ(m)g(m) = log p · W(p^k)/(k log p) = W(p^k)/k, so

    N_Λ = Σ_{p ≤ T} χ*(p)W(p) + Σ_{k≥2} Σ_{p^k ≤ T} χ*(p^k) W(p^k)/k,
    N_Λ − N* = χ*(2)W(2) + [T prime]·χ*(T)W(T) + Σ_{k≥2} Σ_{p^k ≤ T} χ*(p^k) W(p^k)/k.

By (W1) and (W3): |χ*(2)W(2)| + |[T prime]χ*(T)W(T)| ≤ W(2) + 1 < 3T², and every prime power p^k ≥ 4 has
W(p^k) ≤ W(4) < 3T². With Π₂(T) := Σ_{k≥2} π(T^{1/k})/k this gives

    |N* | ≤ |N_Λ| + 3T²(1 + Π₂(T)).                                                    (4.2)

Bound for Π₂(T). Let K = ⌊log T/log 2⌋ (for k > K there is no prime with p^k ≤ T). By (3.6) with x = T^{1/2}:
π(T^{1/2})/2 < 1.25506 T^{1/2}/L. For 3 ≤ k ≤ K: π(T^{1/k}) ≤ π(T^{1/3}) < 1.25506·T^{1/3}/log(T^{1/3})
= 3.76518·T^{1/3}/L, and Σ_{k=3}^{K} 1/k ≤ ∫₂^K dx/x = log(K/2) ≤ log(L/(2 log 2)) < log L. Hence

    Π₂(T) < P(T) = (1.25506·T^{1/2} + 3.76518·T^{1/3}·log L)/L.                        (4.3)

Remark. For real χ the squares of primes give a genuine bias of relative size about 1.6/√T (all p² are
residues), so a term of this order is unavoidable; (4.3) loses a factor about 2.3 on it at T = 2^64.

### 4.3 Removing log p: two integrations by parts (item 2)

In 4.3 to 4.7 write χ for the primitive character χ*. The function g is C^∞ on [2,T]; ψ(·,χ) is a step
function vanishing on [0,2); ψ₁(·,χ) is continuous, piecewise linear, ψ₁′ = ψ outside the integers, and
ψ₁(u,χ) = 0 for u ≤ 2. By partial summation (a Stieltjes integral over [2,T], the jump at m = T included)
and one further integration by parts,

    N_Λ = g(T)ψ(T,χ) − ∫₂ᵀ ψ(u,χ) g′(u) du
        = g(T)ψ(T,χ) − g′(T)ψ₁(T,χ) + ∫₂ᵀ ψ₁(u,χ) g″(u) du.                            (4.4)

There is no boundary term at the lower end because ψ(u,χ) = 0 for u < 2 and ψ₁(2,χ) = 0.

Derivatives of g:

    g′(u) = W′(u)/log u − W(u)/(u log²u),
    g″(u) = 6/log u − 2W′(u)/(u log²u) + W(u)(log u + 2)/(u² log³u).

* At the upper end, by (W1): g(T) = 1/L and g′(T) = 3/L − 1/(T L²), so 0 < g′(T) < 3/L. (For the continuous
  weight 3(T−u)² both would vanish; the discrete correction leaves these two tiny values.)
* At the lower end, by (W3): g(2) = W(2)/log 2 < 3T²/log 2 and
  −g′(2) = (6T−15)/log 2 + (3T²−15T+19)/(2 log²2) = 3T²/(2 log²2) − 6.953…·T − 1.867… < 3T²/(2 log²2).
* g″(u) > 0 on [2,T]: on [2, T−1/2] we have W′ ≤ 0 and W > 0, so all three terms are ≥ 0 and the first is
  positive; on (T−1/2, T] we have 0 < W′ ≤ 3 and 6/log u − 2W′/(u log²u) ≥ (6/log u)(1 − 1/(u log u)) > 0.
* Trivial bound: ψ(T) = Σ_{p ≤ T} ⌊log T/log p⌋ log p ≤ π(T) log T ≤ T log T, so g(T)|ψ(T,χ)| ≤ T.

Consequently, for any function Φ ≥ 0 on [2,T] with |ψ₁(u,χ)| ≤ Φ(u),

    |N_Λ| ≤ T + g′(T)Φ(T) + ∫₂ᵀ Φ(u) g″(u) du.                                          (4.5)

The benefit of the smooth weight is kept: only ψ₁ (which saves a factor ρ+1 in the zero sum and makes it
absolutely convergent) is estimated, and the boundary terms at u = T are of relative size O(T^{−1}).

### 4.4 The explicit formula for ψ₁ with all its terms (item 3)

**Proposition 4** (= E4, [Dudek–Grenié–Molteni, Lemma 2.1]). Let χ be a primitive character modulo f ≥ 3 of
parity a and u ≥ 1. Put λ₀ = (L′/L)(0,χ) and b₁ = lim_{s→−1} [(L′/L)(s,χ) − 1/(s+1)] if a = 1;
b₀ = lim_{s→0} [(L′/L)(s,χ) − 1/s] and λ₋₁ = (L′/L)(−1,χ) if a = 0. Then, all series converging absolutely,

    a = 1 (χ(−1) = −1):
      ψ₁(u,χ) = − Σ_ρ u^{ρ+1}/(ρ(ρ+1)) − λ₀·u + log u + 1 + b₁ − Σ_{k≥1} u^{−2k}/(2k(2k+1)),
    a = 0 (χ(−1) = +1):
      ψ₁(u,χ) = − Σ_ρ u^{ρ+1}/(ρ(ρ+1)) − u log u + (1 − b₀)·u + λ₋₁ − Σ_{k≥1} u^{1−2k}/(2k(2k−1)).

The terms are: the sum over the nontrivial zeros; the residues at s = 0 and s = −1, where the Γ-factor
produces a trivial zero of L at s = −a (a double pole of the integrand) and the kernel has its own simple
poles; and the remaining trivial zeros s = −a − 2k, k ≥ 1.

Proof (for completeness; the statement is E4).
(a) For c > 0 and y > 0, (1/2πi)∫_{c−i∞}^{c+i∞} y^{s+1}/(s(s+1)) ds = max(y−1, 0) (move the line to the left
if y ≥ 1, picking up the residues y at s = 0 and −1 at s = −1; to the right if y ≤ 1). Since
−(L′/L)(s,χ) = Σ Λ(m)χ(m)m^{−s} converges absolutely on Re s = 2 and ∫|ds|/|s(s+1)| < ∞, summation and
integration can be exchanged, and with y = u/m:

    ψ₁(u,χ) = (1/2πi) ∫_{2−i∞}^{2+i∞} F(s) ds,   F(s) = −(L′/L)(s,χ)·u^{s+1}/(s(s+1)).     (this is (2.2) of E4)

(b) Growth of L′/L. (i) Taking logarithmic derivatives in the functional equation (E2),
(L′/L)(s,χ) = −log(f/π) − ½ψ_Γ((s+a)/2) − ½ψ_Γ((1−s+a)/2) − (L′/L)(1−s, χ̄). For Re s ≤ −1/2 at distance
≥ 1/2 from every trivial zero: |(L′/L)(1−s,χ̄)| ≤ −ζ′(3/2)/ζ(3/2); ψ_Γ((1−s+a)/2) = O(log(|s|+2)) because the
argument has real part ≥ 3/4; and by (5.5.4) ψ_Γ((s+a)/2) = ψ_Γ(1 − (s+a)/2) − π cot(π(s+a)/2), where the
first term is O(log(|s|+2)) for the same reason and the cotangent is bounded because (s+a)/2 stays at
distance ≥ 1/4 from the integers. Hence |(L′/L)(s,χ)| ≤ log f + A log(|s|+2) there, A absolute.
(ii) For −1 ≤ σ ≤ 2 and |t| ≥ 2, subtracting (E3a) at 2+it from (E3a) at s = σ+it:
(L′/L)(s,χ) = Σ_{|γ−t|≤1} 1/(s−ρ) + O(log(f(|t|+2))), and the number of zeros with |γ−t| ≤ 1 is
O(log(f(|t|+2))). [Both follow from the real part of (E3a),(E3b) at 2+it, each term of
Σ_ρ Re 1/(2+it−ρ) being ≥ 1/(4+(t−γ)²), and the left side being ≤ ½ log f + O(log(|t|+2)).] So for every
integer j ≥ 2 there are T_j⁺, T_j⁻ ∈ [j, j+1] with |(L′/L)(σ ± iT_j^±, χ)| ≤ A′ log²(f j) for −1 ≤ σ ≤ 2
(choose the ordinate at distance ≥ c/log(f j) from all zeros). (The zeros of a complex character are not
symmetric about the real axis, hence two sequences.)
(c) Integrate F over the rectangle with vertices 2 − iT_j⁻, 2 + iT_j⁺, −U + iT_j⁺, −U − iT_j⁻, where
U = 2K + 1 − a (K a positive integer), so that the left side is at distance 1 from the trivial zeros. On
the horizontal sides (length U + 2) we have |s(s+1)| ≥ j² and |u^{s+1}| ≤ u³, so by (b)(i) for σ ≤ −1 and
(b)(ii) for −1 ≤ σ ≤ 2 their contribution is O((U+2)·u³·log²(f(j+U+3))/j²) → 0 as j → ∞ for fixed U. On the
left side |u^{s+1}| = u^{1−U} ≤ 1, |s(s+1)| ≥ (U−1)² + t², and by (b)(i) the integral is O(log(f U)/U) → 0 as
K → ∞. Hence ψ₁(u,χ) is the sum of the residues of F at all its poles in
Re s < 2 (the sum over ρ converges absolutely since Σ|ρ|^{−2} < ∞). The residues:
- at a zero ρ of ξ (multiplicity m): −m·u^{ρ+1}/(ρ(ρ+1));
- a = 1, s = 0 (L(0,χ) ≠ 0; simple pole of the kernel, residue u): −λ₀·u;
- a = 1, s = −1 (simple zero of L): with ε = s+1, −(L′/L) = −1/ε − b₁ + O(ε) and
  u^{s+1}/(s(s+1)) = u^ε/((ε−1)ε) = −1/ε − (log u + 1) + O(ε); the residue of the product is log u + 1 + b₁;
- a = 1, s = −(2k+1), k ≥ 1 (simple zero of L): −u^{−2k}/((−2k−1)(−2k)) = −u^{−2k}/(2k(2k+1));
- a = 0, s = 0 (simple zero of L): −(L′/L) = −1/s − b₀ + O(s) and u^{s+1}/(s(s+1)) = u/s + u(log u − 1) + O(s);
  the residue is −u(log u − 1) − b₀u = −u log u + (1−b₀)u;
- a = 0, s = −1 (L(−1,χ) ≠ 0; the kernel has residue u⁰/(−1) = −1): +λ₋₁;
- a = 0, s = −2k, k ≥ 1: −u^{1−2k}/((−2k)(1−2k)) = −u^{1−2k}/(2k(2k−1)).  ∎

(Differentiating in u gives the classical explicit formulas for ψ(u,χ) in both parities, as in Davenport,
chapter 19; that comparison is from memory.)

**Lemma 5 (the four constants).** Put ℓ₂ = (L′/L)(2,χ), Σ₁ = Σ_ρ 1/(ρ(2−ρ)), Σ₂ = Σ_ρ 1/((1+ρ)(2−ρ))
(absolutely convergent). Then

    a = 1:  λ₀ = ℓ₂ + 1 − 2Σ₁,        b₁  = ℓ₂ + 1 − log 2 − 3Σ₂;
    a = 0:  b₀ = ℓ₂ − 2Σ₁,            λ₋₁ = ℓ₂ − 1 + log 2 − 3Σ₂;
    in both cases  Σ_ρ 1/(ρ(ρ+1)) = 2Σ₁ − 3Σ₂.

Proof. Subtract (E3a) at 2 from (E3a) at s; B(χ) cancels and 1/(s−ρ) − 1/(2−ρ) = (2−s)/((s−ρ)(2−ρ)):

    (L′/L)(s,χ) − ℓ₂ = −½[ψ_Γ((s+a)/2) − ψ_Γ((2+a)/2)] + (2−s) Σ_ρ 1/((s−ρ)(2−ρ)).

a = 1, s = 0: ψ_Γ(1/2) − ψ_Γ(3/2) = −2 (E6), and the sum is 2Σ 1/((−ρ)(2−ρ)) = −2Σ₁.
a = 1, s → −1: ψ_Γ((s+1)/2) = −2/(s+1) − γ + O(s+1) and ψ_Γ(3/2) = 2 − γ − 2 log 2, so the bracket term is
1/(s+1) + 1 − log 2 + O(s+1); the sum tends to 3Σ 1/((−1−ρ)(2−ρ)) = −3Σ₂.
a = 0, s → 0: ψ_Γ(s/2) = −2/s − γ + O(s), ψ_Γ(1) = −γ: the bracket term is 1/s + O(s); the sum tends to −2Σ₁.
a = 0, s = −1: ψ_Γ(−1/2) − ψ_Γ(1) = 2 − 2 log 2: the bracket term is −1 + log 2; the sum is −3Σ₂.
Finally 2/(ρ(2−ρ)) − 3/((1+ρ)(2−ρ)) = (2(1+ρ) − 3ρ)/(ρ(1+ρ)(2−ρ)) = 1/(ρ(ρ+1)).  ∎

**Corollary 6 (centred form).** For u ≥ 1, with r₁(u) = Σ_{k≥1} u^{−2k}/(2k(2k+1)) ∈ (0, 1 − log 2] and
r₀(u) = Σ_{k≥1} u^{1−2k}/(2k(2k−1)) ∈ (0, log 2]:

    a = 1:  ψ₁(u,χ) = − Σ_ρ (u^{ρ+1} − 1)/(ρ(ρ+1)) − λ₀(u−1) + log u + (1 − log 2) − r₁(u),
    a = 0:  ψ₁(u,χ) = − Σ_ρ (u^{ρ+1} − 1)/(ρ(ρ+1)) − u log u + (1 − b₀)(u−1) + log 2 − r₀(u).

Proof. Insert Lemma 5 in Proposition 4. For a = 1 the constant term becomes
−(2Σ₁ − 3Σ₂) − λ₀ + 1 + b₁ = 1 − log 2; for a = 0 it becomes −(2Σ₁ − 3Σ₂) + (1 − b₀) + λ₋₁ = log 2.
The ranges of r₁, r₀ follow from r₁(1) = Σ(1/(2k) − 1/(2k+1)) = 1 − log 2, r₀(1) = Σ(1/(2k−1) − 1/(2k)) = log 2
and monotonicity. (Both right-hand sides vanish at u = 1, as they must.)  ∎

### 4.5 The zero sum (item 4)

**Proposition 7.** Let χ be primitive modulo f ≥ 3 of parity a, and assume Re ρ = 1/2 for every zero ρ of
ξ(s,χ) (GRH). Then

    C_χ := Σ_ρ 1/|ρ(ρ+1)| ≤ (2/√3)·[ ½ log(f/π) + ½ ψ_Γ((σ₀+a)/2) + Re (L′/L)(σ₀,χ) ]       (4.6)
                          ≤ C(f,a) = (1/√3) log f + c_a,                                   (4.7)

and |Σ₁| ≤ C_χ, |Σ₂| ≤ C_χ.

Proof. Take real parts in (E3a) at a real point s = σ > 1 and use (E3b); both Σ Re 1/(σ−ρ) and Σ Re 1/ρ
converge absolutely (their terms are positive and O(|ρ|^{−2})):

    Σ_ρ Re 1/(σ−ρ) = ½ log(f/π) + ½ ψ_Γ((σ+a)/2) + Re (L′/L)(σ,χ)     (σ > 1 real).           (4.8)

Now write ρ = 1/2 + iγ (this is where GRH enters) and take σ = σ₀, so that A := σ₀ − 1/2 = √3/2:
Re 1/(σ₀−ρ) = A/(A²+γ²), i.e.

    Σ_γ 1/(3/4 + γ²) = (2/√3)·[ ½ log(f/π) + ½ ψ_Γ((σ₀+a)/2) + Re (L′/L)(σ₀,χ) ].             (4.9)

On the other hand |ρ(ρ+1)|² = (1/4+γ²)(9/4+γ²) = γ⁴ + (5/2)γ² + 9/16 ≥ γ⁴ + (3/2)γ² + 9/16 = (3/4+γ²)², so
1/|ρ(ρ+1)| ≤ 1/(3/4+γ²) for every zero (equality only for γ = 0). This gives (4.6). For (4.7) use
|(L′/L)(σ₀,χ)| ≤ Σ Λ(m) m^{−σ₀} = ℓ₀. Finally |2−ρ| = |3/2 − iγ| = |1+ρ|, hence |ρ(2−ρ)| = |ρ(ρ+1)| and
|(1+ρ)(2−ρ)| = 9/4 + γ² ≥ |ρ(ρ+1)|, which gives the bounds for Σ₁, Σ₂.  ∎

Remarks. (i) σ₀ is the best single point: for σ − 1/2 = A the supremum over γ of
(A²+γ²)/(A·|ρ(ρ+1)|) is max(4A/3, 1/A), minimal for A² = 3/4. (ii) The coefficient 1/√3 = 0.5774 of log f
is within 8% of the true density constant (1/2π)∫ dγ/|(1/2+iγ)(3/2+iγ)| = 1/(2·AGM(1/2,3/2)) = 0.5366.
(iii) Numerical values: ψ_Γ(σ₀/2) = −1.2691165, ψ_Γ((σ₀+1)/2) = −0.3107852, log π = 1.1447299, so
c₀ = (2/√3)(−0.5723649 − 0.6345583 + 2.2172075) = 1.1665759 and c₁ = (2/√3)(−0.5723649 − 0.1553926 + 2.2172075)
= 1.7198688.

### 4.6 Pointwise bound for ψ₁

**Corollary 8.** Under the hypotheses of Proposition 7, for every u ≥ 1 and every C ≥ C_χ,

    |ψ₁(u,χ)| ≤ Φ_C(u) := C·(u^{3/2} + 2u − 1) + u log u + (1+ℓ)(u−1) + log 2.            (4.10)

Proof. By GRH |u^{ρ+1}| = u^{3/2}, so |Σ_ρ (u^{ρ+1} − 1)/(ρ(ρ+1))| ≤ (u^{3/2}+1)C_χ. By Lemma 5 and
Proposition 7, with |ℓ₂| ≤ Σ Λ(m)m^{−2} = ℓ: |λ₀| ≤ 1 + ℓ + 2C_χ and |1 − b₀| ≤ 1 + ℓ + 2C_χ. Insert in
Corollary 6. For a = 1: |ψ₁| ≤ C_χ(u^{3/2} + 1 + 2(u−1)) + (1+ℓ)(u−1) + log u + (1 − log 2), using
0 ≤ 1 − log 2 − r₁(u) < 1 − log 2; and log u + 1 − log 2 ≤ u log u + log 2 for u ≥ 1 (true at u = 1, and the
derivative of the difference is log u + 1 − 1/u ≥ 0). For a = 0: |ψ₁| ≤ C_χ(u^{3/2} + 2u − 1) + u log u
+ (1+ℓ)(u−1) + log 2, using 0 ≤ log 2 − r₀(u) < log 2.  ∎

Φ_C′(u) = C(3/2·u^{1/2} + 2) + log u + 2 + ℓ and Φ_C″(u) = (3/4)C u^{−1/2} + 1/u.

### 4.7 Integration against g″

**Proposition 9.** For χ primitive modulo f under GRH, any C ≥ C_χ and T ≥ 2^16:

    |N_Λ| ≤ C·[ (3/4)I(T) + 36.04·T² ] + T²·(3 log L + 26.62).                           (4.11)

Proof. By (4.5) with Φ = Φ_C and two integrations by parts (Φ_C and g are C² on [2,T]):

    ∫₂ᵀ Φ_C g″ = [Φ_C g′ − Φ_C′ g]₂ᵀ + ∫₂ᵀ Φ_C″ g
               = Φ_C(T)g′(T) − Φ_C′(T)g(T) + Φ_C(2)(−g′(2)) + Φ_C′(2)g(2) + (3/4)C·I(T) + I₀(T),

with I₀(T) = ∫₂ᵀ W(u)/(u log u) du. Discard −Φ_C′(T)g(T) < 0. Hence

    |N_Λ| ≤ T + 2g′(T)Φ_C(T) + Φ_C(2)(−g′(2)) + Φ_C′(2)g(2) + (3/4)C·I(T) + I₀(T).        (4.12)

Now use the bounds of 4.3 and Φ_C(2) = C(2√2+3) + 3 log 2 + 1 + ℓ, Φ_C′(2) = C(3/2·√2 + 2) + log 2 + 2 + ℓ:

* Φ_C(2)(−g′(2)) + Φ_C′(2)g(2) < 3T²·[Φ_C(2)/(2 log²2) + Φ_C′(2)/log 2] = T²·(36.03409·C + 25.51664);
* 2g′(T)Φ_C(T) < (6/L)[C(T^{3/2} + 2T) + T L + (1+ℓ)T + log 2], and for T ≥ 2^16 (L ≥ 11.09):
  (6/L)(T^{3/2} + 2T) ≤ 0.00213·T² and T + (6/L)(T L + (1+ℓ)T + log 2) ≤ 7.9·T ≤ 0.00013·T²;
* by (W3), I₀(T) ≤ 3T² ∫₂ᵀ du/(u log u) = 3T²(log L − log log 2) = T²(3 log L + 1.09954).

Adding up: coefficient of C at most (3/4)I(T) + 36.0363·T²; the rest at most T²(3 log L + 26.6164).  ∎

The lower end of the range of integration costs the terms 36.04·C·T² and 25.52·T²: they come from the
size of g″ near u = 2 against the (there very generous) bound Φ_C. They are of relative size about
14·L/√T compared with the main term: 1.5·10⁻⁷ at T = 2^64, but about 15% at T = 2^20.

### 4.8 The denominator (item 7)

**Proposition 10.** Z ≥ Z₀(T), and D ≥ Z₀(T) − 3ωT².

Proof. For a prime 3 ≤ p ≤ T−1, by (W1): W(p) = 1 + ∫_p^{T−1} (−W′(u)) du, and −W′(u) = 6(T−u) − 3 ≥ 3 on
[3, T−1]. Summing over p (the number of primes 3 ≤ p ≤ u is π(u) − 1):

    Z = (π(T−1) − 1) + ∫₃^{T−1} (π(u) − 1)(6(T−u) − 3) du ≥ ∫₁₇^{T−1} (π(u) − 1)(6(T−u) − 3) du,

because the discarded terms are ≥ 0. By (3.5), π(u) > u/log u for u ≥ 17, which gives Z ≥ Z₀(T). The
second claim follows from (4.1).  ∎

(Z₀(T)/Z is 0.917, 0.925, 0.932 at T = 2^20, 2^22, 2^24. At T = 2^64, Z₀(T) is 2.4% below
∫₂ᵀ W(u) du/log u = 1.04393·T³/L, the natural approximation of Z; the loss is about 1/L.)

### 4.9 Assembly

By (4.1), (4.2), (4.3), (4.11) with C = C(f,a) ≥ C_{χ*} (Proposition 7, which needs GRH for L(s,χ*)), and
Proposition 10:

    |N(χ)| ≤ |N_Λ| + 3T²(1 + P(T)) + 3ωT²
           ≤ C(f,a)[(3/4)I(T) + 36.04T²] + T²(3P(T) + 3 log L + 29.62) + 3ωT²
           ≤ C(f,a)·M(T) + R(T) + 3ωT²,
    D ≥ Z₀(T) − 3ωT² > 0.

This is (2.1). (2.2) follows from f ≤ q, c₀ < c₁ < 1.7199 and monotonicity in C.  ∎

## 5. Evaluation at T = 2^64; proof of Corollary A

L = 64 log 2 = 44.3614195558. With mpmath (40 digits):

    I(T)  = 1.135953230·10⁴⁷ = 3.4479946211 · T^{5/2}/L,
    Z₀(T) = 1.442361670·10⁵⁶ = 1.0193432241 · T³/L,
    P(T)·L/√T = 1.25506 + 3.76518·2^{−32/3}·log L = 1.2638444.

Independent check without li: on [2, T−1] the integrand of I is a product of decreasing positive factors,
and the integrand of Z₀ is the product of an increasing and a decreasing factor, so left/right Riemann sums
on a geometric mesh bracket both integrals. With 2·10⁶ mesh points (float64):
1.135940·10⁴⁷ ≤ I(T) ≤ 1.135966·10⁴⁷ and 1.442317·10⁵⁶ ≤ Z₀(T) ≤ 1.442406·10⁵⁶.

Multiply numerator and denominator of (2.2) by L/T^{5/2} and L/T³:

    2^32·δ(q,T) = [ C(q)·2.5859963 + 3.7915335 + 3ω·L/√T ] / [ 1.0193432 − 3ω·L/T ],

where 2.5859963 = (3/4)·3.4479946 + 36.05·L/√T and 3.7915335 = 3·1.2638444 + (3 log L + 29.7)·L/√T
(L/√T = 1.0329·10⁻⁸). With C(q) = (1/√3) log q + 1.7199 and ω ≤ log q/log 3:

    2^32·δ(q,T) ≤ (a·log q + c)/(1 − 3ωL/(1.0193432·T)),
    a = [2.5859963/√3 + 3L/(√T·log 3)]/1.0193432 = 1.4646938,
    c = [1.7199·2.5859963 + 3.7915335]/1.0193432 = 8.0828404.

(With the upper Riemann bound for I and the lower one for Z₀ instead of the li values: a ≤ 1.4647548,
c ≤ 8.0831361.) If log q ≤ 2.94·10⁹ then 3ωL/(1.0193432·T) ≤ 1.9·10⁻⁸, so 2^32·δ ≤ 1.465 log q + 8.1 and
D > 0. If log q > 2.932·10⁹ then (1.465 log q + 8.1)/2^32 > 1 ≥ b(χ). This proves Corollary A.  ∎

The composition of the constant c = 8.08: 4.36 from c₁ = 1.72 (mostly the trivial bound ℓ₀ = 2.217 for
|L′/L(σ₀,χ)|), 3.72 from the prime powers (the true prime-square bias for real χ is about 1.6), less than
10⁻⁶ from everything else. The composition of a = 1.4647: (12/5)/√3 = 1.3856 times
(I·L/T^{5/2}/3.2)/(Z₀·L/T³) = 1.0775/1.0193 = 1.0571 (the weight 1/log u is larger than 1/L on most of the
range).

## 6. Where GRH is used

Only for the primitive character χ* of conductor f | q inducing χ, in the form "every zero ρ of ξ(s,χ*) has
Re ρ = 1/2". Derivation from E1: by E2 the zeros of ξ(s,χ*) are the zeros of L(s,χ*) in 0 < Re s < 1, and E1
with N = f puts them on the line. (Alternatively, from `DirichletLNonvanishingRightOfHalf` for χ* and its
conjugate and the functional equation: a zero of ξ(·,χ*) with Re ρ > 1/2 is a zero of L(·,χ*); one with
Re ρ < 1/2 gives the zero 1−ρ of ξ(·,χ̄*) with real part > 1/2.) It enters at exactly three places:

1. Proposition 7: Re 1/(σ₀−ρ) = A/(A²+γ²) and |ρ(ρ+1)|² = (1/4+γ²)(9/4+γ²), i.e. the comparison of the kernel
   1/|ρ(ρ+1)| with the kernel of the identity (4.8).
2. Proposition 7, last line: |ρ(2−ρ)| = |ρ(ρ+1)| and |(1+ρ)(2−ρ)| ≥ |ρ(ρ+1)| (the constants λ₀, b₀).
3. Corollary 8: |u^{ρ+1}| = u^{3/2}.

Everything else (4.1 to 4.4, Lemma 5, Corollary 6, the calculus of 4.7, 4.8) is unconditional.

## 7. Numerical checks: output of `sampler_bound_A_check.py`

Command: `python3.11 sampler_bound_A_check.py` (one thread, `nice`; 2 to 3.5 minutes on this machine while
its load average was above 150). Nothing was cut short. The bound alone is printed by
`python3.11 sampler_bound_A_check.py --eval LOG2Q [--T-bits 64]`. What the sections test:

* [1] the li closed forms of I, Z₀, I₀ (quadrature at T = 2^20; Riemann brackets at T = 2^64);
* [2] table, thresholds and the constants of Corollary A (asserted, also with the bracket values);
* [3] P(T) ≥ Π₂(T), Z ≥ Z₀(T) with the true values, and the simplifications 36.05, 29.7 of 4.7 and 4.9;
* [4] the identity for ∫Φ_C g″ and the bookkeeping of (4.12) by quadrature (relative error < 10⁻¹⁰);
* [5] Proposition 4, Lemma 5, Corollary 6 and identity (4.9) against zeros |γ| ≤ 60 computed for six primitive
  characters of both parities (three real, two complex, conductors 3, 4, 5, 5, 7, 8). The sharpest test uses
  the once more integrated formula for ψ₂(u) = Σ Λ(m)χ(m)(u−m)²/2, whose truncated zero sum has a tail
  O(u^{5/2} Σ_{|γ|>60} |γ|⁻³): agreement between 5·10⁻⁶ and 7·10⁻³ for u ≤ 10.4 (at most 3·10⁻⁴ for
  u ≤ 5.2), always below a quarter of the estimated truncation error. C_sharp there is a rigorous (under GRH)
  upper bound for C_χ obtained from (4.9) and the computed zeros;
* [6] |ψ₁(u,χ)| ≤ Φ_C(u) (Corollary 8) for all 1971 primitive characters of 46 conductors up to 251 and all
  real u ≤ 2^18, with C = C(f,a) and with C from (4.6) (exact Re L′/L(σ₀,χ)): largest ratio 0.84;
* [7] the sanity experiment requested in the task. "Level 0" is the statement tested: the true b(χ) against
  δ(q′,T′) of (2.2) with the true ω(q′). Levels 1 to 3 are sharper consequences of the same proof.

Largest ratio true/bound in the sanity experiment: **0.3314**, at T′ = 2^24, q′ = 20011 (prime), an odd
primitive character (b = 2.2865·10⁻³, δ = 6.9002·10⁻³). Per T′: 0.2745 (2^20, q′ = 30011), 0.3060 (2^22,
q′ = 7001), 0.3314 (2^24, q′ = 20011). Among imprimitive characters only: 0.3069 (T′ = 2^24, q′ = 470,
conductor 235). The ratio never exceeds 1 at any level.

```
sampler_bound_A_check.py   (mpmath 1.3.0, numpy 2.4.6)
[0] constants
    sigma_0 = (1+sqrt3)/2         = 1.3660254037844386468
    ell_0 = -zeta'/zeta(sigma_0)  = 2.2172075404874574021
    ell   = -zeta'/zeta(2)        = 0.5699609930945328064
    1/sqrt3                       = 0.57735026918962576451
    c_Z(even) = 1.16657587037   c_Z(odd) = 1.7198687399   (Lemma uses 1.7199)
    boundary constants at u=2: coefficient of C*T^2 = 36.0340864  constant*T^2 = 25.51663979
    -3 log log 2 = 1.099538762
[1] closed forms against quadrature (T = 2^20) and Riemann-sum brackets (T = 2^64)
    T=2^20  I(T)   closed form 355818460454583.0   quadrature 355818460454583.0   rel.diff 4.74e-27
    T=2^20  Z0(T)  closed form 8.86856926628942e+16   quadrature 8.86856926628942e+16   rel.diff 5.94e-27
    T=2^20  I0(T)  closed form 9488369553799.35   quadrature 9488369553799.35   rel.diff 4.36e-27
    T=2^64  I(T):  1.135940829e+47 <= 1.135953230e+47 <= 1.135965632e+47   (Riemann brackets, 2000001 points)
    T=2^64  Z0(T): 1.442317435e+56 <= 1.442361670e+56 <= 1.442405906e+56
    T=2^64  I(T)*L/T^(5/2) = 3.44799462105    Z0(T)*L/T^3 = 1.01934322409
[2] the bound for T = 2^64
    delta(q,2^64) <= (a*log q + c)/2^32 / (1 - 3*omega*T^2/Z0),  omega <= log q/log 3
      [mpmath li      ]  a = 1.46469380957   c = 8.08284039608   1 - shrink = 1.894e-8   a/shrink = 1.46469383732   c/shrink = 8.08284054917
      [Riemann bracket]  a = 1.46475472192   c = 8.08313592936   1 - shrink = 1.894e-8   a/shrink = 1.46475474966   c/shrink = 8.08313608246
      of which: (3/4) I / (sqrt3 Z0) * 2^32 = 1.46469357101 ;  prime-power part of c = 3.7195843 ;  c_Z part of c = 4.3632557
    Corollary: b(chi) <= (1.465 log q + 8.1)/2^32 for T = 2^64 and every q >= 3   [checked above]

    log2(q)      log q            delta(q,2^64) [omega=floor(log q/log 3)]   (1.465 log q + 8.1)/2^32
    1024        709.782712893    2.439360102e-7                             2.439906063e-7
    4096        2839.13085157    9.70098242e-7                              9.703046404e-7
    16384       11356.5234063    3.874747169e-6                             3.875560777e-6
    65536       45426.0936252    1.549334288e-5                             1.549658532e-5
    131072      90852.1872504    3.098480382e-5                             3.099128472e-5
    1048576     726817.498003    0.0002478652571                            0.0002479170762
    16777216    11629079.968     0.003965815884                             0.003966644931
    delta(q,2^64) < 0.0004  as long as  log q <= 1172926.94508   (log2 q <= 1692175.887);  from the Corollary: log q <= 1172681.7873   (log2 q <= 1691822.19908)
    delta(q,2^64) < 0.005  as long as  log q <= 14661650.2745   (log2 q <= 21152290.1422);  from the Corollary: log q <= 14658585.9249   (log2 q <= 21147869.2203)
    on the domain log q < 131072 log 2 = 90852.18725 :  delta <= 3.0984804e-5 ;  Corollary: 3.0991285e-5
[3] elementary inequalities used in the proof
    T=2^16: Pi_2(T) = 35.210 <= P(T) = 61.905;   Z = 3.078049e+13 >= Z0(T) = 2.753390e+13  (Z0/Z = 0.8945);   I*L/T^2.5 = 4.8483
    T=2^20: Pi_2(T) = 101.495 <= P(T) = 165.254;   Z = 9.676660e+16 >= Z0(T) = 8.868569e+16  (Z0/Z = 0.9165);   I*L/T^2.5 = 4.3811
    T=2^22: Pi_2(T) = 175.259 <= P(T) = 277.045;   Z = 5.544761e+18 >= Z0(T) = 5.127956e+18  (Z0/Z = 0.9248);   I*L/T^2.5 = 4.2159
    T=2^24: Pi_2(T) = 310.241 <= P(T) = 471.925;   Z = 3.212144e+20 >= Z0(T) = 2.993030e+20  (Z0/Z = 0.9318);   I*L/T^2.5 = 4.0860
    T=2^16: chain_main/T^2 - (3/4)I/T^2 = 36.034237 <= 36.05;   (chain_rest - 3 P T^2)/T^2 - 3 log L = 29.128285 <= 29.7
    T=2^20: chain_main/T^2 - (3/4)I/T^2 = 36.034386 <= 36.05;   (chain_rest - 3 P T^2)/T^2 - 3 log L = 29.25425 <= 29.7
    T=2^22: chain_main/T^2 - (3/4)I/T^2 = 36.034248 <= 36.05;   (chain_rest - 3 P T^2)/T^2 - 3 log L = 29.292602 <= 29.7
    T=2^24: chain_main/T^2 - (3/4)I/T^2 = 36.034167 <= 36.05;   (chain_rest - 3 P T^2)/T^2 - 3 log L = 29.322869 <= 29.7
    T=2^64: chain_main/T^2 - (3/4)I/T^2 = 36.034086 <= 36.05;   (chain_rest - 3 P T^2)/T^2 - 3 log L = 29.511932 <= 29.7
[4] calculus chain: int_2^T Phi(u) g''(u) du (quadrature) against [Phi g' - Phi' g]_2^T + int Phi'' g
    C=0.25: quadrature 114165074336750.0   closed form 114165074336750.0   rel.diff 2.58e-26;   T + g'(T)Phi(T) + integral = 1.14165137091e+14 vs chain 1.14165137091e+14
    C=5.0: quadrature 1.56996331022137e+15   closed form 1.56996331022137e+15   rel.diff 0.0;   T + g'(T)Phi(T) + integral = 1.56996447885e+15 vs chain 1.56996447885e+15
[5] explicit formula for psi_1(u,chi) against zeros (|gamma| <= 60) of six primitive L-functions
  --- chi_{-3}  (f=3, odd, real): 44 zeros (main term of N: 45.0), lowest |gamma| = 8.039737, max|Im Z| = 7.6e-14  [3.2s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.07746, + tail estimate 0.02001 = 0.09747;  right-hand side = 0.09776
      sum 1/|rho(rho+1)|: partial 0.08911, rigorous upper bound C_sharp = 0.11256,  (2/sqrt3)*rhs = 0.11289,  C(f,a) = 2.35415
      L'/L(0,chi) = 0.948199+0.000000j   vs  l2 + 1 - 2 S1 = 0.948872+0.000000j   (S1 tail-corrected)
      b_1(chi)    = 0.143832+0.000000j   vs  l2 + 1 - log2 - 3 S2 = 0.144838+0.000000j
      sum 1/(rho(rho+1)): partial -0.087782+0.000000j + tail estimate -0.02310  vs  closed form from L-values -0.111220+0.000000j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.3e-02/3.1e-05;  u=3.7: 2.6e-02/1.0e-04;  u=5.2: 4.1e-02/2.9e-04;  u=7.9: 2.2e-02/3.8e-03;  u=10.4: 3.3e-02/7.0e-03;  u=20.3: 4.3e-02/7.1e-03;  u=50.1: 4.7e-02/1.0e-01
      largest |diff|/(tail bound): psi_1 0.201, psi_2 0.127  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.4005 (near u=828546);  with C(f,a): 0.0577 (near u=6)
  --- chi_{-4}  (f=4, odd, real): 50 zeros (main term of N: 50.5), lowest |gamma| = 6.020949, max|Im Z| = 5.3e-14  [3.3s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.11244, + tail estimate 0.02133 = 0.13377;  right-hand side = 0.13394
      sum 1/|rho(rho+1)|: partial 0.12897, rigorous upper bound C_sharp = 0.15380,  (2/sqrt3)*rhs = 0.15466,  C(f,a) = 2.52025
      L'/L(0,chi) = 0.783189+0.000000j   vs  l2 + 1 - 2 S1 = 0.783579-0.000000j   (S1 tail-corrected)
      b_1(chi)    = -0.060267+0.000000j   vs  l2 + 1 - log2 - 3 S2 = -0.059685+0.000000j
      sum 1/(rho(rho+1)): partial -0.125486+0.000000j + tail estimate -0.02463  vs  closed form from L-values -0.150309+0.000000j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.2e-02/3.2e-05;  u=3.7: 2.7e-02/2.4e-05;  u=5.2: 8.2e-03/1.7e-04;  u=7.9: 2.9e-02/7.2e-04;  u=10.4: 2.3e-02/6.3e-03;  u=20.3: 2.4e-02/3.0e-02;  u=50.1: 1.3e-02/7.1e-01
      largest |diff|/(tail bound): psi_1 0.184, psi_2 0.217  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.5429 (near u=721266);  with C(f,a): 0.0484 (near u=12)
  --- chi_5     (f=5, even, real): 54 zeros (main term of N: 54.7), lowest |gamma| = 6.648453, max|Im Z| = 1.3e-13  [3.5s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.11251, + tail estimate 0.02236 = 0.13486;  right-hand side = 0.13497
      sum 1/|rho(rho+1)|: partial 0.12924, rigorous upper bound C_sharp = 0.15517,  (2/sqrt3)*rhs = 0.15585,  C(f,a) = 2.09579
      b(chi)      = -0.022025+0.000000j   vs  l2 - 2 S1 = -0.021782+0.000000j   (S1 tail-corrected)
      L'/L(-1,chi)= -0.481316+0.000000j   vs  l2 - (1-log2) - 3 S2 = -0.480955+0.000000j
      sum 1/(rho(rho+1)): partial -0.126506-0.000000j + tail estimate -0.02581  vs  closed form from L-values -0.152439+0.000000j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.4e-02/1.7e-05;  u=3.7: 2.8e-02/1.1e-04;  u=5.2: 2.2e-02/7.3e-05;  u=7.9: 2.1e-02/4.9e-04;  u=10.4: 1.0e-02/4.9e-03;  u=20.3: 7.5e-02/7.9e-03;  u=50.1: 2.0e-01/3.2e-01
      largest |diff|/(tail bound): psi_1 0.185, psi_2 0.094  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.6275 (near u=3088);  with C(f,a): 0.1427 (near u=60)
  --- chi mod 5 with chi(2)=i (odd, complex): 55 zeros (main term of N: 54.7), lowest |gamma| = 4.132904, max|Im Z| = 1.7e-13  [6.3s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.15172, + tail estimate 0.02236 = 0.17408;  right-hand side = 0.17407
      sum 1/|rho(rho+1)|: partial 0.17316, rigorous upper bound C_sharp = 0.19897,  (2/sqrt3)*rhs = 0.20100,  C(f,a) = 2.64908
      L'/L(0,chi) = 0.647790-0.088336j   vs  l2 + 1 - 2 S1 = 0.647777-0.088344j   (S1 tail-corrected)
      b_1(chi)    = -0.236108-0.071933j   vs  l2 + 1 - log2 - 3 S2 = -0.236131-0.071933j
      sum 1/(rho(rho+1)): partial -0.164946+0.016411j + tail estimate -0.02581  vs  closed form from L-values -0.190751+0.016403j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.5e-02/4.5e-06;  u=3.7: 2.4e-02/2.2e-04;  u=5.2: 2.5e-02/1.2e-04;  u=7.9: 2.8e-02/2.5e-03;  u=10.4: 2.4e-02/4.8e-03;  u=20.3: 1.1e-01/2.1e-02;  u=50.1: 4.2e-01/3.4e-01
      largest |diff|/(tail bound): psi_1 0.192, psi_2 0.100  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.4991 (near u=605778);  with C(f,a): 0.0449 (near u=10)
  --- cubic chi mod 7 (even, complex): 61 zeros (main term of N: 61.2), lowest |gamma| = 4.356402, max|Im Z| = 1.8e-13  [7.6s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.16284, + tail estimate 0.02390 = 0.18674;  right-hand side = 0.18671
      sum 1/|rho(rho+1)|: partial 0.18617, rigorous upper bound C_sharp = 0.21374,  (2/sqrt3)*rhs = 0.21560,  C(f,a) = 2.29005
      b(chi)      = -0.220788+0.072253j   vs  l2 - 2 S1 = -0.220850+0.072261j   (S1 tail-corrected)
      L'/L(-1,chi)= -0.733846+0.059362j   vs  l2 - (1-log2) - 3 S2 = -0.733943+0.059362j
      sum 1/(rho(rho+1)): partial -0.178641-0.012899j + tail estimate -0.02760  vs  closed form from L-values -0.206205-0.012891j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.6e-02/2.8e-05;  u=3.7: 2.6e-02/2.9e-04;  u=5.2: 3.6e-02/1.5e-04;  u=7.9: 3.7e-02/8.5e-04;  u=10.4: 2.9e-02/6.8e-03;  u=20.3: 9.3e-03/2.9e-02;  u=50.1: 7.0e-02/4.0e-01
      largest |diff|/(tail bound): psi_1 0.189, psi_2 0.108  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.5121 (near u=2140);  with C(f,a): 0.1267 (near u=40)
  --- chi_8     (f=8, even, real): 64 zeros (main term of N: 63.7), lowest |gamma| = 4.899974, max|Im Z| = 6.5e-14  [4.1s]
      zero-sum identity (4.9) at sigma_0: sum_{|gamma|<=H} = 0.17766, + tail estimate 0.02452 = 0.20218;  right-hand side = 0.20204
      sum 1/|rho(rho+1)|: partial 0.20315, rigorous upper bound C_sharp = 0.23131,  (2/sqrt3)*rhs = 0.23330,  C(f,a) = 2.36714
      b(chi)      = -0.296464+0.000000j   vs  l2 - 2 S1 = -0.296779-0.000000j   (S1 tail-corrected)
      L'/L(-1,chi)= -0.826574+0.000000j   vs  l2 - (1-log2) - 3 S2 = -0.827051+0.000000j
      sum 1/(rho(rho+1)): partial -0.195111-0.000000j + tail estimate -0.02831  vs  closed form from L-values -0.223257+0.000000j
      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  u=2.5: 2.5e-02/4.1e-05;  u=3.7: 2.6e-02/4.6e-05;  u=5.2: 4.2e-02/5.9e-05;  u=7.9: 1.4e-02/9.5e-04;  u=10.4: 4.1e-02/2.4e-03;  u=20.3: 1.9e-03/6.3e-03;  u=50.1: 1.8e-02/1.5e-01
      largest |diff|/(tail bound): psi_1 0.181, psi_2 0.039  (must be < 1)
      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: 0.5961 (near u=12712);  with C(f,a): 0.1345 (near u=78)
[6] |psi_1(u,chi)| <= Phi(u) for 2 <= u <= 262144, all primitive characters of the listed conductors
    1971 primitive characters, conductors 3..251
    largest ratio with C(f,a):                         0.4808  at (f, parity, u) = (211, 1, 208230)
    largest ratio with C from exact Re L'/L(sigma_0):  0.8404  at (f, parity, u) = (19, 1, 96288)
[7] SANITY EXPERIMENT: true b(chi) against the Lemma evaluated at (q', T')
    self-test of the character machinery (FFT sums, multiplicativity, conductors, parities, L'/L): ok
    663 moduli between 3 and 51051: every q' in [3,600], and selected primes, prime powers and composites with many prime factors
    bounds compared with the true value:
      level 0: delta(q',T') of Lemma A (the statement to be tested)
      level 1: the same with C(f,a) for the conductor f and the parity a of chi
      level 2: primitive chi only, C from the exact value of Re L'/L(sigma_0,chi)   (formula (4.6))
      level 3: diagnostic; level 2 (level 1 if chi is imprimitive) and every auxiliary estimate replaced by the
               exact quantity: true denominator, exact prime-power sum, exact boundary terms, exact W_q
    T' = 2^20: 82024 odd primes, 355875 nonprincipal characters of which 108526 imprimitive   [7.9s]
       q'      phi(q')  primitive   max b(chi)      delta(q',T')    ratio
       3       2        1           1.753246e-03    1.478628e-02    0.1186
       4       2        1           1.746246e-03    1.532256e-02    0.1140
       5       4        3           1.838168e-03    1.580559e-02    0.1163
       8       4        2           1.856815e-03    1.670563e-02    0.1111
       15      8        3           1.867829e-03    1.803565e-02    0.1036
       105     48       15          3.425278e-03    2.195672e-02    0.1560
       256     128      64          3.702487e-03    2.362097e-02    0.1567
       1001    720      495         6.323552e-03    2.645631e-02    0.2390
       1155    480      135         5.285548e-03    2.678007e-02    0.1974
       2310    480      0           5.285548e-03    2.816335e-02    0.1877
       4096    2048     1024        6.818803e-03    2.915324e-02    0.2339
       5625    3000     1600        6.937534e-03    2.986279e-02    0.2323
       10007   10006    10005       7.731277e-03    3.097398e-02    0.2496
       30011   30010    30009       9.104148e-03    3.316551e-02    0.2745
       30030   5760     0           7.398504e-03    3.332051e-02    0.2220
       51051   23040    7425        8.112652e-03    3.437949e-02    0.2360
       largest ratio true/bound, level 0: 0.2745  at {'T': '2^20', 'q': 30011, 'conductor': 30011, 'parity': 1, 'b': 0.009104147722804, 'bound': 0.03316550587776348}
       largest ratio true/bound, level 1: 0.2745  at {'T': '2^20', 'q': 30011, 'conductor': 30011, 'parity': 1, 'b': 0.009104147722804, 'bound': 0.03316539783761922}
       largest ratio true/bound, level 2: 0.3586  at {'T': '2^20', 'q': 435, 'conductor': 435, 'parity': 1, 'b': 0.006156174587227402, 'bound': 0.017168392118320275}
       largest ratio true/bound, level 3: 0.6027  at {'T': '2^20', 'q': 5, 'conductor': 5, 'parity': 0, 'b': 0.0018381684085915706, 'bound': 0.0030499732661454578}
       largest ratio true/bound, level 0, imprimitive characters only: 0.2397  at {'T': '2^20', 'q': 6002, 'conductor': 3001, 'parity': 1, 'b': 0.007178495927742792, 'bound': 0.029953935690627875}
    T' = 2^22: 295946 odd primes, 355875 nonprincipal characters of which 108526 imprimitive   [5.5s]
       q'      phi(q')  primitive   max b(chi)      delta(q',T')    ratio
       3       2        1           8.680044e-04    6.712443e-03    0.1293
       4       2        1           9.008923e-04    6.964595e-03    0.1294
       5       4        3           8.691094e-04    7.178581e-03    0.1211
       8       4        2           9.283135e-04    7.597099e-03    0.1222
       15      8        3           9.589097e-04    8.191464e-03    0.1171
       105     48       15          1.701172e-03    9.977559e-03    0.1705
       256     128      64          2.120072e-03    1.075962e-02    0.1970
       1001    720      495         2.942440e-03    1.203515e-02    0.2445
       1155    480      135         2.622618e-03    1.217615e-02    0.2154
       2310    480      0           2.622618e-03    1.280868e-02    0.2048
       4096    2048     1024        3.322659e-03    1.328964e-02    0.2500
       5625    3000     1600        3.463531e-03    1.359996e-02    0.2547
       10007   10006    10005       3.998075e-03    1.411520e-02    0.2832
       30011   30010    30009       4.296918e-03    1.511740e-02    0.2842
       30030   5760     0           3.542383e-03    1.515977e-02    0.2337
       51051   23040    7425        4.342101e-03    1.564400e-02    0.2776
       largest ratio true/bound, level 0: 0.3060  at {'T': '2^22', 'q': 7001, 'conductor': 7001, 'parity': 1, 'b': 0.0042189685929078695, 'bound': 0.013789216501510252}
       largest ratio true/bound, level 1: 0.3060  at {'T': '2^22', 'q': 7001, 'conductor': 7001, 'parity': 1, 'b': 0.0042189685929078695, 'bound': 0.013789167093940733}
       largest ratio true/bound, level 2: 0.3887  at {'T': '2^22', 'q': 148, 'conductor': 148, 'parity': 1, 'b': 0.0028176682203032446, 'bound': 0.007249197596521078}
       largest ratio true/bound, level 3: 0.6703  at {'T': '2^22', 'q': 3, 'conductor': 3, 'parity': 1, 'b': 0.0008680043659570175, 'bound': 0.0012950173333275824}
       largest ratio true/bound, level 0, imprimitive characters only: 0.2584  at {'T': '2^22', 'q': 296, 'conductor': 148, 'parity': 1, 'b': 0.0028176682203033, 'bound': 0.010902505240383633}
    T' = 2^24: 1077870 odd primes, 355875 nonprincipal characters of which 108526 imprimitive   [17.5s]
       q'      phi(q')  primitive   max b(chi)      delta(q',T')    ratio
       3       2        1           4.298379e-04    3.120457e-03    0.1377
       4       2        1           4.272855e-04    3.241116e-03    0.1318
       5       4        3           4.440312e-04    3.339732e-03    0.1330
       8       4        2           4.717407e-04    3.538653e-03    0.1333
       15      8        3           4.414035e-04    3.814151e-03    0.1157
       105     48       15          8.593282e-04    4.652283e-03    0.1847
       256     128      64          1.088782e-03    5.026340e-03    0.2166
       1001    720      495         1.236447e-03    5.620175e-03    0.2200
       1155    480      135         1.276537e-03    5.684440e-03    0.2246
       2310    480      0           1.276537e-03    5.981980e-03    0.2134
       4096    2048     1024        1.691597e-03    6.216489e-03    0.2721
       5625    3000     1600        1.636806e-03    6.358332e-03    0.2574
       10007   10006    10005       1.976911e-03    6.602772e-03    0.2994
       30011   30010    30009       2.248512e-03    7.074216e-03    0.3178
       30030   5760     0           1.873881e-03    7.085853e-03    0.2645
       51051   23040    7425        2.104604e-03    7.313631e-03    0.2878
       largest ratio true/bound, level 0: 0.3314  at {'T': '2^24', 'q': 20011, 'conductor': 20011, 'parity': 1, 'b': 0.002286536549682932, 'bound': 0.006900246074526213}
       largest ratio true/bound, level 1: 0.3314  at {'T': '2^24', 'q': 20011, 'conductor': 20011, 'parity': 1, 'b': 0.002286536549682932, 'bound': 0.006900222832810379}
       largest ratio true/bound, level 2: 0.4498  at {'T': '2^24', 'q': 235, 'conductor': 235, 'parity': 1, 'b': 0.0016244673710201767, 'bound': 0.003611269655388644}
       largest ratio true/bound, level 3: 0.7229  at {'T': '2^24', 'q': 3, 'conductor': 3, 'parity': 1, 'b': 0.00042983793880006576, 'bound': 0.0005945912830469308}
       largest ratio true/bound, level 0, imprimitive characters only: 0.3069  at {'T': '2^24', 'q': 470, 'conductor': 235, 'parity': 1, 'b': 0.0016244673710201767, 'bound': 0.005292809092769339}
    OVERALL (1067625 character sums, 325578 of them for imprimitive characters)
       level 0, imprimitive characters only: largest ratio true/bound = 0.3069  at {'T': '2^24', 'q': 470, 'conductor': 235, 'parity': 1, 'b': 0.0016244673710201767, 'bound': 0.005292809092769339}
       level 0: largest ratio true/bound = 0.3314  at {'T': '2^24', 'q': 20011, 'conductor': 20011, 'parity': 1, 'b': 0.002286536549682932, 'bound': 0.006900246074526213}
       level 1: largest ratio true/bound = 0.3314  at {'T': '2^24', 'q': 20011, 'conductor': 20011, 'parity': 1, 'b': 0.002286536549682932, 'bound': 0.006900222832810379}
       level 2: largest ratio true/bound = 0.4498  at {'T': '2^24', 'q': 235, 'conductor': 235, 'parity': 1, 'b': 0.0016244673710201767, 'bound': 0.003611269655388644}
       level 3: largest ratio true/bound = 0.7229  at {'T': '2^24', 'q': 3, 'conductor': 3, 'parity': 1, 'b': 0.00042983793880006576, 'bound': 0.0005945912830469308}

total time 202.1s
RESULT: all checks passed; largest ratio true/bound in the sanity experiment = 0.3314
exit code 0
```

## 8. Weakest steps (self-criticism)

1. **The explicit formula (Proposition 4) is the only deep analytic input besides E1 and it is not
   formalized.** I rely on a published statement (E4, whose own proof is a list of residues), on my
   re-derivation of every residue, and on standard growth bounds for L′/L in the contour shift, which are
   sketched in 4.4(b) with unspecified absolute constants (only their qualitative form matters, since those
   contributions tend to 0). A referee should re-check the two double poles (s = −1 for odd, s = 0 for even
   characters) and Lemma 5. Numerical evidence: section 7 [5] reproduces ψ₁ and ψ₂ from 44 to 64 computed
   zeros for six characters of both parities; a wrong sign or constant of size ≥ 10⁻³ in Proposition 4,
   Lemma 5 or Corollary 6 would have shown up. That test covers small conductors only.
2. **E3 was not read in the cited book.** The equation numbers (17), (18) of Davenport's chapter 12 are from
   memory. The content was read in a set of lecture notes and (4.9), which is their combination under GRH,
   is confirmed numerically to 3·10⁻⁴ (limited by the estimated tail of the zero sum).
3. **E5 was not read in the PDF**, only as an OCR snippet from a search engine and in a secondary source.
   (3.5) is used in the denominator and matters linearly: if only π(u) ≥ c·u/log u were available, the bound
   would be multiplied by 1/c. The script confirms Z ≥ Z₀(T) with the true Z for T ≤ 2^24, not for T = 2^64.
4. **Numerics at T = 2^64.** I(T) and Z₀(T) are evaluated with mpmath's `li` at 40 digits; the cross-check
   by monotone Riemann sums is in float64 without interval arithmetic (I allowed 10⁻¹² for rounding, not
   proved). The constants 1.465 and 8.1 of Corollary A have a margin of 2·10⁻⁴ relative over the li values
   and 1.7·10⁻⁴ over the bracket values, far above any rounding effect.
5. **The end-to-end experiment is not sharp.** Its largest ratio is 0.33, so by itself it would not detect
   an error of less than a factor 3 in the main constant. The reasons are structural: the triangle
   inequality over zeros, the bound ℓ₀ for |L′/L(σ₀,χ)| (it contributes 2.56 to C(f,a), which is most of
   C for small conductors and still a third of it at q′ = 5·10⁴), and the lower-order terms at small T′
   (33% of δ at T′ = 2^20, 24% at 2^24; mostly the prime-power term P(T)). The sharp tests are the ones on the
   single steps: [4] (exact), [5] (10⁻⁴), [6] (ratio 0.84 with (4.6): an error making the bound of
   Corollary 8 too small by more than 16% at that point would have produced a violation), and level 3 of
   [7] (ratio 0.72, dominated by the prime-square bias of real characters, which checks 4.2). Nothing tests the regime of the application
   (log f ≈ 10⁵) numerically; there the statement rests on the proof alone.
6. **Slack (not errors).** (a) 1/√3 instead of 0.5366 in Proposition 7 (8%; a positive combination of (4.8)
   at several points would recover most of it). (b) The route itself: bounding |ψ₁| pointwise loses the
   factor |ρ+2| that the second-order vanishing of the weight at T would give; the bound uses
   (12/5)Σ1/|ρ(ρ+1)| where the true main term is |Σ 6T^{ρ−1/2}/(ρ(ρ+1)(ρ+2))|. Leading coefficients of
   log f/√T, before the common factor 1.057 from 1/log u: here (12/5)/√3 = 1.386; this route with an optimal
   kernel comparison (12/5)·0.5366 = 1.288; a treatment keeping 1/(ρ+2) could approach
   6·(1/2π)∫dγ/|(1/2+iγ)(3/2+iγ)(5/2+iγ)| = 6·0.17599 = 1.056 (a density computation, not proved here).
   (c) (3.5) loses 2.4% in the denominator. (d) Prime powers: factor 2.3 on a term of size 1.6/√T.
   (e) The constant c₁ = 1.72 is far from the truth for small conductors. None of this matters for the
   target: the margin is a factor 12.9.
7. **Hypotheses on the sampler.** The lemma is about the exact law μ(p) ∝ w(p) on odd primes below T,
   conditioned on p ∤ q. It says nothing if the implementation departs from SPEC 2.3 (for example a biased
   reduction of the random words, or discarding small primes); any such change needs its own argument.
8. **Uniformity.** The statement is for one character at a time and needs GRH only for L(s,χ*); nothing
   is claimed about sums over several characters. T is assumed to be an integer ≥ 2^16; the simplified
   constants 36.05 and 29.7 use T ≥ 2^16 (checked analytically in 4.7 and numerically in [3]).

## 9. Remarks

* **Specification.** I found no error in SPEC sections 1 and 2 as far as this lemma is concerned. The target
  "δ(N) ≤ 4·10⁻⁴ on 2^64 < N < 2^131072" of SPEC 2.5 holds with δ(N) ≤ 3.10·10⁻⁵, provided the second
  derivation and the referees confirm it. Lemma A is stated for every modulus q ≥ 3, so it also covers
  characters whose modulus is a divisor or a multiple of N.
* **Possible improvement of the denominator** (not used): Theorem 1 of the same paper of Rosser and
  Schoenfeld is, from memory, π(x) > (x/log x)(1 + 1/(2 log x)) for x ≥ 59 (UNVERIFIED); it would lower a
  by about 1.1%.
* **A pitfall for anyone re-checking with mpmath 1.3.0:** `mpmath.dirichlet(s, chi, derivative=2)` silently
  returns L(s,χ) itself (only derivative 0 and 1 are implemented, larger than 2 raises an error, 2 falls
  through). The script therefore differentiates L′ numerically to get the constants b₀, b₁.
* **For the paper**, the statement to quote is Corollary A; a = 1.465 is not optimal (see 8.6) and c = 8.1
  is irrelevant for N > 2^64 (a·log N > 65).
