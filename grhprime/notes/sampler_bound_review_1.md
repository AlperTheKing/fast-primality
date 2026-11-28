# Bias lemma: referee report 1 (lens: analytic rigour)

Date: 27 Nov 2026.
Reviewed: `notes/sampler_bound_A.md` with `sampler_bound_A_check.py` (derivation A), `notes/sampler_bound_B.md`
with `sampler_bound_B_check.py` (derivation B).
Own scripts and their outputs: `notes/sampler_review_1/` (list in section 11). Nothing in my scripts is imported
from the authors' scripts.

Notation as in the task: T integer, w(m) = (T-m)^3 - (T-m-1)^3, chi nonprincipal mod q, chi* the primitive
character of conductor f | q inducing chi, a in {0,1} its parity, b(chi) the conditional mean over the odd
primes p < T not dividing q.

## 0. Verdict

1. **Lemma A and Corollary A are correct as stated. Lemma B and Corollaries B1, B2, B3 are correct as stated.**
   I went through both proofs line by line, re-derived every formula by hand, recomputed every constant with
   independent code and tried to break each step. I found no mathematical error and no wrong constant.
2. **A and B do not disagree.** They bound the same quantity by two different valid expressions. B keeps the
   factor 1/(rho+2) that A gives away (A bounds psi_1 pointwise, B integrates the explicit formula against the
   weight), so B has the smaller slope; A has the smaller constant term and no restriction on q:

       T = 2^64:   (A)  b(chi) <= (1.465  log q +  8.1)/2^32      every q >= 3
                   (B)  b(chi) <= (1.3023 log q + 10.9)/2^32      3 <= q, log q <= 2^25 log 2

   (B) is the smaller one exactly when log q > 17.21. A's bound is B's bound with 1/|rho+2| replaced by its
   maximum 2/5 (and a better denominator); this consistency is checked in section 5.
3. **Statement that may be used: section 8.** On the program domain 2^64 < N < 2^131072 it gives
   delta(N) < 2.7551e-5 (from B), and independently delta(N) < 3.0992e-5 (from A). The target 4e-4 of SPEC 2.5
   holds with a factor 14.5 (resp. 12.9).
4. **Corrections:** none to any lemma or corollary. Three cosmetic slips (section 7), one of them in a number
   that could be quoted (an exponent in B, section 0, wrong in the 8th digit).
5. **What the result is conditional on, and what I could not check at the source** (details in sections 2, 10):
   GRH for L(s, chi*) (used as a hypothesis, as instructed; the Lean proof was not checked); the Hadamard
   partial-fraction formula (H1) (read in two sources that quote the textbook, not in the textbook);
   Rosser-Schoenfeld (3.5), (3.6) (not read in the original paper by me; corroborated, section 2.4).
   The regime of the application (log f about 1e5) cannot be tested numerically by anyone; there the lemma rests
   on the proofs.

## 1. What was done

1. Both notes read line by line; every displayed formula recomputed by hand (derivatives of the weights,
   partial summations, all residues including the two double poles, Lemma 5 of A, the kernel inequalities, the
   moment bounds of B, the bounds for the trivial-zero terms U_m of B, the closed forms and their evaluation).
2. External statements compared with sources that I opened myself (section 2).
3. A proof that the explicit formula of A (= the published lemma A cites) and the new explicit formula of B
   are one and the same formula (section 5), by hand and by machine.
4. All constants and the whole evaluation at T = 2^64 recomputed; I(T), Z0(T) (A) and J(T) (B) enclosed with
   interval arithmetic from a series for Ei that I summed myself (no library li); the final constants of
   Corollary A and Corollary B2 evaluated entirely in interval arithmetic (`r1_constants.py`).
5. The analytic inputs tested against zeros computed by my own code for seven primitive characters, three of
   which are of a type neither author tested (prime-power conductor 9, composite conductor 12, conductor 13)
   (`r1_explicit_formula.py`).
6. An independent end-to-end experiment (own character machinery: mixed-radix discrete logarithms and an
   n-dimensional FFT, validated by brute force), 21.4 million triples (T', q', chi), including T' that are not
   powers of two, q' > T', q' = T', even q', prime powers, imprimitive characters; and the intermediate
   statements Proposition 9 (A) and Proposition 6.1 (B) for prime moduli (`r1_bias_experiment.py`).
7. Both authors' scripts re-run unchanged. Their outputs agree with the outputs pasted in the notes in every
   line (A: 194 lines, B: 243 lines; only the timings differ). Files `rerun_A_output.txt`, `rerun_B_output.txt`.

Computations were modest (one thread each, at most two at a time, machine load average 145 to 160); nothing was
cut short.

## 2. External results: exact statements and verification status

"Read" means: I obtained the file in this session, extracted its text locally and read the passage myself.
"Consulted" means: accessed through a page-fetching tool that answers questions about a page (weaker: I did not
see the raw page). UNVERIFIED is said explicitly.

### 2.1 GRH (hypothesis)

`sources/lean_src/lean/src/Statements.lean` (path relative to the Riemann project directory; read):

    def DirichletLZerosOnLine : Prop :=
      ∀ (N : ℕ) [NeZero N] (χ : DirichletCharacter ℂ N) (s : ℂ),
        0 < s.re → s.re < 1 → DirichletCharacter.LFunction χ s = 0 → s.re = 1 / 2

and `Main.lean` (read): `theorem LFunction_eq_zero_re : DirichletLZerosOnLine := claimAll.2.1`. Both notes use it
only with N = f and chi = chi* (the weaker `PrimitiveDirichletLZerosOnLine` of the same file suffices).
I did not check the Lean proof. (A text search of the 175187 `.lean` files below `lean/src` found no `sorry` and
no line beginning with `axiom`; that is not a verification.) Everything below is conditional on:
"every zero of L(s, chi*) with 0 < Re s < 1 has real part 1/2".

### 2.2 Hadamard product, partial fractions (A: E2, E3; B: H1, H2, H3)

For chi primitive mod f >= 3, xi(s,chi) = (f/pi)^((s+a)/2) Gamma((s+a)/2) L(s,chi) is entire of order 1, and

    (H1)  L'/L(s,chi) = -(1/2) log(f/pi) - (1/2) psi((s+a)/2) + B(chi) + sum_rho ( 1/(s-rho) + 1/rho ),
    (H2)  Re B(chi) = - sum_rho Re(1/rho),

rho over the zeros of xi(s,chi) with multiplicity (psi = digamma).

* H. Davenport, Multiplicative Number Theory, 3rd ed. (rev. H. L. Montgomery), Springer GTM 74, 2000, chapter 12.
  **Not opened by me.** The equation numbers (17), (18) quoted by both notes remain UNVERIFIED. (A web search
  returned a snippet of another paper citing "Eqs. (17), (18), Chapter 12, p. 83" of this book for exactly
  (H1), (H2); I could not open that passage, so this is hearsay.)
* N. D. Elkies, lecture notes "Math 259: Introduction to Analytic Number Theory. The asymptotic formula for
  primes in arithmetic progressions; the Extended Riemann Hypothesis",
  https://people.math.harvard.edu/~elkies/M259.06/pnt_q.pdf (read). Formula (1): "xi(s,chi) = xi(0,chi) e^{Bs}
  prod_rho (1 - s/rho) e^{s/rho}"; formula (3): "L'/L(s,chi) = B - (1/2) log(q/pi) - (1/2) Gamma'/Gamma((s+a)/2)
  + sum_rho (1/(s-rho) + 1/rho)"; Exercise 1: "Show that the real part of the term B of (2) is
  -sum_rho Re(1/rho). Conclude that Re(B) < 0. [Davenport 1967, page 85.]" This is (H1) and (H2).
* Y. Lamzouri, X. Li, K. Soundararajan, "Conditional bounds for the least quadratic non-residue and related
  problems", arXiv:1309.3595v3 (read, pages 4 and 5): xi(s,chi) = (q/pi)^(s/2) Gamma((s+a)/2) L(s,chi),
  functional equation xi(s,chi) = eps_chi xi(1-s, chi-bar) with |eps_chi| = 1 (the conjugation bar is lost in
  the extracted text), (2.3) the Hadamard product with
  constants A(chi), B(chi), and (2.4) "Re(B(chi)) = Re(B(chi-bar)) = Re xi'/xi(0,chi) = -sum Re(1/rho_chi)",
  introduced by "Recall from Chapter 12 of [8]" ([8] = the book above). The journal reference given in note B
  (Math. Comp. 84 (2015), 2391-2412) is UNVERIFIED by me as well; it is not used.
* (H2) re-derived (it needs only the product formula and the functional equation):
  xi'/xi(s,chi) = B(chi) + sum(1/(s-rho) + 1/rho), so B(chi) = xi'/xi(0,chi). The functional equation gives
  xi'/xi(s,chi) = -xi'/xi(1-s,chi-bar); the zeros of xi(.,chi-bar) are the conjugates rho-bar, and
  B(chi-bar) = conj B(chi). At s = 0: B(chi) = -conj B(chi) - sum_rho (1/(1-rho-bar) + 1/rho-bar), the series
  being absolutely convergent (terms 1/(rho-bar(1-rho-bar))). Real parts: 2 Re B = -sum Re 1/(1-rho) - sum Re 1/rho,
  and rho -> 1 - rho-bar permutes the zeros of xi(.,chi), so sum Re 1/(1-rho) = sum Re 1/(1-rho-bar) = sum Re 1/rho.
* Consequence used by both notes (A (4.8), B Lemma 5.1): for real sigma > 1,
  sum_rho Re 1/(sigma-rho) = Re xi'/xi(sigma,chi) = (1/2) log(f/pi) + (1/2) psi((sigma+a)/2) + Re L'/L(sigma,chi).
  **Numerical test (mine):** seven characters, sigma in {sigma_0, 5/4, 3/2, 2}: the two sides agree to relative
  3.4e-6 ... 6.3e-5 (zeros with |gamma| <= 60 plus a tail estimate with the boundary term of the partial
  summation; without that boundary term the agreement is 1.4e-5 ... 3e-3, as in the authors' tests). With
  log(f/(2 pi)) in place of log(f/pi) the right side would move by 0.35 (it becomes negative for f <= 5).
  The normalisation of xi was tested separately: W^(-1/2) xi(1/2+it,chi) is real to 2.5e-21 for all seven
  characters, W = tau(chi)/(i^a sqrt f).
* (H3) sum |rho|^(-1-eps) < infinity: order 1; standard; also a consequence of the zero count
  N(T,chi) << T log(fT). Not looked up.

Status: (H1) accepted on the two sources read plus the numerical test; (H2) proved above.

### 2.3 Explicit formula for psi_1 (A: E4)

A. W. Dudek, L. Grenié, G. Molteni, "Explicit short intervals for primes in arithmetic progressions on GRH",
arXiv:1606.08616v2 (14 Jan 2019), Int. J. Number Theory (2019), DOI 10.1142/S1793042119500441 (arXiv version
read, pages 3 and 4; volume and pages of the journal version not checked). Formula (2.2) "which holds for all
x >= 1", Lemma 2.1 with (2.3), the constants r, r' and the function R^(1), and the proof (list of residues:
"when a_chi = 1, the pole at s = 0 is simple and its contribution ... is -L'/L(0,chi*) x, while the one in
s = -1 ... is a double pole with contribution 1 - alpha + log x"; "when a_chi = 0, the pole at s = -1 is simple
and its contribution ... is L'/L(-1,chi*), while the one in s = 0 ... is double and its contribution is
x(1 + beta - log x)") are quoted correctly in note A, and Proposition 4 of A is this lemma with alpha = -b_1,
beta = -b_0.

### 2.4 Primes (A: E5; B: E1)

J. B. Rosser, L. Schoenfeld, "Approximate formulas for some functions of prime numbers", Illinois J. Math. 6
(1962), 64-94, DOI 10.1215/ijm/1255631807, Corollary 1: (3.5) x/log x < pi(x) for 17 <= x; (3.6)
pi(x) < 1.25506 x/log x for 1 < x.
**UNVERIFIED against the original by me** (Project Euclid returned an empty page to my tools, the web archive is
blocked). What I have instead:
* a search-engine OCR snippet of the paper with exactly these two lines and ranges; the article
  "Prime-counting function" of Wikipedia (consulted) with the same inequalities, ranges and reference, and the
  remark that 1.25506 is 30 log 113/113; note B reports having read an OCR of page 69;
* P. Dusart, "Estimates of some functions over primes without R.H.", arXiv:1002.0442v1 (read, Theorem 6.9,
  (6.5)): "x/ln x (1 + 1/ln x) <= pi(x) for x >= 599" and "pi(x) <= x/ln x (1 + 1.2762/ln x) for x > 1". The first
  implies (3.5) for x >= 599; the second implies (3.6) for x >= 149 (1 + 1.2762/ln x < 1.25506 iff
  ln x > 5.0036, i.e. x > 148.94);
* direct computation (mine): (3.5) for every real 17 <= x < 2^26 and (3.6) for every real 1 < x < 2^26, checked
  at the ends of the intervals between consecutive primes (pi is constant there and x/log x is monotone);
  the maximum of pi(p) log p/p is 1.255059, attained at p = 113 (it equals 30 log 113/113).
So the two inequalities hold for all x by sources I read plus computation, independently of the 1962 paper:
(3.5) for x < 2^26 by computation and for x >= 599 by Dusart; (3.6) for x < 2^26 by computation and for x >= 149
by Dusart. (Dusart's paper is a preprint; its published version was not consulted.)

### 2.5 Digamma (A: E6; B: H4)

psi(1) = -gamma, psi(1/2) = -gamma - 2 log 2, psi(3/2) = psi(-1/2) = 2 - gamma - 2 log 2, and the series
psi(z) = -gamma + sum_{k>=0} (1/(k+1) - 1/(k+z)) (DLMF 5.7.6 as cited by B; page not re-opened by me). Checked
numerically to 1e-50 (special values) and 1e-18 (the series in the form used in B, Step 1, at six complex points).

## 3. Note A, step by step

| Place | Content | Verdict | What I checked |
|---|---|---|---|
| 1, (W1)-(W3) | elementary facts on W(u) = 3(T-u)^2 - 3(T-u) + 1 | correct | expanded: W(2) = 3T^2-15T+19, W(3) = 3T^2-21T+37, W(4) = 3T^2-27T+61, minimum 1/4 at u = T-1/2 |
| 4.1 | chi -> chi*, primes dividing q: abs(N(chi)) <= abs(N*) + W_q, D = Z - W_q, W_q < 3 omega T^2 | correct | chi(p) = chi*(p) for p not dividing q; omega counts odd primes < T dividing q, so omega <= log q/log 3 also for even q. Nothing relates q to T; q need not be prime, odd, or squarefree |
| 4.2 | prime powers, p = 2, m = T | correct | Lambda(m) g(m) = W(p^k)/k; the terms p = 2 and m = T cost W(2) + 1 < 3T^2; Pi_2(T) < P(T) uses (3.6) at T^(1/2) and T^(1/3) and sum_{3<=k<=K} 1/k <= log(K/2). Checked numerically for eight T' (three of them not powers of 2: the prime 65537, 10^5 and 3^11) |
| 4.3 | N_Lambda = g(T) psi(T) - g'(T) psi_1(T) + int_2^T psi_1 g'' ; g'' > 0 | correct | re-derived; no lower boundary term because psi = psi_1 = 0 at 2^-; upper boundary: g(T) = 1/L, 0 < g'(T) < 3/L; the formulas for g', g'' recomputed and compared with numerical derivatives; identity (4.4) verified to 1.6e-14 at T = 3000 with a complex character; g'' > 0 proved as in the note (two cases) |
| 4.4, Prop. 4 | explicit formula for psi_1, both parities | correct | every residue recomputed: simple poles at rho; a = 1: s = 0 (kernel) gives -lambda_0 u, s = -1 (double) gives log u + 1 + b_1; a = 0: s = 0 (double) gives -u log u + (1-b_0) u, s = -1 (kernel) gives +lambda_{-1}; trivial zeros -a-2k, k >= 1. Identical with the published lemma (2.3). The contour shift (b),(c) is the standard argument (functional equation for Re s <= -1/2, the local formula for L'/L in the strip, ordinates T_j avoiding zeros); the constants are unspecified but only the limit 0 is needed. Numerical test T5 below |
| 4.4, Lemma 5 | lambda_0, b_1, b_0, lambda_{-1} in terms of l_2, Sigma_1, Sigma_2 | correct | recomputed from (H1) at s and at 2; test T4: differences <= 2.9e-5 for seven characters, the four constants being computed from L itself (b = L''/(2L') at the trivial zero) |
| 4.4, Cor. 6 | centred form; constants 1 - log 2 and log 2 | correct | recomputed; psi_1(1) = 0 on both sides |
| 4.5, Prop. 7 | sum 1/abs(rho(rho+1)) <= (2/sqrt3)[...] <= (1/sqrt3) log f + c_a | correct | (1/4+u)(9/4+u) - (3/4+u)^2 = u >= 0 (exact); (9/4+u)^2 - (1/4+u)(9/4+u) = 2(9/4+u) >= 0; c_0 = 1.16657587, c_1 = 1.71986874 recomputed (the prime sum for zeta'/zeta used as a check of the library). Test T7: Z_2 is between 0.9795 and 0.9971 of the right side of (4.6) for the seven characters, so (4.6) is tested to better than 3 per cent from above |
| 4.6, Cor. 8 | abs(psi_1(u)) <= Phi_C(u) | correct | both parities recomputed, including log u + 1 - log 2 <= u log u + log 2 |
| 4.7, Prop. 9 | integration against g''; constants 36.04, 26.62 | correct | two integrations by parts recomputed; 36.0340864, 25.5166398, 1.0995388 recomputed; the T-dependent corrections evaluated for T = 2^16 ... 2^128 (36.0362, 26.6163 at T = 2^16). Prop. 9 tested directly for all characters of prime moduli (4 to 22 of them per T', up to 4194319) at eight T': largest ratio 0.465 |
| 4.8, Prop. 10 | Z >= Z0(T) | correct | W(p) = 1 + int_p^{T-1} (6(T-u)-3) du, counting, (3.5) on [17, T-1]; closed form recomputed and compared with quadrature (3e-17 at T = 2^16); Z >= Z0 checked for eight T' |
| 4.9 | assembly; 36.05, 29.7 | correct | 26.62 + 3 = 29.62 <= 29.7 |
| 5 | T = 2^64: a = 1.4646938, c = 8.0828404; Corollary A for every q | correct | section 9; interval arithmetic: a <= 1.46469380958, c <= 8.08284039608, shrink factor <= 1.8941e-8 for log q <= 2.94e9; for log q > 2.932e9 the right side of the Corollary exceeds 1 >= b(chi) |

Remark on rigour of 4.4: the sketch of the contour shift is acceptable, and the formula does not rest on it
alone: it is a published lemma, and it is equivalent to formula (4.1) of B, which B proves without any contour
shift (section 5). For the paper I would either cite the published lemma or use B's proof.

## 4. Note B, step by step

| Place | Content | Verdict | What I checked |
|---|---|---|---|
| 2.1, 2.2 | w = 3(T-m)^2 - r(m); abs(N) <= 3 abs(S(chi*)) + 3 omega(2q) T^2 + (3/4) T^2 | correct | sum of r over odd m recomputed for both parities of T; the prime 2 and the primes dividing q are removed together (at most omega(2q) terms, each <= (T-2)^2) |
| 2.3 | D >= (T-2)(T^2-T-816)/lambda - 3 omega(2q) T^2 | correct | Abel summation recomputed (w(m)-w(m+1) = 6(T-1-m)); sum_{m<T} (T-1-m)m = T(T-1)(T-2)/6; (3.5) at integers 17 <= m <= T-2; checked numerically for eight T' |
| 2.4 | prime powers: abs(S) <= abs(S_Lambda) + PP(T) | correct | |
| 3, Lemma 3.1 | (T-n)^2/log n = (T-n)^2/lambda + int_n^T (x-n)^2 g(x) dx, g = -(1/2) h''' > 0 | correct | h', h'', h''' recomputed by hand; g compared with a numerical third derivative; the identity S_Lambda = Psi_2(T)/log T + int Psi_2 g verified to 3.6e-14 at T = 3000 with a complex character. Upper end: h(T) = h'(T) = 0 (second-order vanishing of (T-u)^2); lower end: no boundary term |
| 3, Lemma 3.2 | moments of nu_T; H; c_H0, c_H1, c_H2 | correct | h_0, h_1, h_2 and the three inequalities recomputed; c_H0 = 3.49424583, c_H1 = 3.06241709, c_H2 = 2.02173260; H(1) - abs(H'(1)) = 0.4318 U^2 - 2.0814 U - 1.4427 |
| 3, Lemma 3.3 | J(T) = (15/16) int_0^T u^(-1/2) H(u) du | correct | Beta integral 16/15; the three integrals over [0,2]; compared with quadrature of int x^(5/2) d nu_T (3e-18 at T = 2^16) |
| 4, Lemma 4.0 | kernel 2/(s(s+1)(s+2)) | correct | residues 1, -2/y, 1/y^2 |
| 4, Prop. 4.1 | explicit formula (4.1) for Psi_2 | correct | Steps 1 to 5 recomputed. Step 4 (the only delicate point): abs(1/(s-z) - 1/(2-z)) = abs(t)/(abs(s-z) abs(2-z)); for zeros, abs(s-rho) >= 1 and abs(2-rho) <= (1+abs(t)) abs(s-rho) give the majorant abs(t)(1+abs(t))^(1/2) abs(2-rho)^(-3/2), summable by (H3); times abs(K) <= 2/abs(s)^3 this is integrable on the line. Step 5: the antiderivative identity checked by differentiating twice. Equivalence with A's formula: section 5. Numerical test T6 |
| 4, Cor. 4.2 | bound under GRH | correct | abs(x^(rho+2)) = x^(5/2), abs(2-rho) = abs(rho+1) |
| 5, Lemma 5.1 | zero-sum identity | correct | = (4.8) of A; section 2.2 |
| 5, Lemma 5.2 | kernel constants 2/5, 8/15, 4/5; 4/3, 2 | correct | the five polynomial identities recomputed by hand and in exact rational arithmetic; e.g. 9(1/4+u)(9/4+u)(25/4+u) - 100(9/16+u)^2 = u(9u^2 - (85/4)u + 531/16), discriminant -11891/16 |
| 5, Cor. 5.3 | Z_3 <= A_3, Z_2 <= A_2 | correct | the nine printed decimal constants recomputed; all are rounded upwards. Test T7 |
| 6, Prop. 6.1 | integration against nu_T; trivial zeros | correct | (6.1) recomputed term by term (int d nu = h''(2)/2, int (x-1) d nu = abs(H'(1))/2, int (x-1)^2 d nu = H(1)); U_m bounds recomputed for m = 0, m = 1, m >= 2; telescoping sums 1 (odd), 1/2 (even m >= 2); sum 1/((2j+1)2j) = 1 - log 2, sum 1/(2j(2j-1)) = log 2; V_1 = c_H0, V_0 = c_H0 log 2 + log(lambda/log 2). The U_m were also computed by quadrature for all m < 600 at T = 2^16 and 2^20 (`r1_trivial_zero_terms.py`): every individual bound of the note holds, and sum U_m / T^2 = 0.952 (odd), 3.169 and 3.426 (even) against V_1 = 3.494, V_0 = 5.195 and 5.418 (the authors' script has 0.956 and 3.430 at 2^20; the difference is my truncation at m < 600, bounded by 0.006). Prop. 6.1 tested directly for all characters of the same prime moduli at eight T': largest ratio 0.463 |
| 6 | proof of Lemma B | correct | c_1 = 6.0651978, c_2 = 30.1527263, c_3 = 5.9747515 (the note rounds them up to 6.0652, 30.1528, 5.9748) |
| 7, Lemma 7.1 | J <= J* | correct | the identity 1/l = 1/lam + (lam-l)/lam^2 + (lam-l)^2/(lam^2 l); b_0 = 16/15, b_1 = 736/225, b_2 = 50432/3375; c_BDY = 13.2232215; J <= J* confirmed at eight T' and at 2^64 (1.07749846 <= 1.08519747 in units T^2.5/log T) |
| 7, Lemma 7.2 | PP <= PP* | correct | checked numerically at eight T' |
| 7, Cor. B2 | a_0 = 1.3022372, c_0 = 10.83088 | correct | the proof is analytic and covers the whole range: it uses the first branch of each minimum (A_3 <= L/5 + 1.0800173, A_2 <= 2L/3 + 1.0921916), omega <= 1 + L/log 3 and Den >= (T^3/lambda)(1 - 1.6e-10) for L <= 2^25 log 2 (I get 1 - 1.53e-10). Interval arithmetic: a_0 <= 1.30223721332, c_0 <= 10.8308784332 (with the decimal constants of the note as inputs). As a cross-check only: Corollary B1 with J*, PP* is below the linear form at 20001 points of [log 3, 2^25 log 2] (largest ratio 0.999952) |
| 1, Cor. B1, B3 | f -> q, parity-uniform constants, omega(2q) <= 1 + log q/log 3 | correct | monotonicity in f, A^(0) <= A^(1), V_1 <= V_0 for T >= 2^16 |

## 5. The two explicit formulas are the same formula

A uses psi_1 (kernel 1/(s(s+1)), contour shift, published lemma); B uses Psi_2 = 2 int_1^x psi_1 (kernel
2/(s(s+1)(s+2)), no contour shift, new). Integrating Proposition 4 of A from 1 to x and inserting Lemma 5 of A,
and summing the elementary integrals in (4.1) of B, I obtain in both cases the same normal form. With

    Zero(x) = - sum_rho [ 2(x^(rho+2) - 1)/(rho(rho+1)(rho+2)) - 2(x-1)/(rho(rho+1)) ],
    l_2 = L'/L(2,chi),   Sigma_1 = sum_rho 1/(rho(2-rho)),

    a = 1:  Psi_2(x) = Zero(x) - (l_2 - 2 Sigma_1)(x-1)^2 - x^2 + 2x log x + (2 - 2 log 2) x
                       + 2 sum_{k>=1} x^(1-2k)/((2k-1)(2k)(2k+1)),
    a = 0:  Psi_2(x) = Zero(x) - (l_2 - 2 Sigma_1)(x-1)^2 - x^2 log x + (3/2) x^2 + (2 log 2 - 2) x - 1 - log x
                       + 2 sum_{k>=2} x^(2-2k)/((2k-2)(2k-1)(2k)).

(The sums used: sum over odd m >= 3 of 1/m - 1/(m+2) = 1/3, of 1/(m-1) - 1/(m+2) = 4/3 - log 2, of
1/(m-2) - 1/(m+2) = 4/3; over even m >= 4: 1/4, log 2 - 1/4, 3/4; sum_{k>=1} 1/((2k-1)2k(2k+1)) = log 2 - 1/2;
sum_{k>=2} 1/((2k-2)(2k-1)2k) = 3/4 - log 2. Both normal forms vanish at x = 1.)

The identity is algebraic once the constants are expressed by Lemma 5, so it can be tested with an arbitrary
finite set of "zeros": `r1_formula_equivalence.py` takes seven random points of the strip (not on the line) and
a random l_2 and finds 2 int_1^x psi_1^A = Psi_2^B to 2e-31 for both parities, three trials, x = 1.7, 3.3, 11.5.

Consequences. (i) A slip in a residue at s = 0 or s = -1, in a trivial-zero series, or in Lemma 5 would have to
be made identically by two different methods. (ii) B's formula inherits the status of a published lemma.
(iii) The main terms agree: A's bound of the zero term is (3/4) I(T) Z_2 ~ 2.4 Z_2 T^(5/2)/L, B's is
6 J(T) Z_3 ~ 6 Z_3 T^(5/2)/L, and 6 Z_3 <= 6 (2/5) Z_2 = 2.4 Z_2 because abs(rho+2) >= 5/2.

Numerical tests of the formulas themselves (`r1_explicit_formula.py`, seven characters, zeros with
abs(gamma) <= 60, x in {1.5, 2.5, 4.2, 7.3, 13.1, 29.7}):
* T5: Proposition 4 of A, integrated once so that the truncated zero sum converges like gamma^-3, with
  lambda_0, b_1, b_0, lambda_{-1} computed from L itself. This test does not use (H1). Residuals between 8.6e-6
  (x = 1.5) and 0.23 (x = 29.7, where Psi_2 is about 1000); at most 0.086 of the truncation allowance
  2(x^2.5+1) log(fH/2pi)/(pi H^2).
* T6: formula (4.1) of B with the two slowly convergent constant sums taken from the zeros plus tail estimates:
  at most 0.047 of the allowance.

## 6. Where GRH is used

Only for chi*, only in the form "Re rho = 1/2 for every zero of xi(s,chi*)" (these are the zeros of L(s,chi*)
in the open strip, by the Euler product, non-vanishing on Re s = 1 and the functional equation).

* Note A, three places: Proposition 7 (Re 1/(sigma_0 - rho) = A/(A^2 + gamma^2) and the comparison with
  1/abs(rho(rho+1)); also abs(rho(2-rho)) = abs(rho(rho+1)), abs((1+rho)(2-rho)) >= abs(rho(rho+1)) for the
  constants); Corollary 8 (abs(u^(rho+1)) = u^(3/2)).
* Note B, two places: Corollary 4.2 (abs(x^(rho+2)) = x^(5/2), abs(2-rho) = abs(rho+1)); Corollary 5.3
  (Re 1/(sigma-rho) = t/(t^2+gamma^2) and Lemma 5.2, which is a statement about real gamma).

I confirm both lists are complete. Unconditional: the reductions, the explicit formulas, Lemma 5 of A, the
zero-sum identity, the Taylor kernel, all calculus, the prime-power terms, the denominators.

## 7. Errors and slips found

No error in the mathematics of either note, none in SPEC sections 1 and 2 as far as this lemma is concerned.

1. **Note B, section 0, second bullet** (cosmetic, but a number that might be quoted): "below 5e-3 for
   log q <= 1.6489e7 (q < 2^23789930)". The linear bound is below 5e-3 exactly for log q < 16489922.1, i.e.
   log_2 q < 23789928.9; at q = 2^23789930 it is 5.00000024e-3 and at 2^23789929 still 5.00000003e-3.
   Fix: "q <= 2^23789928" (the statement
   "log q <= 1.6489e7" is correct). The table in section 8 of the note carries the same rounded value
   2.378993e7 but labels it as a rounded number. The other exponent, 2^1903183, is correct (threshold
   1903183.2). All four exponents in note A are correct.
2. **Note B, section 7** (cosmetic): the text gives c_0 = 10.83088 from the rounded constant 1.0800173, the
   script prints 10.8308783203 from the unrounded 1.08001728; the two differ by 1.1e-7. No effect on c <= 10.9.
3. **Task text** (already noted by B): 131072 log 2 = 90852.19, not "about 90852.5".
4. **Citations** (not errors): both notes quote the textbook equation numbers (17), (18) from memory; they are
   still unverified. Note A did not read Rosser-Schoenfeld in the original; neither did I (section 2.4 gives a
   replacement chain). The journal data of two cited papers are unverified.

Things I looked for and did not find: a hidden assumption q < T or q prime (none; my experiment includes
q' > T', q' = T', even q', prime powers, moduli with six prime factors); a wrong sign or constant at the double
poles (section 5); a constant rounded in the unsafe direction (all printed constants of both notes are upper
bounds of the values I recomputed with 60 digits); a lost boundary term at u = T or at u = 2 (the identities
(4.4) of A and Lemma 3.1 of B hold to 1e-14 numerically); an error in the passage chi -> chi* (D and N are
restricted to the same set of primes; the correction is at most 3 omega T^2 in both); a dependence on T being
a power of two (none; tested at T' = 65537, 10^5, 3^11, where the term m = T of note A is a prime, absent, or a
prime power).

A numerical pitfall on my side, for whoever re-runs my scripts: `mpmath.nsum` applied to the tail (from m = 800)
of the trivial-zero series of (4.1) was wrong by 7e-3 relative; my scripts therefore sum that tail in closed
form (digamma differences). The authors' use of `nsum` (from k = 0) is accurate (I compared: 1e-26).

## 8. The statement I would sign

**Lemma (bias of the base law; T = 2^64).** Let T = 2^64, w(m) = (T-m)^3 - (T-m-1)^3, and let mu be the law on the
odd primes p < T with mu(p) proportional to w(p). Let q >= 3 be an integer, chi a nonprincipal Dirichlet
character modulo q (primitive or not), chi* the primitive character of conductor f | q inducing chi. Assume
that every zero of L(s,chi*) with 0 < Re s < 1 has real part 1/2. Assume that b(chi) is defined, i.e. that some
odd prime below T does not divide q (this fails only if q is a multiple of every odd prime below 2^64, which
requires log q > 1e19), and put

    b(chi) = | sum_{p odd prime < T, p not dividing q} chi(p) w(p) | / sum_{p odd prime < T, p not dividing q} w(p)
           = | E_mu[ chi(p) | p does not divide q ] |.

Then
  (a)  b(chi) <= (1.465 log q + 8.1)/2^32;
  (b)  if log q <= 2^25 log 2 (= 2.3258e7):  b(chi) <= (1.3023 log q + 10.9)/2^32.
In particular, for every odd N with 2^64 < N < 2^131072 and every nonprincipal chi modulo N,

    delta(N) = sup_chi | E_mu[ chi(p) | p does not divide N ] | <= (1.3023 log N + 10.9)/2^32 < 2.7551e-5,

and, by the independent bound (a), < 3.0992e-5.

No relation between q and T is assumed; q may be even, a prime power, or have prime factors below T.
Thresholds: (b) is below 4e-4 for log q <= 1319186 (q <= 2^1903183) and below 5e-3 for log q <= 16489922
(q <= 2^23789928); (a) is below 4e-4 for log q <= 1172681 (q <= 2^1691822) and below 5e-3 for log q <= 14658585
(q <= 2^21147869).

**General T >= 2^16:** Lemma A (note A, section 2, formulas (2.1), (2.2)) and Lemma B with Corollary B1 (note B,
section 1), exactly as printed there.

Proof to cite: for (b), note B sections 2 to 7; for (a), note A sections 4 and 5. GRH enters as listed in
section 6. External inputs: (H1), (H2), (H3) of section 2.2; (3.5), (3.6) of section 2.4; for (a) in addition
the published explicit formula of section 2.3 (or section 5 of this report, which derives it from B's).

Scope: the lemma is about the first moment of chi(p) under exactly the law of SPEC 2.3 conditioned on p not
dividing q. It says nothing about a sampler that deviates from that law, and nothing about conditioning on
further events (for example on the value of a Jacobi symbol); such statements need their own argument.

Optional remark (not needed, and I would not put it in the paper without a second pair of eyes): the
numerator bound of B over the denominator bound of A, with J(2^64) enclosed rigorously and the prime-power
bound P(T) of A, gives b(chi) <= (1.2685 log q + 10.6)/2^32 for log q <= 2^25 log 2, i.e. 2.6836e-5 at the end
of the program domain (exact constants 1.268462246 and 10.56938954).

## 9. My numbers

T = 2^64 (`r1_constants_output.txt`; interval arithmetic where marked [iv]):

| Quantity | Value | Note says |
|---|---|---|
| I(T) [iv] | 1.135953230224143999516476e47, relative width < 1e-30; I L/T^2.5 = 3.4479946210537 | 3.4479946211 |
| Z0(T) [iv] | 1.442361670330645758527057e56; Z0 L/T^3 = 1.0193432240883 | 1.0193432241 |
| P(T) L/sqrt T | 1.263844354 | 1.2638444 |
| a, c of Corollary A [iv] | a <= 1.46469380958, c <= 8.08284039608 | 1.4646938, 8.0828404 |
| J(T) [iv], unit T^2.5/log T | 1.07749845566 | 1.07749846 (quadrature) |
| J*, PP*, same unit | 1.08519747063, 1.26622848873 | 1.08519748, 1.26622849 |
| a_0, c_0 of Corollary B2 [iv] | a_0 <= 1.30223721332, c_0 <= 10.8308784332 | 1.3022373, 10.83088 |
| end of domain, log q = 90852.1872504 | A: 3.098480382e-5 (Lemma), 3.099128472e-5 (Corollary); B: 2.7548971e-5 (Cor. B1, closed forms), 2.7550315e-5 (linear) | same |
| largest log q with bound < 4e-4 | A: 1172926.945 (Lemma), 1172681.787 (Corollary); B: 1319249.73 (closed), 1319186.07 (linear), 1328676.16 (with J) | same |
| largest log q with bound < 5e-3 | A: 14661650.27, 14658585.92; B: 16490717.2, 16489922.1, 16608547.8 | same |

Both seven-line tables of the notes are reproduced to all printed digits from my own implementation of the
printed formulas.

Zeros (`r1_explicit_formula_output.txt`, 133 checks, all passed): conductors 3, 4, 5, 5, 9, 12, 13; 44 to 74 zeros
each; identity of section 2.2 to 3.4e-6 ... 6.3e-5; Lemma 5 of A to <= 2.9e-5; explicit formulas within 0.086 (A)
and 0.047 (B) of the truncation allowance; Z_2/(right side of (4.6)) in [0.9795, 0.9971];
Z_3/((2/5) x exact value of the identity at 5/4) in [0.20, 0.49].

Experiment (`r1_bias_experiment_output.txt`, 56 checks, all passed): T' in {2^16, 65537, 10^5, 3^11, 2^20, 2^22,
2^24, 2^26}; 21 406 159 triples (T', q', chi). Largest true/bound: Lemma A (2.1) 0.3745, (2.2) with
omega = log q/log 3: 0.3736; Lemma B 0.3897, Corollary B1 0.3886, closed forms 0.2584; all at T' = 2^26,
q' = 4194319. Proposition 9 of A: 0.465; Proposition 6.1 of B: 0.463. Twenty-three spot values printed in the two
notes (maxima of b and values of the bounds at T' = 2^16 ... 2^26) are reproduced by my code to the printed
digits. As both authors say, this experiment cannot detect an error below a factor of about 2.5 in the main
constant; its value is that it exercises the reductions, the prime-power terms and the denominators, and that
two independent implementations agree on the true b(chi).

## 10. What remains unverified; residual risk

1. GRH for L(s,chi*): hypothesis. The Lean proof was not examined.
2. (H1): not read in the textbook; read in a set of lecture notes and in a research paper that both refer to
   that textbook; tested numerically to 6e-5 for conductors <= 13 only. (H2): proved in 2.2.
3. Rosser-Schoenfeld (3.5), (3.6): original not opened; replaced by computation below 2^26 plus an inequality
   of Dusart read in a preprint (2.4). The denominator depends linearly on the lower bound for pi(x).
4. Large conductors: no numerical test is possible. The leading constants have little slack (B: 1/5 against
   the density value 0.176; A: 1/sqrt3 against 0.5366), so the proofs of the kernel inequalities and of the
   zero-sum identity carry the result. The kernel inequalities are exact polynomial identities; the identity
   is the real part of the logarithmic derivative of the Hadamard product.
5. Interval arithmetic covers the li-type integrals and the final arithmetic. The digamma and zeta'/zeta
   values entering c_a (A) and the nine constants of A_3, A_2 (B) were evaluated with 60-digit floating point,
   not with intervals; every printed constant exceeds the value I computed by at least 1e-8.
6. I did not read `anchor_audit.md`, `library_behavior.md` or `literature.md`; nothing is said about them here.

Confidence: about 95 per cent that the statement of section 8 is correct as written (conditional on item 1),
the remaining doubt being a common-mode misreading of (H1) that the numerical test would not see (there is
none that I can think of: a wrong constant would show at the level 1e-4, and the test has resolution 6e-5),
or an error in a T^2-term, which at T = 2^64 is below 1e-11 of the bound. About 99 per cent that
delta(N) <= 4e-4 on the program domain.

## 11. Files

All in `grhprime/notes/sampler_review_1/`:

* `r1_constants.py`, `r1_constants_output.txt`: constants of both notes; interval enclosures at T = 2^64; tables;
  thresholds; kernel polynomials; the hybrid remark. 36 checks.
* `r1_formula_equivalence.py`, `r1_formula_equivalence_output.txt`: section 5. 33 checks.
* `r1_explicit_formula.py`, `r1_explicit_formula_output.txt`, `r1_zeros.json`: zeros and tests T1 to T7. 133 checks;
  14 minutes, one thread.
* `r1_bias_experiment.py`, `r1_bias_experiment_output.txt`: Rosser-Schoenfeld below 2^26, calculus identities, the
  experiment, spot values. 56 checks; under 3 minutes, one thread (`--quick` for a reduced run). The character
  machinery (discrete logarithms, conductors, parities) is validated by brute force for 28 moduli of every shape.
* `r1_trivial_zero_terms.py`, `r1_trivial_zero_terms_output.txt`: the trivial-zero terms U_m of note B. 10 checks.
* `rerun_A_output.txt`, `rerun_B_output.txt`: the authors' scripts re-run unchanged (identical to the pasted
  outputs except for timings).

In total 268 checks in my five scripts, all passed.
