#!/usr/bin/env python3
"""
r1_formula_equivalence.py -- referee 1: mechanical check that the explicit formula of note A
(Proposition 4 with the constants of Lemma 5) and the explicit formula (4.1) of note B are the SAME
formula:    2 * int_1^x psi_1^A(u) du  =  Psi_2^B(x)    for both parities.

The two notes obtain their formulas by different methods (A: contour shift and residues, published as
Dudek-Grenie-Molteni Lemma 2.1; B: term-by-term Mellin inversion of the partial fractions of L'/L).
The identity between them is purely algebraic once the four constants are expressed by Lemma 5 of A,
so it can be tested with an arbitrary finite "zero set" and an arbitrary value of l_2 = L'/L(2):
the zeros need not be zeros of anything.  A slip in a residue at s = 0 or s = -1, in a trivial-zero
series or in Lemma 5 would break the identity.

Also checked: the digamma series (H4) in the form used in Step 1 of Proposition 4.1 of B, and
psi_1^A(1) = 0, Psi_2^B(1) = 0.
"""
import sys
import random
import mpmath as mp

mp.mp.dps = 30
random.seed(20261127)
FAIL = []


def chk(ok, msg):
    print("   [%s] %s" % ("PASS" if ok else "FAIL", msg), flush=True)
    if not ok:
        FAIL.append(msg)


def r1_closed(u):
    """sum_{k>=1} u^(-2k)/(2k(2k+1)) = 1 - (1/2) log(1-z^2) - atanh(z)/z,  z = 1/u  (u > 1)"""
    z = 1 / u
    return 1 - mp.log(1 - z * z) / 2 - mp.atanh(z) / z


def r0_closed(u):
    """sum_{k>=1} u^(1-2k)/(2k(2k-1)) = atanh(z) + log(1-z^2)/(2z),  z = 1/u  (u > 1)"""
    z = 1 / u
    return mp.atanh(z) + mp.log(1 - z * z) / (2 * z)


def psi1_A(u, a, rhos, l2v):
    """Proposition 4 of note A, with lambda_0, b_1, b_0, lambda_{-1} given by Lemma 5 of note A"""
    S1 = sum(1 / (r * (2 - r)) for r in rhos)
    S2 = sum(1 / ((1 + r) * (2 - r)) for r in rhos)
    zs = sum(u ** (r + 1) / (r * (r + 1)) for r in rhos)
    if a == 1:
        lam0 = l2v + 1 - 2 * S1
        b1 = l2v + 1 - mp.log(2) - 3 * S2
        triv = r1_closed(u) if u > 1 else 1 - mp.log(2)
        return -zs - lam0 * u + mp.log(u) + 1 + b1 - triv
    b0 = l2v - 2 * S1
    lamm1 = l2v - 1 + mp.log(2) - 3 * S2
    triv = r0_closed(u) if u > 1 else mp.log(2)
    return -zs - u * mp.log(u) + (1 - b0) * u + lamm1 - triv


def Psi2_B(x, a, rhos, l2v):
    """formula (4.1) of note B; the integrals int_1^x (x-y)^2 y^(-m-1) dy are done by quadrature for small m
    and by their closed form for m >= 3; the series over the trivial zeros is summed with its exact tail"""
    zs = sum(2 * (x ** (r + 2) - 1) / (r * (r + 1) * (r + 2)) - 2 * (x - 1) / (r * (r + 1)) - 2 * (x - 1) ** 2 / (r * (2 - r)) for r in rhos)

    def term(m):
        if m <= 12:
            I = mp.quad(lambda y: (x - y) ** 2 * y ** (-m - 1), [1, x])
        else:
            I = x * x / m - 2 * x / (m - 1) + mp.mpf(1) / (m - 2) - 2 * x ** (2 - m) / (m * (m - 1) * (m - 2))
        return I - (x - 1) ** 2 / (m + 2)

    K0 = 400
    with mp.workdps(45):
        t = sum(term(a + 2 * k) for k in range(K0))
        M0 = a + 2 * K0
        # exact tail: for m >= 3,  term(m) = 2(x-1)^2/(m(m+2)) - 2(x-1)/(m(m-1)) + 2/(m(m-1)(m-2)) - 2x^(2-m)/(m(m-1)(m-2)),
        # and with m = M0, M0+2, ...:  sum 2/(m(m+2)) = 1/M0,  sum 1/((m-1)m) = d1,  sum 1/((m-2)(m-1)) = d2,
        # sum 2/(m(m-1)(m-2)) = d2 - d1.   (mp.nsum is NOT used: its extrapolation is wrong by 1e-6 relative here.)
        d1 = (mp.digamma(mp.mpf(M0) / 2) - mp.digamma(mp.mpf(M0 - 1) / 2)) / 2
        d2 = (mp.digamma(mp.mpf(M0 - 1) / 2) - mp.digamma(mp.mpf(M0 - 2) / 2)) / 2
        t += (x - 1) ** 2 / M0 - 2 * (x - 1) * d1 + (d2 - d1)
        assert x ** (2 - M0) < mp.mpf("1e-60")
    return -(x - 1) ** 2 * l2v - zs - t


print("r1_formula_equivalence.py")
print("[1] digamma series as used in B, Step 1:  -(1/2)[psi((s+a)/2) - psi((2+a)/2)] = sum_k [1/(s+m_k) - 1/(2+m_k)],  m_k = a+2k")
for a in (0, 1):
    for s in (mp.mpc(0.3, 1.7), mp.mpc(-2.5, 0.4), mp.mpc(2, 9)):
        lhs = -(mp.digamma((s + a) / 2) - mp.digamma(mp.mpf(2 + a) / 2)) / 2
        rhs = mp.nsum(lambda k: 1 / (s + a + 2 * k) - 1 / (2 + a + 2 * k), [0, mp.inf])
        chk(abs(lhs - rhs) < mp.mpf("1e-18"), "a=%d s=%s: |difference| = %s" % (a, mp.nstr(s, 4), mp.nstr(abs(lhs - rhs), 3)))

print("[1b] closed forms of the two trivial-zero series of note A against direct summation")
for u in (mp.mpf("1.01"), mp.mpf("1.9"), mp.mpf("7.5")):
    d1 = abs(r1_closed(u) - mp.nsum(lambda k: u ** (-2 * k) / (2 * k * (2 * k + 1)), [1, mp.inf]))
    d0 = abs(r0_closed(u) - mp.nsum(lambda k: u ** (1 - 2 * k) / (2 * k * (2 * k - 1)), [1, mp.inf]))
    chk(d1 < mp.mpf("1e-20") and d0 < mp.mpf("1e-20"), "u=%s: |differences| = %s, %s" % (mp.nstr(u, 4), mp.nstr(d1, 3), mp.nstr(d0, 3)))
print("[2] 2 int_1^x psi_1^A = Psi_2^B with arbitrary 'zeros' (random points of the strip, not on the line) and arbitrary l_2")
for trial in range(3):
    rhos = [mp.mpc(random.uniform(0.05, 0.95), random.uniform(-30, 30)) for _ in range(7)]
    l2v = mp.mpc(random.uniform(-1, 1), random.uniform(-1, 1))
    for a in (0, 1):
        chk(abs(psi1_A(mp.mpf(1), a, rhos, l2v)) < mp.mpf("1e-18"), "trial %d a=%d: psi_1^A(1) = 0  (|value| = %s)" % (trial, a, mp.nstr(abs(psi1_A(mp.mpf(1), a, rhos, l2v)), 3)))
        for x in (mp.mpf("1.7"), mp.mpf("3.3"), mp.mpf("11.5")):
            lhs = 2 * mp.quad(lambda u: psi1_A(u, a, rhos, l2v), [1, mp.mpf("1.05"), mp.mpf("1.3"), (1 + x) / 2, x])
            rhs = Psi2_B(x, a, rhos, l2v)
            scale = max(1, abs(lhs))
            chk(abs(lhs - rhs) < mp.mpf("1e-14") * scale, "trial %d a=%d x=%s: 2 int psi_1^A = %s, Psi_2^B = %s, |diff|/scale = %s"
                % (trial, a, mp.nstr(x, 4), mp.nstr(lhs, 12), mp.nstr(rhs, 12), mp.nstr(abs(lhs - rhs) / scale, 3)))

print()
if FAIL:
    print("RESULT: %d FAILED checks" % len(FAIL))
    sys.exit(1)
print("RESULT: all checks passed")
