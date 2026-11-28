#!/usr/bin/env python3.11
# -*- coding: utf-8 -*-
"""
sampler_bound_B_check.py  --  companion of notes/sampler_bound_B.md (derivation B of the bias lemma).

What it does
  (0) prints the numerical constants of the note;
  (1) checks the exact polynomial identities behind the kernel constants kappa (section 5 of the note);
  (2) evaluates the bound delta: table for T = 2^64, the linear closed form (a*log q + c)/2^32 and the
      largest log q for which the bound is below 4e-4 and 5e-3;
  (3) checks the auxiliary closed forms against direct computation (J*, PP*, D_low, Taylor kernel identity,
      Rosser-Schoenfeld inequalities on a range);
  (4) checks the explicit formula (EF) of the note against actual zeros of L(s,chi) for six characters of
      small conductor (both parities, real and complex), and the zero-sum identity;
  (4b) checks the explicit formula integrated against the Taylor measure nu_T (the identity behind
      Proposition 6.1) at T' = 2^20, and every inequality used in the proof of that proposition;
  (5) SANITY EXPERIMENT: for scaled-down T' it computes the true b(chi) for every nonprincipal character
      modulo q' (all q' in a range, plus special and large moduli) and compares with the bound.
      The ratio true/bound must never exceed 1.

Usage:  python3.11 sampler_bound_B_check.py [--quick] [--no-zeros] [--no-large]
Only numpy, mpmath, sympy are needed.  At most 2 threads are used.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "2")
import sys, math, time, argparse
from fractions import Fraction
import numpy as np
import mpmath as mp
import sympy

mp.mp.dps = 30
T_START = time.time()


def stamp():
    return "[%7.1fs]" % (time.time() - T_START)


# ----------------------------------------------------------------------------------------------------
# 0. constants
# ----------------------------------------------------------------------------------------------------
LOG2 = mp.log(2)
LOGPI = mp.log(mp.pi)


def zlog(s):
    """-zeta'(s)/zeta(s) for real s > 1."""
    s = mp.mpf(s)
    return -mp.zeta(s, derivative=1) / mp.zeta(s)


SIGMAS = (mp.mpf(5) / 4, mp.mpf(3) / 2, mp.mpf(2))
ZL = {s: zlog(s) for s in SIGMAS}                        # |zeta'/zeta(sigma)|
PSI = {(s, a): mp.digamma((s + a) / 2) for s in SIGMAS for a in (0, 1)}
K3 = {SIGMAS[0]: mp.mpf(2) / 5, SIGMAS[1]: mp.mpf(8) / 15, SIGMAS[2]: mp.mpf(4) / 5}   # kappa_3(sigma-1/2)
K2 = {SIGMAS[1]: mp.mpf(4) / 3, SIGMAS[2]: mp.mpf(2)}                                 # kappa_2(sigma-1/2)

# constants of the quadratic extension H of h(u) = (T-u)^2/log u below u = 2  (H(1) <= cH0 T^2, etc.)
cH0 = 1 / LOG2 + 1 / (2 * LOG2**2) + 1 / (8 * LOG2**2) + 1 / (4 * LOG2**3)
cH1 = 1 / (2 * LOG2**2) + 1 / (4 * LOG2**2) + 1 / (2 * LOG2**3)
cH2 = 1 / (4 * LOG2**2) + 1 / (2 * LOG2**3)
cBDY = mp.mpf(15) / 16 * mp.sqrt(2) * (2 / LOG2 + mp.mpf(8) / 3 / (2 * LOG2**2) + mp.mpf(32) / 15 * cH2)

fZL = {float(s): float(v) for s, v in ZL.items()}
fPSI = {(float(s), a): float(v) for (s, a), v in PSI.items()}
fLOGPI = float(LOGPI)
fLOG2 = float(LOG2)
fcH0, fcH1, fcH2 = float(cH0), float(cH1), float(cH2)


def F_sigma(sigma, logf, a):
    """F_a(sigma; f) = (1/2) log(f/pi) + (1/2) psi((sigma+a)/2) + |zeta'/zeta(sigma)|   (floats)."""
    return 0.5 * (logf - fLOGPI) + 0.5 * fPSI[(sigma, a)] + fZL[sigma]


def A3(logf, a=1):
    """upper bound for Z_3 = sum_rho 1/|rho(rho+1)(rho+2)|   (a=1 is the bound uniform in the parity)."""
    return min(0.4 * F_sigma(1.25, logf, a), (8.0 / 15.0) * F_sigma(1.5, logf, a), 0.8 * F_sigma(2.0, logf, a))


def A2(logf, a=1):
    """upper bound for Z_2 = sum_rho 1/|rho(rho+1)|."""
    return min((4.0 / 3.0) * F_sigma(1.5, logf, a), 2.0 * F_sigma(2.0, logf, a))


# ----------------------------------------------------------------------------------------------------
# T-dependent quantities
# ----------------------------------------------------------------------------------------------------
def h_at_2(T):
    """h(2), |h'(2)|, h''(2) for h(u) = (T-u)^2/log u   (mpmath)."""
    U = mp.mpf(T) - 2
    h0 = U**2 / LOG2
    h1 = 2 * U / LOG2 + U**2 / (2 * LOG2**2)
    h2 = 2 / LOG2 + 2 * U / LOG2**2 + U**2 * (1 / (4 * LOG2**2) + 1 / (2 * LOG2**3))
    return h0, h1, h2


def I1_integral(T):
    """I_1(T) = int_2^T u^(-1/2) (T-u)^2 / log u du  (tanh-sinh quadrature in v = log u)."""
    T = mp.mpf(T)
    lam = mp.log(T)
    f = lambda v: mp.exp(v / 2) * (T - mp.exp(v))**2 / v
    n = max(8, int(4 * lam))
    return mp.quad(f, mp.linspace(LOG2, lam, n + 1))


def J_exact(T):
    """J(T) = int x^(5/2) d nu_T(x) = (15/16) [ I_1(T) + sqrt2 (2 h(2) + (8/3)|h'(2)| + (32/15) h''(2)) ]."""
    h0, h1, h2 = h_at_2(T)
    bdy = mp.sqrt(2) * (2 * h0 + mp.mpf(8) / 3 * h1 + mp.mpf(32) / 15 * h2)
    return mp.mpf(15) / 16 * (I1_integral(T) + bdy)


def J_direct(T):
    """the same J(T) from its definition  T^(5/2)/log T + int_2^T x^(5/2) g(x) dx,  g = -h'''/2."""
    T = mp.mpf(T)
    lam = mp.log(T)

    def g(x, l):
        return ((T - x)**2 * (1 / (x**3 * l**2) + 3 / (x**3 * l**3) + 3 / (x**3 * l**4))
                + 3 * (T - x) * (1 / (x**2 * l**2) + 2 / (x**2 * l**3)) + 3 / (x * l**2))

    f = lambda v: mp.exp(mp.mpf(7) / 2 * v) * g(mp.exp(v), v)
    n = max(8, int(4 * lam))
    return T**mp.mpf(2.5) / lam + mp.quad(f, mp.linspace(LOG2, lam, n + 1))


def J_star(T):
    """closed-form upper bound for J(T) (Lemma 7.1 of the note)."""
    T = mp.mpf(T)
    lam = mp.log(T)
    return (T**mp.mpf(2.5) / lam * (1 + mp.mpf(46) / 15 / lam + mp.mpf(6304) / 225 / lam**2)
            + mp.mpf(15) / (8 * LOG2) * T**mp.mpf(2.25) + cBDY * T**2)


def PP_star(T):
    """closed-form upper bound for PP(T) = sum_{k>=2} (1/k) sum_{p^k<T} (T-p^k)^2  (Lemma 7.2 of the note)."""
    T = mp.mpf(T)
    lam = mp.log(T)
    return T**2 * (mp.mpf('1.25506') * mp.sqrt(T) / lam + T**(mp.mpf(1) / 3) / 3
                   + T**mp.mpf(0.25) * mp.log(lam / (3 * LOG2)))


def primes_upto(n):
    """all primes <= n (numpy sieve)."""
    n = int(n)
    if n < 2:
        return np.zeros(0, dtype=np.int64)
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def PP_exact(T, primes):
    """PP(T) exactly (python integers / Fraction), primes = all primes < T (only those <= sqrt(T) used)."""
    T = int(T)
    tot = Fraction(0)
    k = 2
    while 2**k < T:
        s = 0
        for p in primes:
            pk = int(p)**k
            if pk >= T:
                break
            s += (T - pk)**2
        tot += Fraction(s, k)
        k += 1
    return tot


def D_low0(T):
    """(T-2)(T^2-T-816)/log T : lower bound for the sum of w(p) over all primes p < T."""
    T = int(T)
    return mp.mpf((T - 2) * (T * T - T - 816)) / mp.log(T)


class TData:
    """numbers depending only on T that enter the bound."""

    def __init__(self, T, J, PP, label):
        self.T = int(T)
        self.lam = math.log(self.T)
        self.T2 = float(self.T)**2
        self.J = float(J)
        self.PP = float(PP)
        self.D0 = float(D_low0(T))
        self.label = label
        self.V0 = fcH0 * fLOG2 + math.log(self.lam / fLOG2)     # even characters (a = 0)
        self.V1 = fcH0                                          # odd characters  (a = 1)


def delta_bound(logf, a, omega2q, td, uniform=False):
    """
    the bound of Lemma B:  b(chi) <= delta.
      logf     log of the conductor f of chi
      a        parity (chi(-1) = (-1)^a); ignored if uniform=True
      omega2q  number of distinct primes dividing 2q
      td       TData
    """
    if uniform:
        a3, a2, V = A3(logf, 1), A2(logf, 1), max(td.V0, td.V1)
    else:
        a3, a2 = A3(logf, a), A2(logf, a)
        V = td.V1 if a == 1 else td.V0
    S = 2.0 * a3 * td.J + td.T2 * (fcH2 * a3 + (fcH1 + 2.0 * fcH0) * a2 + fcH0 * fZL[2.0] + V)
    num = 3.0 * S + 3.0 * td.PP + 3.0 * omega2q * td.T2 + 0.75 * td.T2
    den = td.D0 - 3.0 * omega2q * td.T2
    return num / den if den > 0 else float('inf')


def delta_q(logq, td):
    """the bound depending on (q, T) only: conductor replaced by q, omega(2q) by 1 + log q/log 3."""
    return delta_bound(logq, 1, 1.0 + logq / math.log(3.0), td, uniform=True)


# ----------------------------------------------------------------------------------------------------
# 1. exact identities behind the kernel constants
# ----------------------------------------------------------------------------------------------------
def check_kernel_identities():
    print("=" * 100)
    print("1. kernel constants of Lemma 5.2: exact polynomial identities (sympy, rational arithmetic)")
    u = sympy.symbols('u')
    R = sympy.Rational
    cubic = (R(1, 4) + u) * (R(9, 4) + u) * (R(25, 4) + u)
    quad = (R(1, 4) + u) * (R(9, 4) + u)
    ok = True

    def show(name, lhs, rhs):
        nonlocal ok
        good = sympy.expand(lhs - rhs) == 0
        ok &= good
        print("   %-60s %s" % (name, "identity OK" if good else "IDENTITY FAILS"))

    # kappa_3(3/4) = 2/5 :  (9/100) cubic - (9/16+u)^2 >= 0
    show("kappa_3(3/4)=2/5: 9*cubic-100(9/16+u)^2 = u(9u^2-(85/4)u+531/16)",
         9 * cubic - 100 * (R(9, 16) + u)**2, u * (9 * u**2 - R(85, 4) * u + R(531, 16)))
    disc = R(85, 4)**2 - 4 * 9 * R(531, 16)
    print("      discriminant of 9u^2-(85/4)u+531/16 =", disc, "(negative: %s)" % (disc < 0))
    ok &= bool(disc < 0)
    show("kappa_3(1)=8/15:  64*cubic-225(1+u)^2 = 64u^3+335u^2+586u",
         64 * cubic - 225 * (1 + u)**2, 64 * u**3 + 335 * u**2 + 586 * u)
    show("kappa_3(3/2)=4/5: 36(1/4+u)(25/4+u)-25(9/4+u) = 36u^2+209u",
         36 * (R(1, 4) + u) * (R(25, 4) + u) - 25 * (R(9, 4) + u), 36 * u**2 + 209 * u)
    show("kappa_2(1)=4/3:   16(1/4+u)(9/4+u)-9(1+u)^2 = 7u^2+22u",
         16 * quad - 9 * (1 + u)**2, 7 * u**2 + 22 * u)
    show("kappa_2(3/2)=2:   9(1/4+u)-(9/4+u) = 8u", 9 * (R(1, 4) + u) - (R(9, 4) + u), 8 * u)
    # numerical confirmation on a grid of gamma
    g = np.linspace(0.0, 400.0, 400001)
    uu = g * g
    p3 = np.sqrt((0.25 + uu) * (2.25 + uu) * (6.25 + uu))
    p2 = np.sqrt((0.25 + uu) * (2.25 + uu))
    for t, k in ((0.75, 0.4), (1.0, 8.0 / 15.0), (1.5, 0.8)):
        r = ((t * t + uu) / (t * p3)).max()
        print("      grid sup of (t^2+g^2)/(t|rho(rho+1)(rho+2)|), t=%.2f: %.12f   claimed kappa_3 = %.12f" % (t, r, k))
        ok &= r <= k * (1 + 1e-12)
    for t, k in ((1.0, 4.0 / 3.0), (1.5, 2.0)):
        r = ((t * t + uu) / (t * p2)).max()
        print("      grid sup of (t^2+g^2)/(t|rho(rho+1)|),        t=%.2f: %.12f   claimed kappa_2 = %.12f" % (t, r, k))
        ok &= r <= k * (1 + 1e-12)
    # two informative numbers quoted in the remark after Corollary 5.3 (not used in any proof)
    best = min((((t * t + uu) / (t * p3)).max(), t) for t in np.linspace(0.60, 0.90, 301))
    dens = 2 * mp.quad(lambda x: 1 / mp.sqrt((mp.mpf(1) / 4 + x * x) * (mp.mpf(9) / 4 + x * x) * (mp.mpf(25) / 4 + x * x)), [0, 1, 5, 50, mp.inf]) / (2 * mp.pi)
    print("      (informative) min over t of kappa_3(t) = %.4f at t = %.3f ;  (1/2pi) int dgamma/|rho(rho+1)(rho+2)| = %s  (must be <= kappa_3/2 = 0.2)"
          % (best[0], best[1], mp.nstr(dens, 8)))
    ok &= bool(dens <= mp.mpf(1) / 5)
    print("   kernel identities:", "ALL OK" if ok else "FAILURE")
    return ok


# ----------------------------------------------------------------------------------------------------
# 2. evaluation for T = 2^64
# ----------------------------------------------------------------------------------------------------
def evaluate_T64(quick=False):
    print("=" * 100)
    print("2. evaluation of the bound for T = 2^64")
    T = 2**64
    lam = mp.log(T)
    Jst = J_star(T)
    main = mp.mpf(T)**mp.mpf(2.5) / lam
    if quick:
        Jex = None
        print("   (quick mode: the integral J(2^64) is not evaluated)")
    else:
        Jex = J_exact(T)
        print("   J(T)/(T^2.5/log T)  = %s   (integral, tanh-sinh quadrature)" % mp.nstr(Jex / main, 12))
    print("   J*(T)/(T^2.5/log T) = %s   (closed form, proved in the note)" % mp.nstr(Jst / main, 12))
    PPs = PP_star(T)
    print("   PP*(T)/(T^2.5/log T) = %s" % mp.nstr(PPs / main, 12))
    D0 = D_low0(T)
    print("   D_low0(T)/(T^3/log T) = %s" % mp.nstr(D0 / (mp.mpf(T)**3 / lam), 25))
    td_star = TData(T, Jst, PPs, "closed form")
    td_int = TData(T, Jex, PPs, "integral J") if Jex is not None else None

    # linear closed form (a L + c)/2^32, valid for log q <= Lmax
    Lmax = mp.mpf(2)**25 * LOG2
    c54 = K3[SIGMAS[0]] * (-LOGPI / 2 + PSI[(SIGMAS[0], 1)] / 2 + ZL[SIGMAS[0]])
    d32 = K2[SIGMAS[1]] * (-LOGPI / 2 + PSI[(SIGMAS[1], 1)] / 2 + ZL[SIGMAS[1]])
    c1 = 3 * cH2
    c2 = 3 * (cH1 + 2 * cH0)
    V = cH0 * LOG2 + mp.log(lam / LOG2)
    T2 = mp.mpf(T)**2
    den_min = D0 - 3 * (1 + Lmax / mp.log(3)) * T2
    a_lin = (6 * Jst / 5 + T2 * (c1 / 5 + 2 * c2 / 3 + 3 / mp.log(3))) / den_min * mp.mpf(2)**32
    c_lin = (6 * c54 * Jst + 3 * PPs + T2 * (c1 * c54 + c2 * d32 + 3 * V + 3 * cH0 * ZL[SIGMAS[2]] + 3 + mp.mpf(3) / 4)) / den_min * mp.mpf(2)**32
    print("   linear closed form, valid for 3 <= q, log q <= 2^25 log 2:")
    print("        delta(q, 2^64) <= (a log q + c) / 2^32   with   a = %s ,  c = %s" % (mp.nstr(a_lin, 12), mp.nstr(c_lin, 12)))
    A_RND, C_RND = mp.mpf('1.3023'), mp.mpf('10.9')
    print("        rounded up:  a = %s , c = %s   (a_exact <= a: %s, c_exact <= c: %s)"
          % (A_RND, C_RND, a_lin <= A_RND, c_lin <= C_RND))
    ok = bool(a_lin <= A_RND and c_lin <= C_RND)

    print()
    print("   table  (delta_lin = (1.3023 log q + 10.9)/2^32 ; delta_closed: Lemma B with J*, PP* ; delta_int: with the integral J)")
    print("   %12s %14s %14s %14s %14s" % ("log2(q)", "log q", "delta_lin", "delta_closed", "delta_int"))
    rows = []
    for lg in (1024, 4096, 16384, 65536, 131072, 2**20, 2**24):
        L = lg * fLOG2
        dl = float((A_RND * L + C_RND) / mp.mpf(2)**32)
        dc = delta_q(L, td_star)
        di = delta_q(L, td_int) if td_int is not None else float('nan')
        rows.append((lg, L, dl, dc, di))
        print("   %12d %14.2f %14.6e %14.6e %14.6e" % (lg, L, dl, dc, di))
        ok &= dc <= dl * (1 + 1e-12)
        if td_int is not None:
            ok &= di <= dc * (1 + 1e-12)
    # thresholds
    print()
    for target in (4e-4, 5e-3):
        Llin = float((mp.mpf(target) * mp.mpf(2)**32 - C_RND) / A_RND)
        res = []
        for td in (td_star, td_int):
            if td is None:
                res.append(float('nan'))
                continue
            lo, hi = 1.0, 1e9
            for _ in range(200):
                mid = 0.5 * (lo + hi)
                if delta_q(mid, td) < target:
                    lo = mid
                else:
                    hi = mid
            res.append(lo)
        print("   largest log q with bound < %.0e :  linear form %.6e (log2 q = %.6e) ; closed form %.6e ; integral form %.6e (log2 q = %.6e)"
              % (target, Llin, Llin / fLOG2, res[0], res[1], res[1] / fLOG2))
    Ldom = 131072 * fLOG2
    print("   on the program domain log q < 131072 log 2 = %.2f :  delta < %.6e (linear form), %.6e (closed form)"
          % (Ldom, float((A_RND * Ldom + C_RND) / mp.mpf(2)**32), delta_q(Ldom, td_star)))
    a3d, a2d, omd = A3(Ldom, 1), A2(Ldom, 1), 1.0 + Ldom / math.log(3.0)
    dend = td_star.D0 - 3.0 * omd * td_star.T2
    print("       breakdown there: zero term 6 A_3 J*/Den = %.6e ; prime powers 3 PP*/Den = %.3e ; all T^2-terms = %.3e"
          % (6.0 * a3d * td_star.J / dend, 3.0 * td_star.PP / dend,
             td_star.T2 * (3 * fcH2 * a3d + 3 * (fcH1 + 2 * fcH0) * a2d + 3 * fcH0 * fZL[2.0] + 3 * td_star.V0 + 3 * omd + 0.75) / dend))
    # monotonicity / sup over the domain: delta_q is increasing in log q (checked on a grid)
    grid = np.exp(np.linspace(math.log(math.log(3.0)), math.log(float(Lmax)), 4001))
    vals = np.array([delta_q(L, td_star) for L in grid])
    lin = np.array([float((A_RND * L + C_RND) / mp.mpf(2)**32) for L in grid])
    print("   grid check on log 3 <= log q <= 2^25 log 2 (4001 points): delta_closed increasing: %s ; delta_closed <= delta_lin: %s ; max ratio %.6f"
          % (bool(np.all(np.diff(vals) > 0)), bool(np.all(vals <= lin)), float((vals / lin).max())))
    ok &= bool(np.all(vals <= lin))
    print("   section 2:", "OK" if ok else "FAILURE")
    return ok, td_star, td_int


# ----------------------------------------------------------------------------------------------------
# 3. auxiliary closed forms against direct computation
# ----------------------------------------------------------------------------------------------------
def check_auxiliary(tlist, quick=False):
    print("=" * 100)
    print("3. Lemmas 3.1, 3.2, 3.3, 7.1, 7.2, inequality (2.2) and E1 against direct computation")
    ok = True
    # (a) Taylor kernel identity  h(n) = (T-n)^2/lam + int_n^T (x-n)^2 g(x) dx  and the values H(1), H'(1), H''(1)
    T = mp.mpf(1000)
    lam = mp.log(T)

    def g(x):
        l = mp.log(x)
        return ((T - x)**2 * (1 / (x**3 * l**2) + 3 / (x**3 * l**3) + 3 / (x**3 * l**4))
                + 3 * (T - x) * (1 / (x**2 * l**2) + 2 / (x**2 * l**3)) + 3 / (x * l**2))

    worst = mp.mpf(0)
    for n in (2, 3, mp.mpf('7.5'), 64, 500, 999):
        n = mp.mpf(n)
        lhs = (T - n)**2 / mp.log(n)
        pts = [n] + [mp.mpf(x) for x in (4, 8, 16, 32, 64, 128, 256, 512) if x > n] + [T]
        rhs = (T - n)**2 / lam + mp.quad(lambda x: (x - n)**2 * g(x), pts)
        worst = max(worst, abs(lhs - rhs) / lhs)
    print("   (a) Taylor kernel identity at T=1000, six values of n: max relative error %s" % mp.nstr(worst, 5))
    ok &= worst < mp.mpf(10)**(-15)
    h0, h1, h2 = h_at_2(1000)
    pts = [mp.mpf(x) for x in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1000)]
    m0 = (T - 1)**2 / lam + mp.quad(lambda x: (x - 1)**2 * g(x), pts)
    m1 = 2 * (T - 1) / lam + mp.quad(lambda x: 2 * (x - 1) * g(x), pts)
    m2 = 2 / lam + mp.quad(lambda x: 2 * g(x), pts)
    e = max(abs(m0 - (h0 + h1 + h2 / 2)) / m0, abs(m1 - (h1 + h2)) / m1, abs(m2 - h2) / m2)
    print("       moments of nu_T: int (x-1)^2 = H(1), int 2(x-1) = |H'(1)|, int 2 = H''(1): max relative error %s" % mp.nstr(e, 5))
    ok &= e < mp.mpf(10)**(-15)
    print("       H(1)/T^2 = %s <= cH0 = %s ;  |H'(1)|/T^2 = %s <= cH1 = %s ;  H''(1)/T^2 = %s <= cH2 = %s"
          % (mp.nstr((h0 + h1 + h2 / 2) / T**2, 8), mp.nstr(cH0, 8), mp.nstr((h1 + h2) / T**2, 8), mp.nstr(cH1, 8),
             mp.nstr(h2 / T**2, 8), mp.nstr(cH2, 8)))
    for TT in (2**16, 2**20, 2**64):
        a0, a1, a2 = h_at_2(TT)
        TT2 = mp.mpf(TT)**2
        ok &= bool((a0 + a1 + a2 / 2) <= cH0 * TT2 and (a1 + a2) <= cH1 * TT2 and a2 <= cH2 * TT2)
    # (b) J: two forms and the closed form
    print("   (b) J(T): definition vs (15/16)-form vs closed form J*  (unit T^2.5/log T)")
    jl = [2**16, 2**20] if quick else [2**16, 2**20, 2**22, 2**32]
    for TT in jl:
        main = mp.mpf(TT)**mp.mpf(2.5) / mp.log(TT)
        j1, j2, js = J_direct(TT), J_exact(TT), J_star(TT)
        good = abs(j1 - j2) / j2 < mp.mpf(10)**(-12) and j2 <= js
        ok &= bool(good)
        print("       T=2^%-3d  J_def=%s  J_(15/16)=%s  J*=%s   %s"
              % (int(round(math.log2(TT))), mp.nstr(j1 / main, 12), mp.nstr(j2 / main, 12), mp.nstr(js / main, 12), "OK" if good else "FAIL"))
    # (c) PP, D_low, Rosser-Schoenfeld on a range
    print("   (c) PP(T) exact vs PP*(T);  sum of w(p) vs D_low0(T);  Rosser-Schoenfeld (3.5),(3.6) for integers 17 <= m < min(T,2^22)")
    out = {}
    for TT in tlist:
        pr = primes_upto(TT - 1)
        ppx = PP_exact(TT, pr)
        pps = PP_star(TT)
        Dall = sum(3 * (TT - int(p))**2 - 3 * (TT - int(p)) + 1 for p in pr)     # exact integer
        d0 = D_low0(TT)
        mmax = min(TT, 2**22)                     # the two inequalities are checked for the integers 17 <= m < min(T, 2^22)
        m = np.arange(17, mmax, dtype=np.float64)
        pi_m = np.searchsorted(pr, np.arange(17, mmax), side='right').astype(np.float64)
        rs_lo = bool(np.all(pi_m > m / np.log(m)))
        rs_hi = bool(np.all(pi_m < 1.25506 * m / np.log(m)))
        del m, pi_m
        good = (mp.mpf(ppx.numerator) / ppx.denominator <= pps) and (d0 <= Dall) and rs_lo and rs_hi
        ok &= bool(good)
        print("       T=2^%-3d PP/T^2=%.4f PP*/T^2=%.4f | sum_w/D_low0=%.6f | pi(m)>m/log m: %s, pi(m)<1.25506 m/log m: %s   %s"
              % (int(round(math.log2(TT))), float(mp.mpf(ppx.numerator) / ppx.denominator / mp.mpf(TT)**2), float(pps / mp.mpf(TT)**2),
                 float(mp.mpf(Dall) / d0), rs_lo, rs_hi, "OK" if good else "FAIL"))
        out[TT] = (pr, ppx)
    print("   section 3:", "OK" if ok else "FAILURE")
    return ok, out


# ----------------------------------------------------------------------------------------------------
# 4. explicit formula against actual zeros
# ----------------------------------------------------------------------------------------------------
def small_characters():
    """six primitive characters: (name, q, parity a, list of values chi(0..q-1), real?)."""
    out = []
    out.append(("chi_-3 (mod 3, real, odd)", 3, 1, [0, 1, -1], True))
    out.append(("chi_-4 (mod 4, real, odd)", 4, 1, [0, 1, 0, -1], True))
    out.append(("chi_5  (mod 5, real, even)", 5, 0, [0, 1, -1, -1, 1], True))
    out.append(("chi_8  (mod 8, real, even)", 8, 0, [0, 1, 0, -1, 0, -1, 0, 1], True))
    v = [0] * 5
    x = 1
    for k in range(4):
        v[x] = mp.mpc(0, 1)**k
        x = (x * 2) % 5
    out.append(("chi mod 5 with chi(2)=i (complex, odd)", 5, 1, v, False))
    v = [0] * 7
    x = 1
    w = mp.exp(2j * mp.pi / 3)
    for k in range(6):
        v[x] = w**k
        x = (x * 3) % 7
    out.append(("chi mod 7 with chi(3)=e(1/3) (complex, even)", 7, 0, v, False))
    return out


def find_zeros(chi, q, a, real, H, step):
    """ordinates gamma of the zeros 1/2 + i gamma of L(s,chi) with |gamma| <= H (sign changes of a real Z-function)."""
    def lam_fn(t):
        s = mp.mpc(0.5, t)
        # exp(pi t/4) compensates the decay of the Gamma factor
        return (mp.mpf(q) / mp.pi)**((s + a) / 2) * mp.gamma((s + a) / 2) * mp.dirichlet(s, chi) * mp.exp(mp.pi * abs(t) / 4)
    v0 = lam_fn(mp.mpf('1.2345'))
    eps_half = mp.sqrt(v0 / mp.conj(v0))          # square root of the root number (up to sign)

    def z(t):
        return mp.re(lam_fn(t) / eps_half)
    ts = [mp.mpf(k) * step for k in range(0 if real else -int(H / step), int(H / step) + 1)]
    vals = [z(t) for t in ts]
    zeros = []
    for i in range(len(ts) - 1):
        if vals[i] == 0:
            zeros.append(ts[i])
        elif vals[i] * vals[i + 1] < 0:
            zeros.append(mp.findroot(z, (ts[i], ts[i + 1]), solver='illinois', tol=1e-18, maxsteps=100))
    if real:
        zeros = [-g for g in zeros if g != 0] + zeros
    return sorted(zeros)


def check_explicit_formula(quick=False):
    print("=" * 100)
    print("4. explicit formula (4.1) of Proposition 4.1 [EF] and the identity of Lemma 5.1 [ZS] against actual zeros of L(s,chi)")
    old = mp.mp.dps
    mp.mp.dps = 25
    H = mp.mpf(30 if quick else 80)
    step = mp.mpf('0.1' if quick else '0.05')
    ok = True
    data = []
    min_margin = mp.inf
    max_rel = mp.mpf(0)
    xs = [mp.mpf(x) for x in ('2.5', '7', '19.3', '60', '200')]
    for name, q, a, chi, real in small_characters():
        t0 = time.time()
        zs = find_zeros(chi, q, a, real, H, step)
        rhos = [mp.mpc(0.5, g) for g in zs]
        # completeness of the list of zeros: Riemann-von Mangoldt main term
        nexp = H / mp.pi * mp.log(q * H / (2 * mp.pi * mp.e))
        Lf = lambda s: mp.dirichlet(s, chi)
        LL = lambda s: mp.dirichlet(s, chi, 1) / mp.dirichlet(s, chi)
        LL2 = LL(mp.mpf(2))

        def Phi(s):          # sum over nontrivial zeros of 1/(s-rho) - 1/(2-rho)  =  xi'/xi(s) - xi'/xi(2)
            return LL(s) - LL2 + (mp.digamma((s + a) / 2) - mp.digamma((mp.mpf(2) + a) / 2)) / 2

        def Phi_at(n):       # removable singularities at the trivial zeros: symmetric average
            e = mp.mpf(10)**(-8)
            mp.mp.dps = 45
            v = (Phi(mp.mpf(n) + e) + Phi(mp.mpf(n) - e)) / 2
            mp.mp.dps = 25
            return v
        P0, P1, P2 = Phi_at(0), Phi_at(-1), Phi_at(-2)
        S1 = -P0
        S2 = 2 * (P1 - P0)
        S3 = -P0 + 2 * P1 - P2
        tail3 = (mp.log(q * H / (2 * mp.pi)) / (2 * H**2) + 1 / (4 * H**2)) / mp.pi      # ~ sum_{|gamma|>H} |gamma|^-3

        def triv(x):
            def term(k):
                m = a + 2 * int(k)
                if m == 0:
                    I = x**2 * mp.log(x) - mp.mpf(3) / 2 * x**2 + 2 * x - mp.mpf(1) / 2
                elif m == 1:
                    I = x**2 - 2 * x * mp.log(x) - 1
                elif m == 2:
                    I = x**2 / 2 - 2 * x + mp.mpf(3) / 2 + mp.log(x)
                else:
                    I = x**2 * (1 - x**(-m)) / m - 2 * x * (1 - x**(1 - m)) / (m - 1) + (1 - x**(2 - m)) / (m - 2)
                return I - (x - 1)**2 / (m + 2)
            return mp.nsum(term, [0, mp.inf])
        worst = mp.mpf(0)
        lines = []
        for x in xs:
            lhs = mp.mpc(0)
            for n in range(2, int(x) + 1):
                fac = sympy.factorint(n)
                if len(fac) == 1:
                    p = list(fac.keys())[0]
                    lhs += mp.log(p) * chi[n % q] * (x - n)**2
            zsum = mp.fsum(2 * x**(r + 2) / (r * (r + 1) * (r + 2)) for r in rhos)
            rhs = -(x - 1)**2 * LL2 - zsum + S3 + (x - 1) * S2 + (x - 1)**2 * S1 - triv(x)
            err = abs(lhs - rhs)
            tol = 2 * x**mp.mpf(2.5) * tail3 * mp.mpf('1.5') + mp.mpf(10)**(-10)
            worst = max(worst, err / tol)
            if err > 0:
                min_margin = min(min_margin, tol / err)
            if abs(lhs) > 0:
                max_rel = max(max_rel, err / abs(lhs))
            lines.append("          x=%-6s Psi_2=%-28s |EF residual|=%-10s allowed (truncation of the zero sum) %s"
                         % (mp.nstr(x, 5), mp.nstr(lhs, 10), mp.nstr(err, 3), mp.nstr(tol, 3)))
        # zero-sum identity ZS and the size of Z_3, Z_2
        zs_lines = []
        zs_ok = True
        for sig in SIGMAS:
            t = sig - mp.mpf(1) / 2
            part = mp.fsum(t / (t * t + g * g) for g in zs)
            tail = t / mp.pi * (mp.log(q * H / (2 * mp.pi)) + 1) / H
            rhs = mp.log(mp.mpf(q) / mp.pi) / 2 + mp.digamma((sig + a) / 2) / 2 + mp.re(LL(sig))
            rel = abs(part + tail - rhs) / rhs
            zs_ok &= bool(rel < mp.mpf('0.02'))
            zs_lines.append("sigma=%s: zeros %s + tail %s = %s vs formula %s (rel.diff %s)"
                            % (mp.nstr(sig, 3), mp.nstr(part, 6), mp.nstr(tail, 4), mp.nstr(part + tail, 6), mp.nstr(rhs, 6), mp.nstr(rel, 2)))
        Z3 = mp.fsum(1 / abs(r * (r + 1) * (r + 2)) for r in rhos) + tail3
        Z2 = mp.fsum(1 / abs(r * (r + 1)) for r in rhos) + (mp.log(q * H / (2 * mp.pi)) + 1) / (mp.pi * H)
        b3, b2 = A3(math.log(q), a), A2(math.log(q), a)
        good = worst <= 1 and zs_ok and Z3 <= b3 and Z2 <= b2
        ok &= bool(good)
        print("   %s: %d zeros with |gamma| <= %s (main term of the counting formula: %.1f)   [%.1fs]"
              % (name, len(zs), mp.nstr(H, 3), float(nexp), time.time() - t0))
        for l in lines:
            print(l)
        for l in zs_lines:
            print("          ZS  " + l)
        print("          Z_3 = %s <= A_3 = %.4f ;  Z_2 = %s <= A_2 = %.4f     %s"
              % (mp.nstr(Z3, 6), b3, mp.nstr(Z2, 6), b2, "OK" if good else "FAIL"))
        data.append(dict(name=name, q=q, a=a, chi=chi, zeros=[float(g) for g in zs], LL2=complex(LL2), S1=complex(S1), S2=complex(S2),
                         S3=complex(S3), Z3=float(Z3), Z2=float(Z2), tail3=float(tail3), H=float(H)))
    print("   EF residuals: at most %s of |Psi_2| ; the truncation allowance exceeds the residual by a factor >= %s in all 30 cases"
          % (mp.nstr(max_rel, 2), mp.nstr(min_margin, 3)))
    mp.mp.dps = old
    print("   section 4:", "OK" if ok else "FAILURE")
    return ok, data


def check_integrated_formula(data, T, primes):
    """
    section 4b: the explicit formula integrated against nu_T, i.e. the identity behind (6.1) in Proposition 6.1:
       S_Lambda := sum_{2<=n<T} Lambda(n) chi(n) (T-n)^2/log n
                 = - L'/L(2) H(1) - sum_rho 2 M(rho)/(rho(rho+1)(rho+2)) + (H''(1)/2) S3 + (|H'(1)|/2) S2 + H(1) S1 - sum_k U_{m_k},
       M(rho) = int x^(rho+2) d nu_T(x),   U_m = int_1^T y^(-m-1) H(y) dy - H(1)/(m+2).
    Both sides are computed independently (left: sieve; right: zeros of section 4 and numerical quadrature).
    """
    print("=" * 100)
    print("4b. explicit formula integrated against nu_T (identity behind (6.1), Proposition 6.1) at T' = 2^%d, and the inequalities of its proof" % int(round(math.log2(T))))
    ok = True
    Tf = float(T)
    lamf = math.log(Tf)
    h0, h1, h2 = h_at_2(T)
    H1, H1p, H2 = h0 + h1 + h2 / 2, h1 + h2, h2
    # composite Gauss-Legendre in v = log x on [log 2, log T]
    npan = 8000
    nd, wt = np.polynomial.legendre.leggauss(8)
    edges = np.linspace(math.log(2.0), lamf, npan + 1)
    mid = 0.5 * (edges[1:] + edges[:-1])
    half = 0.5 * (edges[1:] - edges[:-1])
    v = (mid[:, None] + half[:, None] * nd[None, :]).ravel()
    wv = (half[:, None] * wt[None, :]).ravel()
    x = np.exp(v)
    g = ((Tf - x)**2 * (1 / (x**3 * v**2) + 3 / (x**3 * v**3) + 3 / (x**3 * v**4))
         + 3 * (Tf - x) * (1 / (x**2 * v**2) + 2 / (x**2 * v**3)) + 3 / (x * v**2))
    base = wv * g * x * x**2.5                       # g(x) x^(5/2) dx, dx = x dv
    Jnum = Tf**2.5 / lamf + base.sum()
    Jmp = float(J_exact(T))
    print("   J(T') by Gauss-Legendre %.10e, by tanh-sinh %.10e (relative difference %.1e)" % (Jnum, Jmp, abs(Jnum - Jmp) / Jmp))
    ok &= abs(Jnum - Jmp) / Jmp < 1e-9
    T2 = Tf * Tf

    def Hfun(y):
        if y >= 2:
            return (mp.mpf(T) - y)**2 / mp.log(y)
        return h0 + h1 * (2 - y) + h2 / 2 * (2 - y)**2
    brk = [mp.mpf(1), mp.mpf(2)] + [mp.mpf(2)**k for k in range(2, int(round(math.log2(T))) + 1)]
    for d in data:
        q, a, chi, zs = d['q'], d['a'], d['chi'], np.array(d['zeros'])
        # left side by direct summation
        tab = np.array([complex(c) for c in chi])
        S = 0.0 + 0.0j
        k = 1
        while 2**k < T:
            pk = primes.astype(np.float64)**k
            sel = pk < Tf
            if not sel.any():
                break
            pp = primes[sel]
            S += (tab[pp % q]**k * (Tf - pk[sel])**2).sum() / k
            k += 1
        # right side
        M = np.empty(len(zs), dtype=np.complex128)
        for i0 in range(0, len(zs), 40):
            gam = zs[i0:i0 + 40]
            M[i0:i0 + 40] = Tf**2.5 * np.exp(1j * gam * lamf) / lamf + (base[None, :] * np.exp(1j * gam[:, None] * v[None, :])).sum(axis=1)
        rho = 0.5 + 1j * zs
        ZP = (2 * M / (rho * (rho + 1) * (rho + 2))).sum()
        U = mp.quad(lambda y: y**(-a - 1) * (Hfun(y) - H1 / y**2) / (1 - y**(-2)), brk) - H1 * mp.quad(lambda y: y**(-a - 1) / (y * y - 1), [mp.mpf(T), mp.inf])
        Uf = float(U)
        low = -d['LL2'] * float(H1) + float(H2) / 2 * d['S3'] + float(H1p) / 2 * d['S2'] + float(H1) * d['S1'] - Uf
        rhs = -ZP + low
        err = abs(S - rhs) / T2
        tol = 2 * Jmp / T2 * d['tail3'] * 1.5 + 1e-6
        # the inequalities of Proposition 6.1 with the true zero sums
        V = (float(cH0) if a == 1 else float(cH0) * fLOG2 + math.log(lamf / fLOG2)) * T2
        low_bound = (fcH2 * d['Z3'] + (fcH1 + 2 * fcH0) * d['Z2'] + fcH0 * abs(d['LL2'])) * T2 + V
        good = err <= tol and abs(ZP) <= 2 * d['Z3'] * Jmp and abs(low) <= low_bound and abs(Uf) <= V and abs(S) <= 2 * d['Z3'] * Jmp + low_bound
        ok &= bool(good)
        print("   %s" % d['name'])
        print("        S_Lambda/T^2: direct %s ; from zeros %s ; |difference| %.2e (allowed by truncation at |gamma|<=%g: %.2e)"
              % ("%.6f%+.6fi" % (S.real / T2, S.imag / T2), "%.6f%+.6fi" % (rhs.real / T2, rhs.imag / T2), err, d['H'], tol))
        print("        zero part |ZP|/T^2 = %.5f <= 2 Z_3 J/T^2 = %.5f ; lower-order part %.5f <= %.5f ; trivial zeros |sum U|/T^2 = %.5f <= V_a/T^2 = %.5f   %s"
              % (abs(ZP) / T2, 2 * d['Z3'] * Jmp / T2, abs(low) / T2, low_bound / T2, abs(Uf) / T2, V / T2, "OK" if good else "FAIL"))
    print("   section 4b:", "OK" if ok else "FAILURE")
    return ok


# ----------------------------------------------------------------------------------------------------
# 5. sanity experiment
# ----------------------------------------------------------------------------------------------------
def factor_small(q):
    f = {}
    d = 2
    while d * d <= q:
        while q % d == 0:
            f[d] = f.get(d, 0) + 1
            q //= d
        d += 1
    if q > 1:
        f[q] = f.get(q, 0) + 1
    return f


def primitive_root(p, e):
    """a primitive root modulo p^e (p odd prime)."""
    fac = list(factor_small(p - 1).keys())
    g = 2
    while True:
        if all(pow(g, (p - 1) // r, p) != 1 for r in fac):
            break
        g += 1
    if e >= 2 and pow(g, p - 1, p * p) == 1:
        g += p
    return g


def powers_mod(g, n, m):
    """array [g^0, g^1, ..., g^(n-1)] mod m (m < 2^31), by doubling."""
    pw = np.ones(1, dtype=np.int64)
    gk = g % m
    while len(pw) < n:
        pw = np.concatenate((pw, (pw * gk) % m))
        gk = (gk * gk) % m
    return pw[:n]


def char_group(q):
    """
    structure of the character group of (Z/q)^*.
    returns shape, flat (flat[r] = position of the unit r in the index grid, -1 for non-units),
            cond (conductor of the character with index tuple j), par (parity a of that character).
    """
    fac = factor_small(q)
    axes = []
    for p in sorted(fac):
        e = fac[p]
        m = p**e
        if p == 2:
            if e == 1:
                continue
            x = np.arange(m)
            dl = np.full(m, -1, dtype=np.int64)
            odd = (x % 2 == 1)
            dl[odd] = (x[odd] % 4 == 3).astype(np.int64)
            axes.append(dict(kind='sign', m=m, n=2, dlog=dl, e=e))
            if e >= 3:
                n5 = 2**(e - 2)
                pw = powers_mod(5, n5, m)
                dl5 = np.full(m, -1, dtype=np.int64)
                dl5[pw] = np.arange(n5)
                dl5[(m - pw) % m] = np.arange(n5)
                axes.append(dict(kind='five', m=m, n=n5, dlog=dl5, e=e))
        else:
            n = (p - 1) * p**(e - 1)
            g = primitive_root(p, e)
            pw = powers_mod(g, n, m)
            dl = np.full(m, -1, dtype=np.int64)
            dl[pw] = np.arange(n)
            axes.append(dict(kind='odd', m=m, n=n, dlog=dl, p=p, e=e))
    shape = tuple(ax['n'] for ax in axes)
    r = np.arange(q, dtype=np.int64)
    unit = np.gcd(r, q) == 1
    ru = r[unit]
    idx = np.zeros(len(ru), dtype=np.int64)
    for ax in axes:
        idx = idx * ax['n'] + ax['dlog'][ru % ax['m']]
    flat = np.full(q, -1, dtype=np.int64)
    flat[unit] = idx
    cond = np.ones(shape, dtype=np.int64)
    par = np.zeros(shape, dtype=np.int64)
    for t, ax in enumerate(axes):
        j = np.arange(ax['n'], dtype=np.int64)
        sh = [1] * len(axes)
        sh[t] = ax['n']
        if ax['kind'] == 'odd':
            p, e = ax['p'], ax['e']
            v = np.zeros(ax['n'], dtype=np.int64)
            jj = j.copy()
            for _ in range(e - 1):
                div = (jj % p == 0) & (j > 0)
                v[div] += 1
                jj[div] //= p
            c = np.where(j == 0, 1, p**(e - np.minimum(v, e - 1)))
            cond = cond * c.reshape(sh)
            par = par + (j % 2).reshape(sh)
        elif ax['kind'] == 'sign':
            par = par + j.reshape(sh)
            if ax['e'] == 2:
                cond = cond * np.where(j == 1, 4, 1).reshape(sh)
        else:   # 'five' : joint with the sign axis, which is the previous axis
            e = ax['e']
            v = np.zeros(ax['n'], dtype=np.int64)
            jj = j.copy()
            for _ in range(e):
                div = (jj % 2 == 0) & (jj > 0)
                v[div] += 1
                jj[div] //= 2
            js = np.arange(2, dtype=np.int64).reshape(2, 1)
            j5 = j.reshape(1, -1)
            c = np.where(j5 == 0, np.where(js == 1, 4, 1), 2**(e - v.reshape(1, -1)))
            sh2 = [1] * len(axes)
            sh2[t - 1] = 2
            sh2[t] = ax['n']
            cond = cond * c.reshape(sh2)
    par = par % 2
    return shape, flat, cond, par, axes


def selftest_char_group():
    """brute-force validation of conductors, parities and of the FFT convention for all q in 3..64."""
    ok = True
    for q in range(3, 65):
        shape, flat, cond, par, axes = char_group(q)
        units = [r for r in range(q) if math.gcd(r, q) == 1]
        phi = len(units)
        if phi == 1:
            continue
        ns = np.array(shape)
        # index tuples of the units
        idx = np.array([np.unravel_index(flat[r], shape) for r in units])        # (phi, k)
        rng = np.random.default_rng(q)
        W = rng.random(phi)
        grid = np.zeros(shape)
        grid.flat[flat[units]] = W
        fft = np.fft.fftn(grid)
        for jflat in range(phi):
            j = np.array(np.unravel_index(jflat, shape))
            vals = np.exp(2j * np.pi * (idx * j / ns).sum(axis=1))               # chi_j on the units
            # multiplicativity (the index map is a homomorphism)
            if q <= 30:
                for i1, r1 in enumerate(units[:6]):
                    for i2, r2 in enumerate(units):
                        i3 = units.index(r1 * r2 % q)
                        ok &= abs(vals[i1] * vals[i2] - vals[i3]) < 1e-9
            # conductor by definition
            f = None
            for d in sorted(sympy.divisors(q)):
                if all(abs(vals[i] - 1) < 1e-9 for i, r in enumerate(units) if (r - 1) % d == 0):
                    f = d
                    break
            ok &= (f == cond.flat[jflat])
            ok &= abs(vals[units.index(q - 1)] - (-1)**int(par.flat[jflat])) < 1e-9
            ok &= abs(abs((vals * W).sum()) - abs(fft.flat[jflat])) < 1e-9
        if not ok:
            print("   selftest fails at q =", q)
            return False
    return ok


def run_experiment(T, primes, td_int, td_star, moduli, label, verbose_top=5):
    """
    for every q in moduli and every nonprincipal chi mod q: true b(chi) and the bounds.
    returns dict with maxima.
    """
    p = primes[(primes > 2) & (primes < T)]
    w = (3.0 * (T - p).astype(np.float64)**2 - 3.0 * (T - p).astype(np.float64) + 1.0)
    best = dict(r1=0.0, r2=0.0, r3=0.0)
    where = {}
    nchar = 0
    top = []
    cache = {}
    for q in moduli:
        shape, flat, cond, par, axes = char_group(q)
        phi = int(np.prod(shape)) if len(shape) else 1
        if phi <= 1:
            continue
        res = p % q
        keep = flat[res] >= 0                       # primes not dividing q
        grid = np.bincount(flat[res[keep]], weights=w[keep], minlength=phi).reshape(shape)
        ft = np.abs(np.fft.fftn(grid))
        D = float(grid.sum())
        if D <= 0:
            continue
        b = ft / D
        b.flat[0] = 0.0                              # principal character
        nchar += phi - 1
        om = len(set(factor_small(2 * q).keys()))
        logq = math.log(q)
        # bound for each (conductor, parity)
        key = cond * 2 + par
        uk, inv = np.unique(key.ravel(), return_inverse=True)
        d1 = np.empty(len(uk))
        d3 = np.empty(len(uk))
        for i, k in enumerate(uk):
            f, a = int(k) // 2, int(k) % 2
            if f < 3:
                d1[i] = d3[i] = float('inf')
                continue
            ck = (f, a, om)
            if ck not in cache:
                cache[ck] = (delta_bound(math.log(f), a, om, td_int), delta_bound(math.log(f), a, om, td_star))
            d1[i], d3[i] = cache[ck]
        d1g = d1[inv].reshape(b.shape)
        d3g = d3[inv].reshape(b.shape)
        r1 = b / d1g                                 # conductor- and parity-specific, integral form
        r3 = b / d3g                                 # same with the closed forms J*, PP*
        dq = delta_q(logq, td_int)
        r2max = float(b.max() / dq)                  # bound depending on (q,T) only
        i1 = int(np.argmax(r1))
        m1 = float(r1.flat[i1])
        top.append((m1, q, int(cond.flat[i1]), int(par.flat[i1]), float(b.flat[i1]), float(d1g.flat[i1])))
        if m1 > best['r1']:
            best['r1'] = m1
            where['r1'] = (q, int(cond.flat[i1]), int(par.flat[i1]), float(b.flat[i1]), float(d1g.flat[i1]))
        if r2max > best['r2']:
            best['r2'] = r2max
            where['r2'] = (q, float(b.max()), dq)
        m3 = float(r3.max())
        if m3 > best['r3']:
            best['r3'] = m3
    top.sort(reverse=True)
    print("   %s: T'=2^%d, %d moduli, %d nonprincipal characters" % (label, int(round(math.log2(T))), len(moduli), nchar))
    if 'r1' in where:
        q, f, a, bb, dd = where['r1']
        print("        max true/bound (Lemma B, conductor and parity of each chi, J integral, PP exact) = %.4f at q'=%d, conductor %d, parity a=%d: b=%.6e, delta=%.6e"
              % (best['r1'], q, f, a, bb, dd))
        q, bb, dd = where['r2']
        print("        max true/bound (bound in (q,T) only: f=q, omega<=1+log q/log 3)              = %.4f at q'=%d: max b=%.6e, delta=%.6e"
              % (best['r2'], q, bb, dd))
        print("        max true/bound (closed forms J*, PP* instead of J, PP)                        = %.4f" % best['r3'])
        print("        largest ratios: " + "; ".join("%.3f (q'=%d,f=%d,a=%d)" % (t[0], t[1], t[2], t[3]) for t in top[:verbose_top]))
    return best, where, nchar


def sanity_experiment(aux, quick=False, large=True):
    print("=" * 100)
    print("5. SANITY EXPERIMENT: true b(chi) for all nonprincipal characters modulo q' at scaled-down T'")
    st = selftest_char_group()
    print("   self-test of the character-group code (conductor, parity, FFT convention; brute force for q=3..64):", "OK" if st else "FAILURE")
    ok = st
    overall = 0.0
    overall_where = None
    total_chars = 0
    summary = []
    plan = []
    if quick:
        plan.append((2**16, list(range(3, 301)), [1009, 2310, 4096, 30030]))
        plan.append((2**20, list(range(3, 301)), [2310, 30030, 65537]))
    else:
        plan.append((2**16, list(range(3, 1001)), [1009, 2003, 2187, 2310, 2520, 3125, 4096, 4999, 9973, 30030, 65537, 131071, 510510, 1000003]))
        plan.append((2**20, list(range(3, 3001)), [3003, 3465, 4096, 4620, 4999, 5005, 6561, 9973, 15625, 30030, 65537, 131071, 510510, 1000003, 1048576, int(sympy.nextprime(2**20))]))
        plan.append((2**22, list(range(3, 1201)), [2003, 2310, 2520, 3125, 4096, 4620, 4999, 30030, 65537, 510510, 1000003, int(sympy.nextprime(2**22))]))
        plan.append((2**24, list(range(3, 201)), [1009, 2310, 4096, 30030, 65537, 1000003]))
        plan.append((2**26, list(range(3, 61)), [1009, 65537, 1000003, int(sympy.nextprime(2**22))]))
    for T, small, special in plan:
        t0 = time.time()
        primes, ppx = aux[T]
        J = J_exact(T)
        td_int = TData(T, J, mp.mpf(ppx.numerator) / ppx.denominator, "integral J, exact PP")
        td_star = TData(T, J_star(T), PP_star(T), "closed forms")
        print("   T'=2^%d: J/T^2=%.4f, PP/T^2=%.4f, D_low0/T^2=%.2f ; closed forms: J*/T^2=%.4f, PP*/T^2=%.4f   %s"
              % (int(round(math.log2(T))), td_int.J / td_int.T2, td_int.PP / td_int.T2, td_int.D0 / td_int.T2,
                 td_star.J / td_star.T2, td_star.PP / td_star.T2, stamp()))
        for lab, mods in (("all q' in [%d,%d]" % (small[0], small[-1]), small), ("special and large q'", special)):
            if lab.startswith("special") and not large:
                mods = [m for m in mods if m <= 10000]
            best, where, nchar = run_experiment(T, primes, td_int, td_star, mods, lab)
            total_chars += nchar
            summary.append((T, lab, len(mods), nchar, best['r1'], best['r2'], best['r3']))
            for k in ('r1', 'r2', 'r3'):
                ok &= best[k] <= 1.0
            if best['r1'] > overall:
                overall = best['r1']
                overall_where = (T, where.get('r1'))
        print("        time for this T': %.1fs" % (time.time() - t0))
    print("   summary (maximal ratio true/bound):")
    print("   %6s %-24s %8s %12s %12s %12s %12s" % ("T'", "moduli", "#moduli", "#characters", "Lemma B", "Cor. B1", "closed forms"))
    for T, lab, nm, nc, r1, r2, r3 in summary:
        print("   %6s %-24s %8d %12d %12.4f %12.4f %12.4f" % ("2^%d" % int(round(math.log2(T))), lab, nm, nc, r1, r2, r3))
    print("   total number of (T', q', chi) tested: %d" % total_chars)
    print("   LARGEST RATIO true/bound over the whole experiment: %.4f at T'=2^%d, (q', conductor, parity, b, delta) = %s"
          % (overall, int(round(math.log2(overall_where[0]))), overall_where[1]))
    print("   section 5:", "OK (ratio never exceeds 1)" if ok else "FAILURE")
    return ok


# ----------------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="smaller ranges (for a fast smoke test)")
    ap.add_argument("--no-zeros", action="store_true", help="skip section 4 (zeros of L-functions)")
    ap.add_argument("--no-large", action="store_true", help="skip the moduli above 10^4 in section 5")
    args = ap.parse_args()
    print("sampler_bound_B_check.py   python %s, numpy %s, mpmath %s, sympy %s" % (sys.version.split()[0], np.__version__, mp.__version__, sympy.__version__))
    print("=" * 100)
    print("0. constants")
    for s in SIGMAS:
        print("   -zeta'/zeta(%s) = %s    psi(%s) = %s    psi(%s) = %s"
              % (mp.nstr(s, 4), mp.nstr(ZL[s], 15), mp.nstr(s / 2, 5), mp.nstr(PSI[(s, 0)], 15), mp.nstr((s + 1) / 2, 5), mp.nstr(PSI[(s, 1)], 15)))
    print("   cH0 = %s   cH1 = %s   cH2 = %s   cBDY = %s" % (mp.nstr(cH0, 12), mp.nstr(cH1, 12), mp.nstr(cH2, 12), mp.nstr(cBDY, 12)))
    print("   3 cH2 = %s   3(cH1 + 2 cH0) = %s   3 cH0 (|zeta'/zeta(2)| + log 2) + 3/4 = %s"
          % (mp.nstr(3 * cH2, 10), mp.nstr(3 * (cH1 + 2 * cH0), 10), mp.nstr(3 * cH0 * (ZL[SIGMAS[2]] + LOG2) + mp.mpf(3) / 4, 10)))
    for a in (0, 1):
        print("   parity a=%d:  A_3(f) = min( log f/5 + %s , 4 log f/15 + %s , 2 log f/5 + %s )" % (
            a, mp.nstr(K3[SIGMAS[0]] * (-LOGPI / 2 + PSI[(SIGMAS[0], a)] / 2 + ZL[SIGMAS[0]]), 10),
            mp.nstr(K3[SIGMAS[1]] * (-LOGPI / 2 + PSI[(SIGMAS[1], a)] / 2 + ZL[SIGMAS[1]]), 10),
            mp.nstr(K3[SIGMAS[2]] * (-LOGPI / 2 + PSI[(SIGMAS[2], a)] / 2 + ZL[SIGMAS[2]]), 10)))
        print("                A_2(f) = min( 2 log f/3 + %s , log f + %s )" % (
            mp.nstr(K2[SIGMAS[1]] * (-LOGPI / 2 + PSI[(SIGMAS[1], a)] / 2 + ZL[SIGMAS[1]]), 10),
            mp.nstr(K2[SIGMAS[2]] * (-LOGPI / 2 + PSI[(SIGMAS[2], a)] / 2 + ZL[SIGMAS[2]]), 10)))
    results = {}
    results['kernel'] = check_kernel_identities()
    print(stamp())
    results['T64'], td_star, td_int = evaluate_T64(quick=args.quick)
    print(stamp())
    tl = [2**16, 2**20] if args.quick else [2**16, 2**20, 2**22, 2**24, 2**26]
    results['aux'], aux = check_auxiliary(tl, quick=args.quick)
    print(stamp())
    if not args.no_zeros:
        results['EF'], efdata = check_explicit_formula(quick=args.quick)
        print(stamp())
        results['EF-integrated'] = check_integrated_formula(efdata, 2**20, aux[2**20][0])
        print(stamp())
    results['sanity'] = sanity_experiment(aux, quick=args.quick, large=not args.no_large)
    print(stamp())
    print("=" * 100)
    print("SUMMARY: " + ", ".join("%s: %s" % (k, "OK" if v else "FAIL") for k, v in results.items()))
    return 0 if all(results.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
