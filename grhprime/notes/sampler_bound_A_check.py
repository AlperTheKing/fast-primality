#!/usr/bin/env python3
"""
sampler_bound_A_check.py  --  numerical companion of notes/sampler_bound_A.md
(derivation A of the bias lemma for the base law mu; route: psi_1 and its explicit formula).

Python 3.11, needs mpmath, numpy, sympy.  Single-threaded.  Typical run: a few minutes.

What it does (section numbers are printed in the output):
  [0] constants of the Lemma
  [1] closed forms (logarithmic integral) for I(T), Z0(T), I0(T) against quadrature at T = 2^20 and
      against monotone Riemann-sum brackets at T = 2^64
  [2] evaluation of the bound: table for T = 2^64, thresholds, constants of the Corollary
  [3] elementary inequalities used in the proof: P(T) >= Pi_2(T), Z >= Z0(T), simplified constants
  [4] the calculus chain: int_2^T Phi g'' du by quadrature against the closed form used in the proof
  [5] the explicit formula for psi_1(u, chi) with all constants, against zeros computed numerically
      for six primitive characters (both parities, real and complex); the partial-fraction constants;
      the zero-sum identity at sigma_0
  [6] the pointwise bound |psi_1(u, chi)| <= Phi(u) for primitive characters of small conductor
  [7] SANITY EXPERIMENT: true b(chi) for every nonprincipal character modulo q' under the law with
      T' = 2^20, 2^22, 2^24, against the bound of the Lemma evaluated at (q', T')
Every comparison "true <= bound" is asserted; the script exits with status 1 if one fails.

Usage:  python3 sampler_bound_A_check.py [--tbits 20,22,24] [--skip-zeros] [--quick]
        python3 sampler_bound_A_check.py --eval LOG2Q [--T-bits 64]     (only evaluate the bound)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, math, cmath, time, argparse, functools
import numpy as np
import mpmath as mp
from sympy import factorint, primitive_root, divisors, nextprime

print = functools.partial(print, flush=True)      # unbuffered output
mp.mp.dps = 40
FAILURES = []


def check(cond, msg):
    """record a failed assertion (the script goes on, and exits with status 1 at the end)"""
    if not cond:
        FAILURES.append(msg)
        print("   *** FAILED:", msg)
    return cond


# --------------------------------------------------------------------------------------------
# [0] constants of the Lemma
# --------------------------------------------------------------------------------------------
SQ3 = mp.sqrt(3)
SIGMA0 = (1 + SQ3) / 2                                   # sigma_0 = (1+sqrt 3)/2
ELL0 = -mp.zeta(SIGMA0, derivative=1) / mp.zeta(SIGMA0)   # -zeta'/zeta(sigma_0)
ELL2 = -mp.zeta(2, derivative=1) / mp.zeta(2)             # -zeta'/zeta(2)
LOG2 = mp.log(2)


def C_fa(logf, a, ell=None):
    """zero-sum bound C(f,a) >= sum_rho 1/|rho(rho+1)|  (Proposition 7, (4.7)).
    With ell = Re L'/L(sigma_0, chi*) instead of ELL0 it is the sharper form (4.6)."""
    if ell is None:
        ell = ELL0
    return 2 / SQ3 * (mp.mpf(logf) / 2 - mp.log(mp.pi) / 2 + mp.digamma((SIGMA0 + a) / 2) / 2 + ell)


CZ_EVEN = 2 / SQ3 * (-mp.log(mp.pi) / 2 + mp.digamma(SIGMA0 / 2) / 2 + ELL0)
CZ_ODD = 2 / SQ3 * (-mp.log(mp.pi) / 2 + mp.digamma((SIGMA0 + 1) / 2) / 2 + ELL0)
CZ = mp.mpf("1.7199")                                     # rounded up value of CZ_ODD used in the Lemma


def C_q(logq):
    """C(q) = log(q)/sqrt(3) + 1.7199 >= C(f,a) for every f | q and both parities"""
    return mp.mpf(logq) / SQ3 + CZ


class Bound:
    """all T-dependent quantities of Lemma A (T an integer >= 2^16)"""

    def __init__(self, T):
        T = mp.mpf(T)
        L = mp.log(T)
        li = mp.li
        self.T, self.L = T, L
        h = mp.mpf(1) / 2
        # I(T) = int_2^T u^(-1/2) W(u) / log u du,   W(u) = 3u^2 - (6T-3)u + (3T^2-3T+1)
        self.I = (3 * (li(T ** (5 * h)) - li(mp.mpf(2) ** (5 * h)))
                  - (6 * T - 3) * (li(T ** (3 * h)) - li(mp.mpf(2) ** (3 * h)))
                  + (3 * T ** 2 - 3 * T + 1) * (li(T ** h) - li(mp.mpf(2) ** h)))
        # Z0(T) = int_17^(T-1) (u/log u - 1)(6(T-u)-3) du
        self.Z0 = ((6 * T - 3) * (li((T - 1) ** 2) - li(289)) - 6 * (li((T - 1) ** 3) - li(4913))
                   - 3 * (T - 17) * (T - 18))
        # I0(T) = int_2^T W(u)/(u log u) du (exact) and its bound 3 T^2 (log L - log log 2)
        self.I0 = (3 * (li(T ** 2) - li(4)) - (6 * T - 3) * (li(T) - li(2))
                   + (3 * T ** 2 - 3 * T + 1) * (mp.log(L) - mp.log(LOG2)))
        self.I0_bound = 3 * T ** 2 * (mp.log(L) - mp.log(LOG2))
        # P(T) >= Pi_2(T) = sum_{k>=2} pi(T^(1/k))/k
        self.P = (mp.mpf("1.25506") * mp.sqrt(T) + mp.mpf("3.76518") * T ** (mp.mpf(1) / 3) * mp.log(L)) / L
        # --- the Lemma: delta = (C*main + rest + 3 omega T^2) / (Z0 - 3 omega T^2)
        self.main = mp.mpf(3) / 4 * self.I + mp.mpf("36.05") * T ** 2
        self.rest = T ** 2 * (3 * self.P + 3 * mp.log(L) + mp.mpf("29.7"))
        # --- the unsimplified chain of the proof (used to check the simplifications)
        W = lambda u: 3 * (T - u) ** 2 - 3 * (T - u) + 1
        gT = 1 / L
        gpT = 3 / L - 1 / (T * L ** 2)
        g2 = W(2) / LOG2
        gp2 = (-6 * (T - 2) + 3) / LOG2 - W(2) / (2 * LOG2 ** 2)
        self.g2, self.gp2, self.gT, self.gpT = g2, gp2, gT, gpT
        s2 = mp.sqrt(2)
        self.chain_main = (2 * gpT * (T ** (3 * h) + 2 * T - 1) - gT * (3 * h * mp.sqrt(T) + 2)
                           + (-gp2) * (2 * s2 + 3) + g2 * (3 * h * s2 + 2) + mp.mpf(3) / 4 * self.I)
        self.chain_rest_noPP = (T + 2 * gpT * (T * L + (1 + ELL2) * (T - 1) + LOG2) - gT * (L + 2 + ELL2)
                                + (-gp2) * (3 * LOG2 + 1 + ELL2) + g2 * (LOG2 + 2 + ELL2)
                                + self.I0 + W(2) + 1)
        self.W4 = W(4)

    def delta(self, C, omega):
        """the bound of Lemma A for a zero-sum constant C and omega odd primes < T dividing q"""
        den = self.Z0 - 3 * omega * self.T ** 2
        if den <= 0:
            return mp.mpf(1)
        return min(mp.mpf(1), (C * self.main + self.rest + 3 * omega * self.T ** 2) / den)

    def delta_q(self, logq, omega=None):
        """delta(q,T) of the Lemma; omega defaults to the worst case floor(log q / log 3)"""
        if omega is None:
            omega = mp.floor(mp.mpf(logq) / mp.log(3))
        return self.delta(C_q(logq), omega)


# --------------------------------------------------------------------------------------------
# helpers: primes, characters
# --------------------------------------------------------------------------------------------
def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def unit_group(q):
    """generators g_i and orders n_i with (Z/q)^* = direct product of the cyclic groups <g_i>"""
    gens, orders = [], []
    for p, e in factorint(q).items():
        pe = p ** e
        m = q // pe

        def lift(g, pe=pe, m=m):                 # x = g mod p^e, x = 1 mod q/p^e
            if m == 1:
                return g % q
            t = ((g - 1) * pow(m, -1, pe)) % pe
            return (1 + m * t) % q
        if p == 2:
            if e == 1:
                continue
            if e == 2:
                gens.append(lift(3)); orders.append(2)
            else:
                gens.append(lift(pe - 1)); orders.append(2)
                gens.append(lift(5)); orders.append(2 ** (e - 2))
        else:
            gens.append(lift(int(primitive_root(pe)))); orders.append((p - 1) * p ** (e - 1))
    return gens, orders


def elements_tensor(q, gens, orders):
    """elem[x_1,...,x_k] = prod g_i^x_i mod q"""
    k = len(gens)
    elem = np.ones([1] * k, dtype=np.int64)
    for i, (g, n) in enumerate(zip(gens, orders)):
        pw = np.empty(n, dtype=np.int64)
        x = 1
        for j in range(n):
            pw[j] = x
            x = x * g % q
        shape = [1] * k
        shape[i] = n
        elem = (elem * pw.reshape(shape)) % q
    return elem


def expected_primitive_count(q):
    r = 1
    for p, e in factorint(q).items():
        if p == 2:
            r *= {1: 0, 2: 1}.get(e, 2 ** (e - 2))
        else:
            r *= (p - 2) if e == 1 else p ** (e - 2) * (p - 1) ** 2
    return r


class CharData:
    """All Dirichlet characters modulo q through the FFT on (Z/q)^*.
    The character with index j = (j_1..j_k) is chi_j(prod g_i^x_i) = exp(-2 pi i sum j_i x_i / n_i);
    for a function A on the units, fftn(A[elem])[j] = sum_r A(r) chi_j(r)."""

    def __init__(self, q):
        self.q = q
        self.gens, self.orders = unit_group(q)
        self.elem = elements_tensor(q, self.gens, self.orders)
        phi = self.elem.size
        assert len(np.unique(self.elem)) == phi and math.gcd(int(self.elem.flat[phi // 2]), q) == 1
        # conductor: smallest d | q such that chi is trivial on {r = 1 mod d}
        cond = np.full(self.elem.shape, q, dtype=np.int64)
        done = np.zeros(self.elem.shape, dtype=bool)
        for d in sorted(divisors(q)):
            if d == q:
                break
            mask = (self.elem % d) == (1 % d)
            F = np.fft.fftn(mask.astype(np.float64))
            triv = np.abs(F - mask.sum()) < 0.5
            cond[triv & ~done] = d
            done |= triv
        self.cond = cond
        par = np.fft.fftn((self.elem == q - 1).astype(np.float64)).real      # chi(-1)
        self.a = np.where(par > 0, 0, 1)
        self.omega = sum(1 for p in factorint(q) if p != 2)
        assert int((cond == q).sum()) == expected_primitive_count(q), "conductor computation"
        assert int((cond == 1).sum()) == 1

    def values(self, j):
        """the vector (chi_j(r))_{r mod q} for a multi-index j"""
        k = len(self.orders)
        phase = np.zeros(self.elem.shape)
        for i, n in enumerate(self.orders):
            shape = [1] * k
            shape[i] = n
            phase = phase + (j[i] * np.arange(n) / n).reshape(shape)
        v = np.zeros(self.q, dtype=np.complex128)
        v[self.elem] = np.exp(-2j * np.pi * phase)
        return v


# Hurwitz zeta by Euler-Maclaurin, vectorised over the second argument (double precision)
_B2K = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510, 43867 / 798, -174611 / 330]


def hurwitz(s, a, N=40, M=10):
    a = np.asarray(a, dtype=np.float64)
    n = np.arange(N, dtype=np.float64)
    S = ((n[None, :] + a[:, None]) ** (-s)).sum(axis=1)
    x = N + a
    S = S + x ** (1 - s) / (s - 1) + 0.5 * x ** (-s)
    coef, fact, xp = s, 2.0, x ** (-s - 1)
    for k in range(1, M + 1):
        S = S + _B2K[k - 1] / fact * coef * xp
        coef = coef * (s + 2 * k - 1) * (s + 2 * k)
        fact = fact * (2 * k + 1) * (2 * k + 2)
        xp = xp / (x * x)
    return S


def logder_at_sigma0(cd):
    """L'/L(sigma_0, chi_j) for all characters modulo q at once (tensor indexed like cd.elem)"""
    q = cd.q
    s0 = float(SIGMA0)
    aa = (cd.elem.ravel() / q).astype(np.float64)
    z = hurwitz(s0, aa)                                       # real, since s0 is real
    h = 1e-30
    dz = hurwitz(s0 + 1j * h, aa).imag / h                    # complex-step derivative in s
    Lv = np.fft.fftn(np.reshape(z, cd.elem.shape))
    Ld = np.fft.fftn(np.reshape(dz - math.log(q) * z, cd.elem.shape))
    return Ld / Lv                                            # the factor q^(-s) cancels


# --------------------------------------------------------------------------------------------
def section0():
    print("[0] constants")
    print("    sigma_0 = (1+sqrt3)/2         =", mp.nstr(SIGMA0, 20))
    print("    ell_0 = -zeta'/zeta(sigma_0)  =", mp.nstr(ELL0, 20))
    print("    ell   = -zeta'/zeta(2)        =", mp.nstr(ELL2, 20))
    print("    1/sqrt3                       =", mp.nstr(1 / SQ3, 20))
    print("    c_Z(even) =", mp.nstr(CZ_EVEN, 12), "  c_Z(odd) =", mp.nstr(CZ_ODD, 12), "  (Lemma uses 1.7199)")
    check(CZ_ODD <= CZ and CZ_EVEN <= CZ, "c_Z rounding")
    # constants of the simplification of the boundary terms at u = 2
    c1 = 3 * ((2 * mp.sqrt(2) + 3) / (2 * LOG2 ** 2) + (mp.mpf(3) / 2 * mp.sqrt(2) + 2) / LOG2)
    c0 = 3 * ((3 * LOG2 + 1 + ELL2) / (2 * LOG2 ** 2) + (LOG2 + 2 + ELL2) / LOG2)
    print("    boundary constants at u=2: coefficient of C*T^2 =", mp.nstr(c1, 10), " constant*T^2 =", mp.nstr(c0, 10))
    check(c1 < mp.mpf("36.04") and c0 < mp.mpf("25.52"), "boundary constants")
    print("    -3 log log 2 =", mp.nstr(-3 * mp.log(LOG2), 10))


def section1(quick):
    print("[1] closed forms against quadrature (T = 2^20) and Riemann-sum brackets (T = 2^64)")
    T = mp.mpf(2) ** 20
    B = Bound(T)
    W = lambda u: 3 * (T - u) ** 2 - 3 * (T - u) + 1
    pts = [mp.mpf(2) ** k for k in range(1, 21)]
    old = mp.mp.dps
    mp.mp.dps = 25
    Iq = mp.quad(lambda u: W(u) / (mp.sqrt(u) * mp.log(u)), pts)
    Z0q = mp.quad(lambda u: (u / mp.log(u) - 1) * (6 * (T - u) - 3), [17] + pts[5:-1] + [T - 1])
    I0q = mp.quad(lambda u: W(u) / (u * mp.log(u)), pts)
    mp.mp.dps = old
    for name, cf, qd in (("I(T)", B.I, Iq), ("Z0(T)", B.Z0, Z0q), ("I0(T)", B.I0, I0q)):
        rel = abs(cf / qd - 1)
        print(f"    T=2^20  {name:6s} closed form {mp.nstr(cf, 15)}   quadrature {mp.nstr(qd, 15)}   rel.diff {mp.nstr(rel, 3)}")
        check(rel < mp.mpf(10) ** (-10), f"closed form {name} at T=2^20")
    # T = 2^64 : brackets from monotone factors (float64, geometric mesh); independent of mpmath.li
    T64 = 2.0 ** 64
    B64 = Bound(mp.mpf(2) ** 64)
    n = 2000001
    u = np.exp(np.linspace(math.log(2.0), math.log(T64), n))
    u[0], u[-1] = 2.0, T64
    du = np.diff(u)
    F = (3 * (T64 - u) ** 2 - 3 * (T64 - u) + 1) / (np.sqrt(u) * np.log(u))    # decreasing on [2, T-1], <= 1 on [T-1, T]
    I_up = float(np.sum(F[:-1] * du)) * (1 + 1e-12)          # left endpoints: upper sum
    I_lo = float(np.sum(F[1:-1] * du[:-1])) * (1 - 1e-12)    # right endpoints, last cell dropped: lower sum
    Icf = float(B64.I)
    print(f"    T=2^64  I(T):  {I_lo:.9e} <= {Icf:.9e} <= {I_up:.9e}   (Riemann brackets, {n} points)")
    check(I_lo <= Icf <= I_up, "I(T) bracket at T=2^64")
    u = np.exp(np.linspace(math.log(17.0), math.log(T64), n))
    u[0], u[-1] = 17.0, T64
    du = np.diff(u)
    inc = u / np.log(u) - 1.0                # increasing for u >= e
    dec = 6 * (T64 - u) - 3                  # decreasing (the last value, at u = T, is -3)
    Z_lo = float(np.sum(inc[:-1] * dec[1:] * du)) * (1 - 1e-12)
    Z_up = float(np.sum(inc[1:] * dec[:-1] * du)) * (1 + 1e-12)
    Zcf = float(B64.Z0)
    print(f"    T=2^64  Z0(T): {Z_lo:.9e} <= {Zcf:.9e} <= {Z_up:.9e}")
    check(Z_lo <= Zcf <= Z_up, "Z0(T) bracket at T=2^64")
    print("    T=2^64  I(T)*L/T^(5/2) =", mp.nstr(B64.I * B64.L / B64.T ** mp.mpf(2.5), 12),
          "   Z0(T)*L/T^3 =", mp.nstr(B64.Z0 * B64.L / B64.T ** 3, 12))
    return B64, I_up, Z_lo


A_COR = mp.mpf("1.465")       # constants of the Corollary for T = 2^64
C_COR = mp.mpf("8.1")


def section2(B64, I_up, Z_lo):
    print("[2] the bound for T = 2^64")
    T, L = B64.T, B64.L
    r32 = mp.mpf(2) ** 32
    LOGQ_MAX = mp.mpf("2.94e9")            # beyond this (1.465 log q + 8.1)/2^32 > 1 >= b(chi)
    check((A_COR * mp.mpf("2.932e9") + C_COR) / r32 > 1, "Corollary trivial beyond log q = 2.932e9")
    print("    delta(q,2^64) <= (a*log q + c)/2^32 / (1 - 3*omega*T^2/Z0),  omega <= log q/log 3")
    for label, Ival, Zval in (("mpmath li      ", B64.I, B64.Z0), ("Riemann bracket", mp.mpf(I_up), mp.mpf(Z_lo))):
        main = mp.mpf(3) / 4 * Ival + mp.mpf("36.05") * T ** 2
        a_x = ((1 / SQ3) * main + 3 * T ** 2 / mp.log(3)) * r32 / Zval
        c_x = (CZ * main + B64.rest) * r32 / Zval
        shrink = 1 - 3 * (LOGQ_MAX / mp.log(3)) * T ** 2 / Zval
        print(f"      [{label}]  a = {mp.nstr(a_x, 12)}   c = {mp.nstr(c_x, 12)}   1 - shrink = {mp.nstr(1 - shrink, 4)}"
              f"   a/shrink = {mp.nstr(a_x / shrink, 12)}   c/shrink = {mp.nstr(c_x / shrink, 12)}")
        check(a_x / shrink <= A_COR and c_x / shrink <= C_COR, f"Corollary constants ({label.strip()})")
    print("      of which: (3/4) I / (sqrt3 Z0) * 2^32 =", mp.nstr(mp.mpf(3) / 4 * B64.I / SQ3 / B64.Z0 * r32, 12),
          ";  prime-power part of c =", mp.nstr(3 * B64.P * T ** 2 * r32 / B64.Z0, 8),
          ";  c_Z part of c =", mp.nstr(CZ * B64.main * r32 / B64.Z0, 8))
    print(f"    Corollary: b(chi) <= ({A_COR} log q + {C_COR})/2^32 for T = 2^64 and every q >= 3   [checked above]")
    print()
    print("    log2(q)      log q            delta(q,2^64) [omega=floor(log q/log 3)]   (1.465 log q + 8.1)/2^32")
    for lg2 in (1024, 4096, 16384, 65536, 131072, 2 ** 20, 2 ** 24):
        logq = lg2 * LOG2
        d = B64.delta_q(logq)
        simple = (A_COR * logq + C_COR) / r32
        print(f"    {lg2:<10d}  {mp.nstr(logq, 12):<15s}  {mp.nstr(d, 10):<42s} {mp.nstr(simple, 10)}")
        check(d <= simple, f"table row {lg2}")
    # spot checks of the Corollary on the whole range
    rng = np.random.default_rng(1)
    for x in list(rng.uniform(math.log(3), 30, 20)) + list(np.exp(rng.uniform(math.log(30), math.log(2.9e9), 300))):
        check(B64.delta_q(x) <= (A_COR * x + C_COR) / r32, f"Corollary at log q={x}")
    # thresholds (omega treated as the real number log q / log 3: slightly conservative)
    for target in (mp.mpf("4e-4"), mp.mpf("5e-3")):
        lo, hi = mp.mpf(1), mp.mpf(10) ** 12
        for _ in range(200):
            mid = (lo + hi) / 2
            if B64.delta(C_q(mid), mid / mp.log(3)) < target:
                lo = mid
            else:
                hi = mid
        print(f"    delta(q,2^64) < {mp.nstr(target, 3)}  as long as  log q <= {mp.nstr(lo, 12)}"
              f"   (log2 q <= {mp.nstr(lo / LOG2, 12)});  from the Corollary: log q <= "
              f"{mp.nstr((target * r32 - C_COR) / A_COR, 12)}   (log2 q <= {mp.nstr((target * r32 - C_COR) / A_COR / LOG2, 12)})")
    dom = 131072 * LOG2
    print("    on the domain log q < 131072 log 2 =", mp.nstr(dom, 10), ":  delta <=", mp.nstr(B64.delta_q(dom), 8),
          ";  Corollary:", mp.nstr((A_COR * dom + C_COR) / r32, 8))
    check(B64.delta_q(dom) < mp.mpf("4e-4"), "target 4e-4 on the domain")


def section3(tbits_list, primes_cache):
    print("[3] elementary inequalities used in the proof")
    for tb in sorted(set([16] + tbits_list)):
        T = 1 << tb
        B = Bound(T)
        pr = primes_cache(T)
        # Pi_2(T) exactly
        Pi2 = 0.0
        k = 2
        while 2 ** k <= T:
            # largest integer r with r^k <= T
            r = int(round(T ** (1.0 / k)))
            while r ** k > T:
                r -= 1
            while (r + 1) ** k <= T:
                r += 1
            Pi2 += float(np.searchsorted(pr, r, side="right")) / k
            k += 1
        odd = pr[(pr > 2) & (pr < T)]
        w = 3.0 * (T - odd) ** 2 - 3.0 * (T - odd) + 1.0
        Z = float(w.sum())
        print(f"    T=2^{tb}: Pi_2(T) = {Pi2:.3f} <= P(T) = {float(B.P):.3f};   Z = {Z:.6e} >= Z0(T) = {float(B.Z0):.6e}"
              f"  (Z0/Z = {float(B.Z0) / Z:.4f});   I*L/T^2.5 = {float(B.I * B.L / B.T ** mp.mpf(2.5)):.4f}")
        check(Pi2 <= float(B.P), f"P(T) >= Pi_2(T) at 2^{tb}")
        check(Z >= float(B.Z0), f"Z >= Z0 at 2^{tb}")
    for tb in sorted(set([16, 64] + tbits_list)):
        B = Bound(mp.mpf(2) ** tb)
        T = B.T
        rest_chain = B.chain_rest_noPP + B.W4 * B.P
        print(f"    T=2^{tb}: chain_main/T^2 - (3/4)I/T^2 = {mp.nstr((B.chain_main - mp.mpf(3) / 4 * B.I) / T ** 2, 8)} <= 36.05;"
              f"   (chain_rest - 3 P T^2)/T^2 - 3 log L = {mp.nstr((rest_chain - 3 * B.P * T ** 2) / T ** 2 - 3 * mp.log(B.L), 8)} <= 29.7")
        check(B.chain_main <= B.main, f"main simplification at 2^{tb}")
        check(rest_chain <= B.rest, f"rest simplification at 2^{tb}")
        check(-B.gp2 < 3 * T ** 2 / (2 * LOG2 ** 2) and B.g2 < 3 * T ** 2 / LOG2 and B.gpT < 3 / B.L and B.gpT > 0,
              f"g(2), g'(2), g'(T) at 2^{tb}")
        check(B.I0 <= B.I0_bound, f"I0 bound at 2^{tb}")


def section4():
    print("[4] calculus chain: int_2^T Phi(u) g''(u) du (quadrature) against [Phi g' - Phi' g]_2^T + int Phi'' g")
    T = mp.mpf(2) ** 20
    B = Bound(T)
    old = mp.mp.dps
    mp.mp.dps = 25
    W = lambda u: 3 * (T - u) ** 2 - 3 * (T - u) + 1
    Wp = lambda u: -6 * (T - u) + 3
    g = lambda u: W(u) / mp.log(u)
    gp = lambda u: Wp(u) / mp.log(u) - W(u) / (u * mp.log(u) ** 2)
    gpp = lambda u: (6 / mp.log(u) - 2 * Wp(u) / (u * mp.log(u) ** 2)
                     + W(u) * (mp.log(u) + 2) / (u ** 2 * mp.log(u) ** 3))
    u0 = mp.mpf(1000)
    check(abs(mp.diff(g, u0, 2) / gpp(u0) - 1) < mp.mpf(10) ** (-10), "formula for g''")
    check(abs(mp.diff(g, u0, 1) / gp(u0) - 1) < mp.mpf(10) ** (-12), "formula for g'")
    # convexity of g on a grid (g'' > 0 is proved in the note)
    check(all(gpp(x) > 0 for x in [2, 3, 10, 1000, T / 2, T - 3, T - 1, T - mp.mpf(1) / 2, T - mp.mpf(1) / 4, T]), "g'' > 0")
    for C in (mp.mpf(1) / 4, mp.mpf(5)):
        Phi = lambda u: C * (u ** mp.mpf(1.5) + 2 * u - 1) + u * mp.log(u) + (1 + ELL2) * (u - 1) + LOG2
        Phip = lambda u: C * (mp.mpf(1.5) * mp.sqrt(u) + 2) + mp.log(u) + 2 + ELL2
        pts = [mp.mpf(2) ** k for k in range(1, 21)]
        lhs = mp.quad(lambda u: Phi(u) * gpp(u), pts)
        rhs = (Phi(T) * gp(T) - Phip(T) * g(T) - Phi(2) * gp(2) + Phip(2) * g(2)
               + mp.mpf(3) / 4 * C * B.I + B.I0)
        # the chain bound of the proof for |N_Lambda| is  T + g'(T) Phi(T) + (that integral)
        chain = C * B.chain_main + (B.chain_rest_noPP - W(2) - 1)
        tot = T + gp(T) * Phi(T) + lhs
        print(f"    C={mp.nstr(C, 4)}: quadrature {mp.nstr(lhs, 15)}   closed form {mp.nstr(rhs, 15)}   rel.diff {mp.nstr(abs(lhs / rhs - 1), 3)};"
              f"   T + g'(T)Phi(T) + integral = {mp.nstr(tot, 12)} vs chain {mp.nstr(chain, 12)}")
        check(abs(lhs / rhs - 1) < mp.mpf(10) ** (-10), "int Phi g'' closed form")
        check(abs(tot / chain - 1) < mp.mpf(10) ** (-10), "chain bookkeeping")
    mp.mp.dps = old


# --------------------------------------------------------------------------------------------
# [5] zeros and the explicit formula
# --------------------------------------------------------------------------------------------
def Lval(s, chi):
    q = len(chi)
    r = np.arange(1, q + 1)
    c = np.array([chi[x % q] for x in r], dtype=np.complex128)
    return q ** (-s) * np.sum(c * hurwitz(s, r / q, N=120, M=10))


def mpL(s, chi, d=0):
    """L^(d)(s, chi) with mpmath.  NB: mpmath.dirichlet silently ignores derivative=2 (it returns L itself),
    so second derivatives are obtained by differentiating L' numerically."""
    c = [mp.mpc(x) for x in chi]
    if d <= 1:
        return mp.dirichlet(s, c, d)
    return mp.diff(lambda z: mp.dirichlet(z, c, 1), s)


def find_zeros(chi, f, a, H, h=0.02, real=False):
    """ordinates gamma, |gamma| <= H, of the zeros 1/2 + i gamma of L(s, chi) found as sign changes of the
    real function Z(t) = e^{-i phi} e^{i theta(t)} L(1/2 + it, chi)"""
    ts = np.arange(0.0 if real else -H, H + h / 2, h) + 0.003771

    def Zraw(t):
        th = float(mp.im(mp.loggamma(mp.mpc((0.5 + a) / 2, t / 2)))) + 0.5 * t * math.log(f / math.pi)
        return cmath.exp(1j * th) * Lval(0.5 + 1j * t, chi)
    v = np.array([Zraw(t) for t in ts])
    ph = cmath.phase(v[np.argmax(np.abs(v))])
    Zc = v * cmath.exp(-1j * ph)
    imax = float(np.max(np.abs(Zc.imag)))
    Zr = Zc.real
    Zf = lambda t: (Zraw(t) * cmath.exp(-1j * ph)).real
    zs = []
    for i in range(len(ts) - 1):
        if Zr[i] * Zr[i + 1] < 0:
            lo, hi, flo = ts[i], ts[i + 1], Zr[i]
            for _ in range(46):
                mid = 0.5 * (lo + hi)
                fm = Zf(mid)
                if flo * fm < 0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            zs.append(0.5 * (lo + hi))
    zs = np.array([z for z in zs if abs(z) <= H])
    if real:
        zs = np.concatenate([-zs[::-1], zs])
    return zs, imax


def lambda_table(U, pr):
    lam = np.zeros(U + 1)
    p = pr[pr <= U]
    lam[p] = np.log(p)
    k = 2
    while 2 ** k <= U:
        pk = p[p.astype(np.float64) ** k <= U + 0.5]
        pk = pk[pk ** k <= U]
        lam[pk ** k] = np.log(pk)
        k += 1
    return lam


def psi1_ratio(lam, chim, Cvals):
    """for each C in Cvals: max over n of max(|psi_1(n)|, |psi_1(n+1)|)/Phi_C(n), 2 <= n < U.
    Since psi_1 is piecewise linear and Phi_C increasing, this is an upper bound for sup_{2<=u<=U} |psi_1(u)|/Phi_C(u).
    Returns a list of (ratio, n)."""
    U = len(lam) - 1
    psi = np.cumsum(lam * chim)                              # psi(n), n = 0..U
    psi1 = np.concatenate([[0.0], np.cumsum(psi)[:-1]])      # psi_1(n) = sum_{k<n} psi(k)
    n = np.arange(2, U, dtype=np.float64)
    a1 = np.abs(psi1)
    num = np.maximum(a1[2:U], a1[3:U + 1])
    base = n * np.log(n) + (1 + float(ELL2)) * (n - 1) + math.log(2)
    zpart = n ** 1.5 + 2 * n - 1
    out = []
    for Cval in Cvals:
        r = num / (Cval * zpart + base)
        i = int(np.argmax(r))
        out.append((float(r[i]), int(n[i])))
    return out


def section5(primes_cache, H=60.0):
    print(f"[5] explicit formula for psi_1(u,chi) against zeros (|gamma| <= {H:g}) of six primitive L-functions")
    w3 = cmath.exp(2j * math.pi / 3)
    tests = [
        ("chi_{-3}  (f=3, odd, real)", [0, 1, -1], 1, True),
        ("chi_{-4}  (f=4, odd, real)", [0, 1, 0, -1], 1, True),
        ("chi_5     (f=5, even, real)", [0, 1, -1, -1, 1], 0, True),
        ("chi mod 5 with chi(2)=i (odd, complex)", [0, 1, 1j, -1j, -1], 1, False),
        ("cubic chi mod 7 (even, complex)", [0, 1, w3 ** 2, w3, w3, w3 ** 2, 1], 0, False),
        ("chi_8     (f=8, even, real)", [0, 1, 0, -1, 0, -1, 0, 1], 0, True),
    ]
    U = 1 << 20
    lam = lambda_table(U, primes_cache(U))
    out = []
    s0 = float(SIGMA0)
    A = math.sqrt(3) / 2
    old = mp.mp.dps
    mp.mp.dps = 20
    for name, chi, a, real in tests:
        f = len(chi)
        t0 = time.time()
        g, imax = find_zeros(chi, f, a, H, real=real)
        rho = 0.5 + 1j * g
        Nmain = (H / math.pi) * math.log(f * H / (2 * math.pi * math.e))
        tail2 = (math.log(f * H / (2 * math.pi)) + 1) / (math.pi * H)        # ~ sum_{|gamma|>H} gamma^-2
        tail3 = (math.log(f * H / (2 * math.pi)) + 0.5) / (2 * math.pi * H * H)   # ~ sum_{|gamma|>H} |gamma|^-3
        ell2 = complex(mpL(2, chi, 1) / mpL(2, chi))
        ell0 = complex(mpL(s0, chi, 1) / mpL(s0, chi))
        S1 = np.sum(1 / (rho * (2 - rho)))
        S2 = np.sum(1 / ((1 + rho) * (2 - rho)))
        S12 = np.sum(1 / (rho * (rho + 1)))
        K = float(np.sum(A / (A * A + g * g)))
        rhsK = 0.5 * math.log(f / math.pi) + 0.5 * float(mp.digamma((s0 + a) / 2)) + ell0.real
        Cabs = float(np.sum(1 / np.abs(rho * (rho + 1))))
        # rigorous (under GRH) upper bound for C_true: zeros not in the list are counted with the larger kernel
        Csharp = Cabs - float(np.sum(1 / (0.75 + g * g))) + 2 / math.sqrt(3) * rhsK
        Cb = float(C_fa(math.log(f), a))
        print(f"  --- {name}: {len(g)} zeros (main term of N: {Nmain:.1f}), lowest |gamma| = {np.min(np.abs(g)):.6f},"
              f" max|Im Z| = {imax:.1e}  [{time.time() - t0:.1f}s]")
        print(f"      zero-sum identity (4.9) at sigma_0: sum_{{|gamma|<=H}} = {K:.5f}, + tail estimate {A * tail2:.5f} = {K + A * tail2:.5f};"
              f"  right-hand side = {rhsK:.5f}")
        check(abs(K + A * tail2 - rhsK) < 0.25 * A * tail2 + 2e-4, f"zero-sum identity for {name}")
        print(f"      sum 1/|rho(rho+1)|: partial {Cabs:.5f}, rigorous upper bound C_sharp = {Csharp:.5f},"
              f"  (2/sqrt3)*rhs = {2 / math.sqrt(3) * rhsK:.5f},  C(f,a) = {Cb:.5f}")
        check(Cabs <= Csharp <= 2 / math.sqrt(3) * rhsK + 1e-12 <= Cb + 1e-9, f"ordering of zero-sum bounds for {name}")
        if a == 1:
            lam0 = complex(mpL(0, chi, 1) / mpL(0, chi))               # L'/L(0, chi)
            b1 = complex(mpL(-1, chi, 2) / (2 * mpL(-1, chi, 1)))      # constant term of L'/L at s = -1
            e_a = abs(lam0 - (ell2 + 1 - 2 * (S1 + tail2)))
            e_b = abs(b1 - (ell2 + 1 - math.log(2) - 3 * (S2 + tail2)))
            print(f"      L'/L(0,chi) = {lam0:.6f}   vs  l2 + 1 - 2 S1 = {ell2 + 1 - 2 * (S1 + tail2):.6f}   (S1 tail-corrected)")
            print(f"      b_1(chi)    = {b1:.6f}   vs  l2 + 1 - log2 - 3 S2 = {ell2 + 1 - math.log(2) - 3 * (S2 + tail2):.6f}")
            Sinf = b1 - lam0 + math.log(2)
        else:
            b0 = complex(mpL(0, chi, 2) / (2 * mpL(0, chi, 1)))        # constant term of L'/L at s = 0
            lam1 = complex(mpL(-1, chi, 1) / mpL(-1, chi))             # L'/L(-1, chi)
            e_a = abs(b0 - (ell2 - 2 * (S1 + tail2)))
            e_b = abs(lam1 - (ell2 - (1 - math.log(2)) - 3 * (S2 + tail2)))
            print(f"      b(chi)      = {b0:.6f}   vs  l2 - 2 S1 = {ell2 - 2 * (S1 + tail2):.6f}   (S1 tail-corrected)")
            print(f"      L'/L(-1,chi)= {lam1:.6f}   vs  l2 - (1-log2) - 3 S2 = {ell2 - (1 - math.log(2)) - 3 * (S2 + tail2):.6f}")
            Sinf = lam1 - b0 + 1 - math.log(2)
        check(e_a < 0.5 * tail2 and e_b < 0.75 * tail2, f"partial-fraction constants for {name}")
        e_c = abs(Sinf - (S12 - tail2))
        print(f"      sum 1/(rho(rho+1)): partial {S12:.6f} + tail estimate {-tail2:.5f}  vs  closed form from L-values {Sinf:.6f}")
        check(e_c < 0.25 * tail2, f"sum 1/(rho(rho+1)) of Lemma 5 for {name}")
        chim_small = np.array([chi[m % f] for m in range(64)], dtype=np.complex128)

        def psi1(u):
            m = np.arange(1, int(math.floor(u)) + 1)
            return np.sum(lam[m] * chim_small[m] * (u - m))

        def psi2(u):
            m = np.arange(1, int(math.floor(u)) + 1)
            return np.sum(lam[m] * chim_small[m] * (u - m) ** 2) / 2
        ks = np.arange(1, 4000, dtype=np.float64)
        worst1 = worst2 = 0.0
        rows = []
        for u in (2.5, 3.7, 5.2, 7.9, 10.4, 20.3, 50.1):
            z1 = -np.sum((u ** (rho + 1) - 1) / (rho * (rho + 1)))
            z2 = -np.sum((u ** (rho + 2) - 1) / (rho * (rho + 1) * (rho + 2))) + (u - 1) * Sinf
            if a == 1:
                r1 = np.sum(u ** (-2 * ks) / (2 * ks * (2 * ks + 1)))
                e1 = z1 - lam0 * (u - 1) + math.log(u) + (1 - math.log(2)) - r1
                ir1 = np.sum((1 - u ** (1 - 2 * ks)) / (2 * ks * (2 * ks + 1) * (2 * ks - 1)))
                e2 = z2 - lam0 * (u - 1) ** 2 / 2 + (u * math.log(u) - u + 1) + (1 - math.log(2)) * (u - 1) - ir1
            else:
                r0 = np.sum(u ** (1 - 2 * ks) / (2 * ks * (2 * ks - 1)))
                e1 = z1 - u * math.log(u) + (1 - b0) * (u - 1) + math.log(2) - r0
                kk = ks[1:]
                ir0 = math.log(u) / 2 + np.sum((1 - u ** (2 - 2 * kk)) / (2 * kk * (2 * kk - 1) * (2 * kk - 2)))
                e2 = (z2 - (u * u * math.log(u) / 2 - u * u / 4 + 0.25) + (1 - b0) * (u - 1) ** 2 / 2
                      + math.log(2) * (u - 1) - ir0)
            d1, d2 = abs(psi1(u) - e1), abs(psi2(u) - e2)
            t1, t2 = (u ** 1.5 + 1) * tail2, (u ** 2.5 + 1) * tail3
            worst1, worst2 = max(worst1, d1 / t1), max(worst2, d2 / t2)
            rows.append(f"u={u:g}: {d1:.1e}/{d2:.1e}")
        print("      |direct - formula| for psi_1 / psi_2 (truncated zero sums):  " + ";  ".join(rows))
        print(f"      largest |diff|/(tail bound): psi_1 {worst1:.3f}, psi_2 {worst2:.3f}  (must be < 1)")
        check(worst1 < 1 and worst2 < 1, f"explicit formula for {name}")
        # pointwise bound with the sharp zero-sum constant
        chim = np.array([chi[m % f] for m in range(f)], dtype=np.complex128)[np.arange(U + 1) % f]
        (r_sharp, n_sharp), (r_lem, n_lem) = psi1_ratio(lam, chim, [Csharp, Cb])
        print(f"      sup_(2<=u<=2^20) |psi_1(u,chi)|/Phi(u):  with C_sharp: {r_sharp:.4f} (near u={n_sharp});"
              f"  with C(f,a): {r_lem:.4f} (near u={n_lem})")
        check(r_sharp <= 1 and r_lem <= 1, f"|psi_1| <= Phi for {name}")
        out.append((name, r_sharp))
    mp.mp.dps = old
    return out


def section6(primes_cache, quick):
    U = 1 << (16 if quick else 18)
    print(f"[6] |psi_1(u,chi)| <= Phi(u) for 2 <= u <= {U}, all primitive characters of the listed conductors")
    lam = lambda_table(U, primes_cache(U))
    mods = [3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16, 17, 19, 20, 21, 23, 24, 25, 27, 28, 29, 31, 32, 35, 37, 41, 43, 47,
            53, 59, 61, 64, 67, 71, 73, 79, 83, 89, 97, 101, 105, 120, 127, 163, 211, 251]
    if quick:
        mods = mods[:20]
    worst = {"lemma": (0, None), "exact": (0, None)}
    nchar = 0
    idx = np.arange(U + 1)
    for q in mods:
        cd = CharData(q)
        ld = logder_at_sigma0(cd)
        prim = np.argwhere(cd.cond == q)
        for j in prim:
            j = tuple(int(x) for x in j)
            a = int(cd.a[j])
            chim = cd.values(j)[idx % q]
            C1 = float(C_fa(math.log(q), a))
            C2 = float(C_fa(math.log(q), a, ell=float(ld[j].real)))
            (r1, n1), (r2, n2) = psi1_ratio(lam, chim, [C1, C2])
            nchar += 1
            if r1 > worst["lemma"][0]:
                worst["lemma"] = (r1, (q, a, n1))
            if r2 > worst["exact"][0]:
                worst["exact"] = (r2, (q, a, n2))
    print(f"    {nchar} primitive characters, conductors {mods[0]}..{mods[-1]}")
    print(f"    largest ratio with C(f,a):                         {worst['lemma'][0]:.4f}  at (f, parity, u) = {worst['lemma'][1]}")
    print(f"    largest ratio with C from exact Re L'/L(sigma_0):  {worst['exact'][0]:.4f}  at (f, parity, u) = {worst['exact'][1]}")
    check(worst["lemma"][0] <= 1 and worst["exact"][0] <= 1, "|psi_1| <= Phi in section 6")


# --------------------------------------------------------------------------------------------
# [7] the sanity experiment
# --------------------------------------------------------------------------------------------
def moduli_list(quick):
    if quick:
        return list(range(3, 121)) + [1001, 1155, 2310, 2999, 4096]
    mods = list(range(3, 601))
    mods += [int(nextprime(x)) for x in (600, 700, 800, 900, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 5000,
                                         6000, 7000, 8000, 9000, 10000, 15000, 20000, 30000)]
    mods += [625, 729, 1024, 1331, 2048, 2187, 2197, 2401, 3125, 4096, 4913, 6561, 6859, 8192]
    mods += [630, 660, 840, 1001, 1155, 1365, 2145, 2310, 3003, 3465, 4095, 4620, 5005, 5460, 6006, 6930,
             15015, 30030, 45045, 51051]
    mods += [900, 1125, 1575, 2025, 3375, 3969, 5625, 1002, 2002, 4002, 6002]
    return sorted(set(mods))


def selftest_characters():
    """the FFT character sums against a direct evaluation, multiplicativity, conductor counts"""
    rng = np.random.default_rng(7)
    for q in (7, 15, 16, 45, 105, 240, 1001):
        cd = CharData(q)
        A = rng.standard_normal(q)
        S = np.fft.fftn(A[cd.elem])
        for _ in range(4):
            j = tuple(int(rng.integers(0, n)) for n in cd.orders)
            v = cd.values(j)
            direct = sum(A[r] * v[r] for r in range(q) if math.gcd(r, q) == 1)
            assert abs(direct - S[j]) < 1e-9 * (1 + abs(direct)), "fft character sum"
            units = [r for r in range(q) if math.gcd(r, q) == 1]
            for _ in range(20):
                r1, r2 = (units[int(rng.integers(0, len(units)))] for _ in range(2))
                assert abs(v[r1] * v[r2] - v[r1 * r2 % q]) < 1e-9, "multiplicativity"
            f = int(cd.cond[j])                 # chi_j must be periodic modulo its conductor on the units
            for r in units[:50]:
                r2 = (r + f * int(rng.integers(0, q))) % q
                if math.gcd(r2, q) == 1:
                    assert abs(v[r] - v[r2]) < 1e-9, "conductor"
            assert abs(v[q - 1] - (1 if cd.a[j] == 0 else -1)) < 1e-9, "parity"
    # L'/L(sigma_0, chi) from the vectorised Hurwitz zeta against mpmath
    cd = CharData(7)
    ld = logder_at_sigma0(cd)
    j = (2,)
    v = cd.values(j)
    ref = mp.dirichlet(SIGMA0, [mp.mpc(x) for x in v], 1) / mp.dirichlet(SIGMA0, [mp.mpc(x) for x in v])
    assert abs(complex(ref) - ld[j]) < 1e-9, "L'/L(sigma_0)"


def prime_power_sum(T, pr):
    """R_pp(T) = sum_{k>=2} sum_{p^k<=T} W(p^k)/k, exactly (as a float)"""
    tot = 0.0
    k = 2
    while 2 ** k <= T:
        pk = pr[pr.astype(np.float64) ** k <= T + 0.5]
        pk = pk[pk ** k <= T] ** k
        tot += float(np.sum(3.0 * (T - pk) ** 2 - 3.0 * (T - pk) + 1.0)) / k
        k += 1
    return tot


def section7(tbits_list, primes_cache, quick):
    print("[7] SANITY EXPERIMENT: true b(chi) against the Lemma evaluated at (q', T')")
    selftest_characters()
    print("    self-test of the character machinery (FFT sums, multiplicativity, conductors, parities, L'/L): ok")
    mods = moduli_list(quick)
    print(f"    {len(mods)} moduli between {mods[0]} and {mods[-1]}" + ("" if quick else
          ": every q' in [3,600], and selected primes, prime powers and composites with many prime factors"))
    print("    bounds compared with the true value:")
    print("      level 0: delta(q',T') of Lemma A (the statement to be tested)")
    print("      level 1: the same with C(f,a) for the conductor f and the parity a of chi")
    print("      level 2: primitive chi only, C from the exact value of Re L'/L(sigma_0,chi)   (formula (4.6))")
    print("      level 3: diagnostic; level 2 (level 1 if chi is imprimitive) and every auxiliary estimate replaced by the")
    print("               exact quantity: true denominator, exact prime-power sum, exact boundary terms, exact W_q")
    cds = {}
    levels = (0, 1, 2, 3)
    overall = {lev: (0, None) for lev in levels}
    overall_imp = (0, None)          # level 0 restricted to imprimitive characters
    ntot = nimp_tot = 0
    dg = {0: float(mp.digamma(SIGMA0 / 2)), 1: float(mp.digamma((SIGMA0 + 1) / 2))}
    for tb in tbits_list:
        T = 1 << tb
        t0 = time.time()
        B = Bound(T)
        allp = primes_cache(T)
        pr = allp[(allp > 2) & (allp < T)]
        Wf = lambda x: 3.0 * (T - x) ** 2 - 3.0 * (T - x) + 1.0
        T2 = float(T) ** 2
        w = Wf(pr) / T2                                   # w(p)/T^2
        worst = {lev: (0, None) for lev in levels}
        worst_imp = (0, None)
        nchar = nimp = 0
        sample = []
        main, rest, Z0 = float(B.main), float(B.rest), float(B.Z0)
        chain_main = float(B.chain_main)
        chain_rest = float(B.chain_rest_noPP) + prime_power_sum(T, allp)
        for q in mods:
            if q not in cds:
                cds[q] = CharData(q)
            cd = cds[q]
            A = np.bincount(pr % q, weights=w, minlength=q)
            At = A[cd.elem]
            D = float(At.sum())                      # (sum of w(p) over odd primes p < T not dividing q)/T^2
            bt = np.abs(np.fft.fftn(At)) / D         # b(chi) for every character
            bt.flat[0] = 0.0                         # principal character excluded
            nchar += bt.size - 1
            oddp = [p for p in factorint(q) if p != 2 and p < T]
            om = len(oddp)
            den = Z0 - 3 * om * T2
            check(den > 0, f"denominator positive q={q}")
            check(D * T2 >= den, f"D >= Z0 - 3 omega T^2 at q={q}, T=2^{tb}")

            def record(lev, r, bound):
                i = np.unravel_index(int(np.argmax(r)), r.shape)
                if r[i] > worst[lev][0]:
                    bd = float(bound[i]) if isinstance(bound, np.ndarray) else float(bound)
                    worst[lev] = (float(r[i]), dict(T=f"2^{tb}", q=q, conductor=int(cd.cond[i]), parity=int(cd.a[i]),
                                                    b=float(bt[i]), bound=bd))
                return i
            # level 0: delta(q,T)
            d0 = (float(C_q(math.log(q))) * main + rest + 3 * om * T2) / den
            i0 = record(0, bt / d0, d0)
            r0 = float(bt[i0]) / d0
            imp = (cd.cond > 1) & (cd.cond < q)          # nonprincipal imprimitive characters
            if imp.any():
                nimp += int(imp.sum())
                rimp = np.where(imp, bt / d0, 0.0)
                ii = np.unravel_index(int(np.argmax(rimp)), rimp.shape)
                if rimp[ii] > worst_imp[0]:
                    worst_imp = (float(rimp[ii]), dict(T=f"2^{tb}", q=q, conductor=int(cd.cond[ii]), parity=int(cd.a[ii]),
                                                       b=float(bt[ii]), bound=d0))
            # level 1: conductor and parity
            logf = np.log(np.maximum(cd.cond, 2).astype(np.float64))
            C1 = logf / math.sqrt(3) + np.where(cd.a == 0, float(CZ_EVEN), float(CZ_ODD))
            d1 = (C1 * main + rest + 3 * om * T2) / den
            nonpr = cd.cond > 1
            record(1, np.where(nonpr, bt / d1, 0.0), d1)
            # level 2: primitive characters, exact Re L'/L(sigma_0, chi)
            prim = cd.cond == q
            C3 = C1
            if prim.any():
                if not hasattr(cd, "ld"):
                    cd.ld = logder_at_sigma0(cd).real
                C2 = (2 / math.sqrt(3)) * (0.5 * math.log(q / math.pi) + 0.5 * np.where(cd.a == 0, dg[0], dg[1]) + cd.ld)
                check(bool(np.all(C2[prim] > 0) and np.all(C2[prim] <= C1[prim] + 1e-9)), f"C exact <= C(f,a) at q={q}")
                d2 = (C2 * main + rest + 3 * om * T2) / den
                record(2, np.where(prim, bt / d2, 0.0), d2)
                C3 = np.where(prim, C2, C1)
            # level 3: diagnostic, exact auxiliary quantities
            Wq = sum(Wf(p) for p in oddp)
            d3 = (C3 * chain_main + chain_rest + Wq) / (D * T2)
            record(3, np.where(nonpr, bt / d3, 0.0), d3)
            if q in (3, 4, 5, 8, 15, 105, 256, 1001, 1155, 2310, 4096, 5625, 10007, 30011, 30030, 51051):
                sample.append((q, bt.size, int(prim.sum()), float(bt[i0]), d0, r0))
        ntot += nchar
        nimp_tot += nimp
        print(f"    T' = 2^{tb}: {len(pr)} odd primes, {nchar} nonprincipal characters of which {nimp} imprimitive   [{time.time() - t0:.1f}s]")
        print("       q'      phi(q')  primitive   max b(chi)      delta(q',T')    ratio")
        for (q, ph, npm, bm, d0, r0) in sample:
            print(f"       {q:<7d} {ph:<8d} {npm:<10d}  {bm:<14.6e}  {d0:<14.6e}  {r0:.4f}")
        for lev in levels:
            r, info = worst[lev]
            print(f"       largest ratio true/bound, level {lev}: {r:.4f}  at {info}")
            check(r <= 1.0, f"sanity experiment level {lev} at T=2^{tb}")
            if r > overall[lev][0]:
                overall[lev] = (r, info)
        print(f"       largest ratio true/bound, level 0, imprimitive characters only: {worst_imp[0]:.4f}  at {worst_imp[1]}")
        check(worst_imp[0] <= 1.0, f"sanity experiment, imprimitive characters, at T=2^{tb}")
        if worst_imp[0] > overall_imp[0]:
            overall_imp = worst_imp
    print(f"    OVERALL ({ntot} character sums, {nimp_tot} of them for imprimitive characters)")
    print(f"       level 0, imprimitive characters only: largest ratio true/bound = {overall_imp[0]:.4f}  at {overall_imp[1]}")
    for lev in levels:
        print(f"       level {lev}: largest ratio true/bound = {overall[lev][0]:.4f}  at {overall[lev][1]}")
    return overall


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tbits", default="20,22,24")
    ap.add_argument("--skip-zeros", action="store_true")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--eval", type=float, default=None, metavar="LOG2Q", help="only print the bound for log2(q)=LOG2Q")
    ap.add_argument("--T-bits", type=int, default=64)
    args = ap.parse_args()
    if args.eval is not None:
        B = Bound(mp.mpf(2) ** args.T_bits)
        logq = args.eval * LOG2
        print("T = 2^%d, log2 q = %g, log q = %s" % (args.T_bits, args.eval, mp.nstr(logq, 15)))
        print("delta(q,T) with omega = floor(log q/log 3):", mp.nstr(B.delta_q(logq), 12))
        print("delta(q,T) with omega = 0:                 ", mp.nstr(B.delta_q(logq, 0), 12))
        return 0
    tbits = [int(x) for x in args.tbits.split(",")]
    t00 = time.time()
    cache = {}

    def primes_cache(n):
        key = max([k for k in cache if k >= n], default=None)
        if key is None:
            cache[n] = primes_upto(n)
            key = n
        p = cache[key]
        return p[p <= n]
    primes_cache(max(1 << max(tbits), 1 << 20))
    print("sampler_bound_A_check.py   (mpmath %s, numpy %s)" % (mp.__version__, np.__version__))
    section0()
    B64, I_up, Z_lo = section1(args.quick)
    section2(B64, I_up, Z_lo)
    section3(tbits, primes_cache)
    section4()
    if not args.skip_zeros:
        section5(primes_cache)
    section6(primes_cache, args.quick)
    overall = section7(tbits, primes_cache, args.quick)
    print()
    print("total time %.1fs" % (time.time() - t00))
    if FAILURES:
        print("RESULT: %d FAILED CHECK(S):" % len(FAILURES))
        for f in FAILURES:
            print("   -", f)
        return 1
    print("RESULT: all checks passed; largest ratio true/bound in the sanity experiment = %.4f" % overall[0][0])
    return 0


if __name__ == "__main__":
    sys.exit(main())
