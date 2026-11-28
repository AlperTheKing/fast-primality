#!/usr/bin/env python3
"""
r1_bias_experiment.py -- referee 1: independent end-to-end and step-by-step numerical test of
Lemma A (notes/sampler_bound_A.md) and Lemma B (notes/sampler_bound_B.md) at scaled-down T'.

Own implementation; nothing is imported from the authors' scripts.  The bounds are coded from the
formulas printed in the two notes (section 2 of A, section 1 of B).

 [1] Rosser-Schoenfeld (3.5), (3.6) for all real 17 <= x < 10^7 (resp. 1 < x < 10^7)
 [2] calculus identities at small T: partial summation (4.4) of A, Taylor kernel (Lemma 3.1) of B,
     closed forms of I, Z0 (A) and J (B) against quadrature
 [3] for each T' and each modulus q': the true b(chi) of every nonprincipal character mod q' (FFT over
     the unit group, mixed-radix discrete logarithms), compared with
        A0: (2.2) of A with omega = log q/log 3          A1: (2.1) of A with conductor, parity, true omega
        B0: Corollary B1 with J, PP exact                B1: Lemma B with conductor, parity, omega(2q), J, PP exact
        B*: Corollary B1 with the closed forms J*, PP*
     and, for prime q' (all characters primitive), the intermediate statements
        Proposition 9 of A  (|N_Lambda| <= ...)   and   Proposition 6.1 of B  (|S_Lambda| <= ...),
     the denominators (Proposition 10 of A, (2.2) of B) and the prime-power bounds.
 [4] spot values printed in the two notes are compared with the values obtained here.
Exit status 1 if a bound is violated or a spot value disagrees.

Usage: python3.11 r1_bias_experiment.py [--quick]     single thread
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, math, time
import numpy as np
import mpmath as mp

mp.mp.dps = 30
QUICK = "--quick" in sys.argv
FAIL = []
t_start = time.time()


def chk(ok, msg):
    print("   [%s] %s" % ("PASS" if ok else "FAIL", msg), flush=True)
    if not ok:
        FAIL.append(msg)
    return ok


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)


def factorint(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


# ------------------------------------------------------------------------------------------
# constants of the two notes (recomputed, not copied)
SQ3 = mp.sqrt(3)
s0 = (1 + SQ3) / 2
zl = lambda s: -mp.zeta(s, derivative=1) / mp.zeta(s)
l2 = mp.log(2)
ELL = zl(2)
cA = [float((2 / SQ3) * (-mp.log(mp.pi) / 2 + mp.digamma((s0 + a) / 2) / 2 + zl(s0))) for a in (0, 1)]
cH2 = 1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3)
cH1 = 1 / (2 * l2 ** 2) + cH2
cH0 = 1 / l2 + 1 / (2 * l2 ** 2) + cH2 / 2
FB = {(a, sg): float(-mp.log(mp.pi) / 2 + mp.digamma((mp.mpf(sg) + a) / 2) / 2 + zl(mp.mpf(sg))) for a in (0, 1) for sg in (1.25, 1.5, 2.0)}
cH0f, cH1f, cH2f, ELLf = float(cH0), float(cH1), float(cH2), float(ELL)


class Bounds:
    """all T-dependent quantities of Lemma A and Lemma B"""

    def __init__(self, T, primes):
        self.T = T
        Tm = mp.mpf(T)
        L = mp.log(Tm)
        self.L = float(L)
        li = mp.li
        # --- note A
        I = (3 * (li(Tm ** 2.5) - li(mp.mpf(2) ** 2.5)) - (6 * T - 3) * (li(Tm ** 1.5) - li(mp.mpf(2) ** 1.5))
             + (3 * T * T - 3 * T + 1) * (li(mp.sqrt(Tm)) - li(mp.sqrt(2))))
        Z0 = (6 * T - 3) * (li((Tm - 1) ** 2) - li(289)) - 6 * (li((Tm - 1) ** 3) - li(4913)) - 3 * (T - 17) * (T - 18)
        P = (mp.mpf("1.25506") * mp.sqrt(Tm) + mp.mpf("3.76518") * mp.cbrt(Tm) * mp.log(L)) / L
        self.I, self.Z0, self.P = float(I), float(Z0), float(P)
        self.M = float(mp.mpf(3) / 4 * I + mp.mpf("36.05") * Tm ** 2)
        self.R = float(Tm ** 2 * (3 * P + 3 * mp.log(L) + mp.mpf("29.7")))
        self.prop9_main = float(mp.mpf(3) / 4 * I + mp.mpf("36.04") * Tm ** 2)          # (4.11)
        self.prop9_rest = float(Tm ** 2 * (3 * mp.log(L) + mp.mpf("26.62")))
        # --- note B
        h0 = (Tm - 2) ** 2 / l2
        h1 = 2 * (Tm - 2) / l2 + (Tm - 2) ** 2 / (2 * l2 ** 2)
        h2 = 2 / l2 + 2 * (Tm - 2) / l2 ** 2 + (Tm - 2) ** 2 * cH2
        I1 = (li(Tm ** 2.5) - li(mp.mpf(2) ** 2.5)) - 2 * Tm * (li(Tm ** 1.5) - li(mp.mpf(2) ** 1.5)) + Tm ** 2 * (li(mp.sqrt(Tm)) - li(mp.sqrt(2)))
        J = mp.mpf(15) / 16 * (I1 + mp.sqrt(2) * (2 * h0 + mp.mpf(8) / 3 * h1 + mp.mpf(32) / 15 * h2))
        Jst = Tm ** 2.5 / L * (1 + mp.mpf(46) / (15 * L) + mp.mpf(6304) / (225 * L * L)) + 15 / (8 * l2) * Tm ** 2.25 + mp.mpf("13.2233") * Tm ** 2
        PPst = Tm ** 2 * (mp.mpf("1.25506") * mp.sqrt(Tm) / L + mp.cbrt(Tm) / 3 + Tm ** 0.25 * mp.log(L / (3 * l2)))
        self.J, self.Jst, self.PPst = float(J), float(Jst), float(PPst)
        self.V = [float(cH0 * l2 + mp.log(L / l2)), float(cH0)]          # V_0 (even), V_1 (odd)
        self.Den0 = float((Tm - 2) * (Tm ** 2 - Tm - 816) / L)
        # exact prime-power quantities
        pp = 0.0
        pi2 = 0.0
        k = 2
        while 2 ** k <= T:
            # A: prime powers p^k <= T ; B: p^k < T
            lim = int(round(T ** (1.0 / k)))
            while lim ** k > T:
                lim -= 1
            while (lim + 1) ** k <= T:
                lim += 1
            ps = primes[primes <= lim]
            pi2 += len(ps) / k
            pk = ps.astype(np.float64) ** k
            pk = pk[pk < T]
            pp += float(np.sum((T - pk) ** 2)) / k
            k += 1
        self.PP, self.Pi2 = pp, pi2

    # note A
    def dA(self, logf, a, omega):
        C = logf / math.sqrt(3) + cA[a]
        den = self.Z0 - 3 * omega * self.T ** 2
        return (C * self.M + self.R + 3 * omega * self.T ** 2) / den if den > 0 else 1.0

    def dA_q(self, logq, omega=None):
        if omega is None:
            omega = logq / math.log(3)
        C = logq / math.sqrt(3) + 1.7199
        den = self.Z0 - 3 * omega * self.T ** 2
        return (C * self.M + self.R + 3 * omega * self.T ** 2) / den if den > 0 else 1.0

    def prop9(self, logf, a):
        return (logf / math.sqrt(3) + cA[a]) * self.prop9_main + self.prop9_rest

    # note B
    @staticmethod
    def A3(logf, a):
        return min(0.4 * (logf / 2 + FB[(a, 1.25)]), 8 / 15 * (logf / 2 + FB[(a, 1.5)]), 0.8 * (logf / 2 + FB[(a, 2.0)]))

    @staticmethod
    def A2(logf, a):
        return min(4 / 3 * (logf / 2 + FB[(a, 1.5)]), 2 * (logf / 2 + FB[(a, 2.0)]))

    def dB(self, logf, a, omega, closed=False, a_unif=False, V_unif=False):
        aa = 1 if a_unif else a
        A3, A2 = self.A3(logf, aa), self.A2(logf, aa)
        J, PP = (self.Jst, self.PPst) if closed else (self.J, self.PP)
        V = self.V[0] if V_unif else self.V[a]
        T2 = self.T ** 2
        num = 6 * A3 * J + 3 * PP + T2 * (3 * cH2f * A3 + 3 * (cH1f + 2 * cH0f) * A2 + 3 * cH0f * ELLf + 3 * V + 3 * omega + 0.75)
        den = self.Den0 - 3 * omega * T2
        return num / den if den > 0 else 1.0

    def dB_q(self, logq, closed=False):
        return self.dB(logq, 1, 1 + logq / math.log(3), closed=closed, a_unif=True, V_unif=True)

    def prop61(self, logf, a):
        A3, A2 = self.A3(logf, a), self.A2(logf, a)
        return 2 * A3 * self.J + self.T ** 2 * (cH2f * A3 + (cH1f + 2 * cH0f) * A2 + cH0f * ELLf + self.V[a])


# ------------------------------------------------------------------------------------------
# unit group of Z/q with explicit generators; discrete logarithm table
def component_tables(q):
    """list of (modulus m, list of (generator, order)) for the prime-power components of q, and for
    each component an int array ind[r mod m] -> tuple index (or -1 if not a unit)"""
    comps = []
    for p, e in sorted(factorint(q).items()):
        m = p ** e
        if p == 2:
            if e == 1:
                continue
            if e == 2:
                gens = [(3, 2)]
            else:
                gens = [(m - 1, 2), (5, 2 ** (e - 2))]
        else:
            phi = (p - 1) * p ** (e - 1)
            fac = list(factorint(phi).keys())
            g = 2
            while True:
                if math.gcd(g, p) == 1 and all(pow(g, phi // r, m) != 1 for r in fac):
                    break
                g += 1
            gens = [(g, phi)]
        comps.append((p, e, m, gens))
    return comps


def dlog_arrays(q):
    """returns dims (list of group orders, one per cyclic factor), a list of arrays idx[i][r] for r in [0,q)
    (meaningful only for units), and per-factor info for conductor/parity"""
    comps = component_tables(q)
    dims, idxs, info = [], [], []
    for (p, e, m, gens) in comps:
        if len(gens) == 1:
            g, n = gens[0]
            tab = np.full(m, -1, dtype=np.int64)
            x = 1
            pw = np.empty(n, dtype=np.int64)
            for k in range(n):
                pw[k] = x
                x = x * g % m
            assert x == 1
            tab[pw] = np.arange(n)
            assert np.count_nonzero(tab >= 0) == n
            dims.append(n)
            idxs.append((m, tab))
            info.append(("odd" if p != 2 else "four", p, e, n))
        else:
            (g1, n1), (g2, n2) = gens
            tab1 = np.full(m, -1, dtype=np.int64)
            tab2 = np.full(m, -1, dtype=np.int64)
            for k1 in range(n1):
                for k2 in range(n2):
                    r = pow(g1, k1, m) * pow(g2, k2, m) % m
                    assert tab1[r] == -1
                    tab1[r] = k1
                    tab2[r] = k2
            dims += [n1, n2]
            idxs += [(m, tab1), (m, tab2)]
            info += [("two_sign", 2, e, n1), ("two_five", 2, e, n2)]
    return dims, idxs, info


def conductor_parity_grids(q, dims, info):
    """arrays (same shape as the character grid) of log(conductor) and parity a of chi_j"""
    logf = np.zeros(dims)
    par = np.zeros(dims, dtype=np.int64)
    nd = len(dims)
    i = 0
    while i < nd:
        kind, p, e, n = info[i]
        shape = [1] * nd
        if kind == "odd":
            j = np.arange(n)
            v = np.zeros(n, dtype=np.int64)             # p-adic valuation of j (for j != 0), capped at e-1
            jj = j.copy()
            for _ in range(e - 1):
                div = (jj % p == 0) & (j != 0)
                v[div] += 1
                jj[div] //= p
            ee = np.where(j == 0, 0, np.maximum(1, e - v))
            shape[i] = n
            logf = logf + (ee * math.log(p)).reshape(shape)
            par = par + (j % 2).reshape(shape)           # chi_j(-1) = e(j (n/2)/n) = (-1)^j
            i += 1
        elif kind == "four":
            j = np.arange(2)
            shape[i] = 2
            logf = logf + (j * math.log(4)).reshape(shape)
            par = par + j.reshape(shape)
            i += 1
        else:                                            # 2^e, e >= 3: factors <-1> (order 2) and <5> (order 2^(e-2))
            n2 = info[i + 1][3]
            j1 = np.arange(2).reshape(2, 1)
            j2 = np.arange(n2).reshape(1, n2)
            v = np.zeros((1, n2), dtype=np.int64)
            jj = j2.copy()
            for _ in range(e - 2):
                div = (jj % 2 == 0) & (j2 != 0)
                v[div] += 1
                jj[div] //= 2
            ee = np.where(j2 == 0, np.where(j1 == 0, 0, 2), np.maximum(3, e - v))     # exponent of the conductor
            shape[i] = 2
            shape[i + 1] = n2
            logf = logf + (ee * math.log(2)).reshape(shape)
            par = par + (j1 + 0 * j2).reshape(shape)      # -1 = g1^1 * 5^0
            i += 2
    return logf, par % 2


def char_sums(q, residues, weights):
    """|sum_n chi_j(n) weight(n)| for all characters j of (Z/q)^*, the residues being coprime to q.
    returns array over the character grid (index 0 = principal), dims, info"""
    dims, idxs, info = dlog_arrays(q)
    if not dims:                      # q = 2
        return None, dims, info
    flat = np.zeros(residues.shape, dtype=np.int64)
    for d, (m, tab) in zip(dims, idxs):
        k = tab[residues % m]
        assert np.all(k >= 0)
        flat = flat * d + k
    size = int(np.prod(dims))
    Wv = np.bincount(flat, weights=weights, minlength=size).reshape(dims)
    return np.abs(np.fft.fftn(Wv)), dims, info


def brute_char_sum(q, dims, idxs, jvec, residues, weights):
    ph = np.zeros(residues.shape)
    for d, (m, tab), j in zip(dims, idxs, jvec):
        ph += j * tab[residues % m] / d
    return abs(np.sum(weights * np.exp(-2j * np.pi * ph)))


def selftest_characters():
    """brute-force validation of the character machinery: for small q of every shape, each grid index j must
    give a multiplicative function on the units, and its conductor and parity (computed from the definition)
    must agree with conductor_parity_grids"""
    import itertools
    for q in [3, 4, 5, 8, 9, 12, 15, 16, 20, 24, 25, 27, 32, 36, 40, 45, 49, 63, 64, 72, 75, 96, 100, 105, 120, 128, 135, 144]:
        dims, idxs, info = dlog_arrays(q)
        logf, par = conductor_parity_grids(q, dims, info)
        units = [r for r in range(1, q) if math.gcd(r, q) == 1]
        assert int(np.prod(dims)) == len(units), q
        idx = {r: [int(tab[r % m]) for (m, tab) in idxs] for r in units}
        assert len(set(tuple(v) for v in idx.values())) == len(units), q          # discrete logarithm is a bijection
        for r1 in units[:6]:                                                       # and a homomorphism
            for r2 in units[:6]:
                assert all((x + y - z) % d == 0 for x, y, z, d in zip(idx[r1], idx[r2], idx[r1 * r2 % q], dims)), q
        divs = [d for d in range(1, q + 1) if q % d == 0]
        for j in itertools.product(*[range(d) for d in dims]):
            chi = {r: np.exp(2j * np.pi * sum(jj * k / d for jj, k, d in zip(j, idx[r], dims))) for r in units}
            cond = min(d for d in divs if all(abs(chi[r] - 1) < 1e-9 for r in units if r % d == 1 % d))
            assert abs(math.log(cond) - logf[j]) < 1e-9, (q, j, cond, math.exp(logf[j]))
            a_true = 0 if abs(chi[q - 1] - 1) < 1e-9 else 1
            assert a_true == par[j], (q, j)
    return True


# ------------------------------------------------------------------------------------------
print("r1_bias_experiment.py  numpy %s  mpmath %s" % (np.__version__, mp.__version__), flush=True)
chk(selftest_characters(), "[0] character machinery (discrete logarithms, conductors, parities) agrees with brute force for 28 moduli of every shape")
XMAX = 10 ** 7 if QUICK else 2 ** 26
print("[1] Rosser-Schoenfeld (3.5), (3.6) on real x < %d" % XMAX)
PR = primes_upto(XMAX + 100)
k = np.arange(1, len(PR) + 1)                           # pi(p_k) = k
# (3.5): on [p_k, p_{k+1}) pi = k and x/log x increases (x > e): need k >= p_{k+1}/log p_{k+1} for p_k >= 17
sel = PR[:-1] >= 17
lhs = PR[1:][sel] / np.log(PR[1:][sel])
ok35 = bool(np.all(k[:-1][sel] >= lhs))
margin35 = float(np.min(k[:-1][sel] / lhs))
# (3.6): pi(x) < 1.25506 x/log x: on [p_k, p_{k+1}) minimum of x/log x is at p_k (p_k >= 3), at e on [2,3)
ok36 = bool(np.all(k[1:] < 1.25506 * PR[1:] / np.log(PR[1:]))) and 1 < 1.25506 * math.e
ratio36 = float(np.max(k * np.log(PR) / PR))
chk(ok35, "(3.5) x/log x < pi(x) for all real 17 <= x < %d (smallest pi(x) log x / x over the range, at interval ends: %.5f)" % (XMAX, margin35))
chk(ok36, "(3.6) pi(x) < 1.25506 x/log x for all real 1 < x < %d (max of pi(p) log p/p = %.6f at p = %d; 30 log 113/113 = %.6f)"
    % (XMAX, ratio36, int(PR[int(np.argmax(k * np.log(PR) / PR))]), 30 * math.log(113) / 113))
# does (3.5) fail just below 17?  (shows the range in the cited statement is the right one)
print("   remark: at x -> 13^- : pi = 5, x/log x -> %.4f (so the inequality fails on part of [11,13); it holds on [13,17) but is only cited from 17 on)" % (13 / math.log(13)))

# ------------------------------------------------------------------------------------------
print("[2] calculus identities at small T (T = 3000) and closed forms against quadrature (T = 2^16)")
Ts = 3000
prs = primes_upto(Ts)
lam = np.zeros(Ts + 1)
for p in prs:
    pk = int(p)
    while pk <= Ts:
        lam[pk] = math.log(p)
        pk *= int(p)
# a complex character mod 7 of order 6: chi(3^k) = e(k/6)
tab7 = np.zeros(7, dtype=complex)
x = 1
for kk in range(6):
    tab7[x] = np.exp(2j * np.pi * kk / 6)
    x = x * 3 % 7
n_all = np.arange(Ts + 1)
an = lam * tab7[n_all % 7]
Wp = lambda u: 3 * (Ts - u) ** 2 - 3 * (Ts - u) + 1
gA = lambda u: Wp(u) / np.log(u)
dWp = lambda u: 3 - 6 * (Ts - u)
gA1 = lambda u: dWp(u) / np.log(u) - Wp(u) / (u * np.log(u) ** 2)
gA2 = lambda u: 6 / np.log(u) - 2 * dWp(u) / (u * np.log(u) ** 2) + Wp(u) * (np.log(u) + 2) / (u ** 2 * np.log(u) ** 3)
N_Lam = np.sum(an[2:] * gA(n_all[2:].astype(float)))
psi = np.cumsum(an)                                     # psi(m, chi)
psi1_int = np.concatenate(([0], np.cumsum(psi[:-1])))   # psi_1(m) = sum_{n<m} psi(n)  (psi_1 is linear on [m, m+1] with slope psi(m))
xg, wg = np.polynomial.legendre.leggauss(12)
integ = 0
for m in range(2, Ts):
    u = m + (xg + 1) / 2
    integ += np.sum(wg / 2 * (psi1_int[m] + psi[m] * (u - m)) * gA2(u))
rhs = gA(float(Ts)) * psi[Ts] - gA1(float(Ts)) * psi1_int[Ts] + integ
chk(abs(N_Lam - rhs) < 1e-9 * abs(N_Lam), "A (4.4): N_Lambda = g(T)psi(T) - g'(T)psi_1(T) + int psi_1 g''   (rel.diff %.1e)" % (abs(N_Lam - rhs) / abs(N_Lam)))
chk(bool(np.all(gA2(np.linspace(2, Ts, 200001)) > 0)), "A: g'' > 0 on [2,T] (grid)")
# B Lemma 3.1
hB = lambda u: (Ts - u) ** 2 / np.log(u)
gB = lambda u: ((Ts - u) ** 2 * (1 / (u ** 3 * np.log(u) ** 2) + 3 / (u ** 3 * np.log(u) ** 3) + 3 / (u ** 3 * np.log(u) ** 4))
                + 3 * (Ts - u) * (1 / (u ** 2 * np.log(u) ** 2) + 2 / (u ** 2 * np.log(u) ** 3)) + 3 / (u * np.log(u) ** 2))
S_Lam = np.sum(an[2:Ts] * hB(n_all[2:Ts].astype(float)))
# Psi_2(x) = sum_{n<=x} a(n)(x-n)^2 = x^2 A0 - 2x A1 + A2 on [m, m+1)
A0 = np.cumsum(an)
A1 = np.cumsum(an * n_all)
A2c = np.cumsum(an * n_all.astype(float) ** 2)
integ = 0
for m in range(2, Ts):
    u = m + (xg + 1) / 2
    integ += np.sum(wg / 2 * (u * u * A0[m] - 2 * u * A1[m] + A2c[m]) * gB(u))
Psi2T = Ts * Ts * A0[Ts] - 2 * Ts * A1[Ts] + A2c[Ts]
rhs = Psi2T / math.log(Ts) + integ
chk(abs(S_Lam - rhs) < 1e-9 * abs(S_Lam), "B (Lemma 3.1): S_Lambda = Psi_2(T)/log T + int Psi_2 g   (rel.diff %.1e)" % (abs(S_Lam - rhs) / abs(S_Lam)))
# -(1/2) h''' = g_B : finite-difference check
uu = np.array([2.0, 3.7, 55.5, 1234.5, 2999.0])
with mp.workdps(40):
    d3 = np.array([float(mp.diff(lambda t: (Ts - t) ** 2 / mp.log(t), mp.mpf(float(v)), 3)) for v in uu])
chk(bool(np.all(np.abs(-0.5 * d3 - gB(uu)) < 1e-8 * np.abs(gB(uu)))), "B: g = -(1/2) h''' (numerical third derivative)")
with mp.workdps(40):
    d2 = np.array([float(mp.diff(lambda t: (3 * (Ts - t) ** 2 - 3 * (Ts - t) + 1) / mp.log(t), mp.mpf(float(v)), 2)) for v in uu])
chk(bool(np.all(np.abs(d2 - gA2(uu)) < 1e-8 * np.abs(gA2(uu)))), "A: formula for g'' (numerical second derivative)")
# closed forms against quadrature at T = 2^16
T16 = 2 ** 16
PR16 = PR[PR < T16]
B16 = Bounds(T16, PR[PR <= T16])
Tm = mp.mpf(T16)
brk = [2, 4, 16, 256, 4096, T16 // 4, T16]
Iq = mp.quad(lambda u: (3 * (Tm - u) ** 2 - 3 * (Tm - u) + 1) / (mp.sqrt(u) * mp.log(u)), brk)
Z0q = mp.quad(lambda u: (u / mp.log(u) - 1) * (6 * (Tm - u) - 3), [17, 64, 1024, T16 // 4, T16 - 1])
h = lambda u: (Tm - u) ** 2 / mp.log(u)
gBm = lambda u: ((Tm - u) ** 2 * (1 / (u ** 3 * mp.log(u) ** 2) + 3 / (u ** 3 * mp.log(u) ** 3) + 3 / (u ** 3 * mp.log(u) ** 4))
                 + 3 * (Tm - u) * (1 / (u ** 2 * mp.log(u) ** 2) + 2 / (u ** 2 * mp.log(u) ** 3)) + 3 / (u * mp.log(u) ** 2))
Jq = Tm ** 2.5 / mp.log(Tm) + mp.quad(lambda u: u ** 2.5 * gBm(u), brk)
chk(abs(Iq / B16.I - 1) < 1e-12 and abs(Z0q / B16.Z0 - 1) < 1e-12 and abs(Jq / B16.J - 1) < 1e-12,
    "closed forms at T=2^16: I (A) %.3e, Z0 (A) %.3e, J = int x^2.5 dnu_T (B) %.3e relative to quadrature" % (abs(Iq / B16.I - 1), abs(Z0q / B16.Z0 - 1), abs(Jq / B16.J - 1)))

# ------------------------------------------------------------------------------------------
print("[3] true b(chi) against the bounds")


def run_modulus(T, primes_odd, w, Wfull, B, q, tally, primeq_checks=None):
    """primes_odd: odd primes < T; w: weights; returns dict of maxima for modulus q"""
    mask = np.ones(len(primes_odd), dtype=bool)          # odd primes p < T with p not dividing q
    for p in factorint(q):
        mask &= primes_odd != p
    pr = primes_odd[mask]
    ww = w[mask]
    D = float(np.sum(ww))
    absN, dims, info = char_sums(q, pr, ww)
    logf, par = conductor_parity_grids(q, dims, info)
    b = absN / D
    fl = b.reshape(-1)
    lf_ = logf.reshape(-1)
    pa = par.reshape(-1)
    assert lf_[0] == 0 and abs(fl[0] - 1) < 1e-9          # principal character
    nonpr = lf_ > 0                                       # nonprincipal <=> conductor > 1
    assert np.count_nonzero(~nonpr) == 1
    logq = math.log(q)
    om_odd = sum(1 for p in factorint(q) if p != 2 and p < T)
    om_2q = len(set(factorint(q)) | {2})
    bb, ll, aa = fl[nonpr], lf_[nonpr], pa[nonpr]
    res = {}
    # q-only forms
    bmax = float(bb.max())
    res["A0"] = bmax / B.dA_q(logq)
    res["B0"] = bmax / B.dB_q(logq)
    res["B*"] = bmax / B.dB_q(logq, closed=True)
    # conductor/parity forms: group by (conductor, parity)
    keys = np.round(ll * 1e9).astype(np.int64) * 2 + aa
    order = np.argsort(keys, kind="stable")
    ks = keys[order]
    bs = bb[order]
    starts = np.concatenate(([0], np.nonzero(np.diff(ks))[0] + 1))
    gmax = np.maximum.reduceat(bs, starts)
    rA1 = rB1 = 0
    for st, gm in zip(starts, gmax):
        lg = float(ll[order[st]])
        a_ = int(aa[order[st]])
        rA1 = max(rA1, gm / B.dA(lg, a_, om_odd))
        rB1 = max(rB1, gm / B.dB(lg, a_, om_2q))
    res["A1"], res["B1"] = rA1, rB1
    res["bmax"] = bmax
    res["nchar"] = int(bb.size)
    res["D"] = D
    res["D_ok"] = (D >= B.Z0 - 3 * om_odd * T ** 2) and (D >= B.Den0 - 3 * om_2q * T ** 2)
    return res, (dims, info, pr, ww)


def prime_modulus_steps(T, primes_all, B, q):
    """q prime (all nonprincipal characters primitive of conductor q): Proposition 9 of A and 6.1 of B"""
    # prime powers p^k <= T with weights W(p^k)/k (A, m <= T) and (T-p^k)^2/k (B, p^k < T)
    ns, wA, wB = [], [], []
    k = 1
    while 2 ** k <= T:
        pk = primes_all.astype(np.float64) ** k
        sel = pk <= T
        n = (primes_all[sel].astype(object) ** k) if k > 3 else primes_all[sel] ** k
        n = np.array([int(v) for v in n], dtype=np.int64)
        ns.append(n)
        wA.append((3.0 * (T - n) ** 2 - 3.0 * (T - n) + 1) / k)
        wB.append(((T - n).astype(np.float64)) ** 2 / k)
        k += 1
    n = np.concatenate(ns)
    wA = np.concatenate(wA)
    wB = np.concatenate(wB)
    cop = n % q != 0
    absNL, dims, info = char_sums(q, n[cop], wA[cop])
    absSL, _, _ = char_sums(q, n[cop], wB[cop])
    j = np.arange(dims[0])
    out = {}
    for a_ in (0, 1):
        sel = (j % 2 == a_) & (j != 0)
        if not np.any(sel):
            out[("A", a_)] = out[("B", a_)] = 0.0
            continue
        out[("A", a_)] = float(absNL[sel].max()) / B.prop9(math.log(q), a_)
        out[("B", a_)] = float(absSL[sel].max()) / B.prop61(math.log(q), a_)
    return out


# T' = 2^tb, and three values of T' that are not powers of two (a prime, a prime power, a round number):
# the lemmas are stated for every integer T >= 2^16, and the term m = T of note A only matters in such cases.
TLIST = [(2 ** 16, "2^16"), (65537, "65537 (prime)"), (100000, "10^5"), (177147, "3^11"), (2 ** 20, "2^20")]
if not QUICK:
    TLIST += [(2 ** 22, "2^22"), (2 ** 24, "2^24"), (2 ** 26, "2^26")]
SPOT = {}          # (T bits, q) -> results
for (T, Tname) in TLIST:
    tb = T.bit_length() - 1 if T & (T - 1) == 0 else None      # exponent if T is a power of two
    t0 = time.time()
    primes_le_T = PR[PR <= T]                             # for N_Lambda of note A (m <= T)
    primes_all = PR[PR < T]
    primes_odd = primes_all[1:]
    w = 3.0 * (T - primes_odd) ** 2 - 3.0 * (T - primes_odd) + 1
    B = Bounds(T, PR[PR <= T])
    Zfull = float(np.sum(w))
    D0 = Zfull + (3.0 * (T - 2) ** 2 - 3.0 * (T - 2) + 1)
    print(" T' = %s: %d odd primes; Z = %.6e; Z0/Z = %.4f; Den0/D0 = %.4f; Pi_2 = %.3f <= P = %.3f; PP/T^2 = %.4f <= PP*/T^2 = %.4f; J/T^2 = %.4f <= J*/T^2 = %.4f"
          % (Tname, len(primes_odd), Zfull, B.Z0 / Zfull, B.Den0 / D0, B.Pi2, B.P, B.PP / T ** 2, B.PPst / T ** 2, B.J / T ** 2, B.Jst / T ** 2), flush=True)
    chk(B.Z0 <= Zfull and B.Den0 <= D0 and B.Pi2 <= B.P and B.PP <= B.PPst and B.J <= B.Jst,
        "T'=%s: Z >= Z0 (A, Prop. 10), D0 >= Den(0) (B, 2.3), Pi_2 <= P (A, 4.3), PP <= PP* (B, 7.2), J <= J* (B, 7.1)" % Tname)
    if tb == 16:
        qs = list(range(3, 301)) + [1009, 3125, 6561, 4096, 15015, 30030, 65537, 131071, 255255, 1000003]
    elif tb == 20:
        qs = list(range(3, 61)) + [55, 105, 256, 1001, 2201, 4096, 10007, 30011, 30030, 51051, 1048583, 2000003]
    elif tb == 22:
        qs = [3, 4, 5, 7, 8, 55, 148, 296, 763, 7001, 65537, 1000003, 4194319]
    elif tb == 24:
        qs = [3, 4, 5, 8, 15, 55, 235, 470, 4096, 20011, 30011, 1000003]
    elif tb == 26:
        qs = [3, 5, 8, 43, 55, 1009, 65537, 1000003, 4194319]
    else:                                                  # T' not a power of two; include q' = T' and multiples
        qs = list(range(3, 121)) + [1009, 3125, 30030, 65537, 100000, 177147, 2 * 65537, 3 * 177147, 131071, 1000003]
    if QUICK:
        qs = [q for q in qs if q <= 70000]
    qs = sorted(set(qs))
    mx = {"A0": (0, None), "A1": (0, None), "B0": (0, None), "B1": (0, None), "B*": (0, None)}
    nchar = 0
    allD = True
    for q in qs:
        res, aux = run_modulus(T, primes_odd, w, None, B, q, None)
        nchar += res["nchar"]
        allD &= res["D_ok"]
        SPOT[(tb, q)] = res
        for key in mx:
            if res[key] > mx[key][0]:
                mx[key] = (res[key], q)
        # brute-force cross-check of the FFT machinery for one character of a few moduli
        if q in (55, 105, 256, 1009, 296, 763):
            dims, info, pr, ww = aux
            _, idxs, _ = dlog_arrays(q)
            rng = np.random.default_rng(q)
            jvec = [int(rng.integers(0, d)) for d in dims]
            if any(jvec):
                absN, _, _ = char_sums(q, pr, ww)
                bf = brute_char_sum(q, dims, idxs, jvec, pr, ww)
                if not abs(absN[tuple(jvec)] - bf) < 1e-9 * max(1.0, bf):
                    chk(False, "FFT vs brute force for q=%d, j=%s" % (q, jvec))
    print("   %d moduli, %d nonprincipal characters; max true/bound:  A (2.2) q-only %.4f (q'=%s)   A (2.1) %.4f (q'=%s)   B Cor.B1 %.4f (q'=%s)   B Lemma B %.4f (q'=%s)   B closed forms %.4f (q'=%s)   [%.0fs]"
          % (len(qs), nchar, mx["A0"][0], mx["A0"][1], mx["A1"][0], mx["A1"][1], mx["B0"][0], mx["B0"][1], mx["B1"][0], mx["B1"][1], mx["B*"][0], mx["B*"][1], time.time() - t0), flush=True)
    chk(max(v[0] for v in mx.values()) < 1 and allD, "T'=%s: no violation of Lemma A or Lemma B in any form; denominators D >= lower bounds" % Tname)
    # intermediate statements for prime moduli
    worst = {("A", 0): 0, ("A", 1): 0, ("B", 0): 0, ("B", 1): 0}
    pq = [q for q in qs if q > 2 and len(factorint(q)) == 1 and list(factorint(q).values())[0] == 1 and q <= (300000 if QUICK else 5000000)]
    pq = [q for q in pq if q in (3, 5, 7, 11, 13, 101, 257, 1009, 7001, 10007, 30011, 65537, 131071, 1000003, 1048583, 2000003, 4194319) or q < 60]
    for q in pq:
        out = prime_modulus_steps(T, primes_le_T, B, q)
        for key in worst:
            worst[key] = max(worst[key], out[key])
    print("   prime moduli (%d of them): max |N_Lambda|/bound of Prop. 9 (A): even %.4f, odd %.4f ;  max |S_Lambda|/bound of Prop. 6.1 (B): even %.4f, odd %.4f"
          % (len(pq), worst[("A", 0)], worst[("A", 1)], worst[("B", 0)], worst[("B", 1)]), flush=True)
    chk(max(worst.values()) < 1, "T'=%s: Proposition 9 (A) and Proposition 6.1 (B) hold for all characters of the prime moduli tested" % Tname)

# ------------------------------------------------------------------------------------------
print("[4] spot values printed in the notes against the values obtained here")
spots = [
    # (T bits, q, kind, value in note, relative tolerance)
    (20, 3, "bmax", 1.753246e-03, 2e-6), (20, 3, "A_true_omega", 1.478628e-02, 2e-6),
    (20, 10007, "bmax", 7.731277e-03, 2e-6), (20, 10007, "A_true_omega", 3.097398e-02, 2e-6),
    (20, 30030, "bmax", 7.398504e-03, 2e-6), (20, 30030, "A_true_omega", 3.332051e-02, 2e-6),
    (22, 7001, "bmax", 0.0042189685929, 1e-8), (22, 7001, "A_true_omega", 0.013789216501510252, 1e-7),
    (16, 1009, "bmax", 2.812971e-02, 2e-6),
    (20, 2201, "bmax", 7.879334e-03, 2e-6), (20, 2201, "B_q", 2.833499e-02, 2e-6),
    (22, 4194319, "bmax", 6.509036e-03, 2e-6), (22, 4194319, "B_q", 1.985489e-02, 2e-6),
    (16, 1000003, "bmax", 4.846875e-02, 2e-6), (16, 1000003, "B_q", 2.685471e-01, 2e-6),
    (24, 20011, "bmax", 0.002286536549682932, 1e-8), (24, 20011, "A_true_omega", 0.006900246074526213, 1e-7),
    (24, 3, "bmax", 4.298379e-04, 2e-6), (24, 3, "A_true_omega", 3.120457e-03, 2e-6),
    (26, 4194319, "bmax", 1.643693e-03, 2e-6), (26, 4194319, "B_q", 4.229813e-03, 2e-6),
    (26, 43, "bmax", 5.142762e-04, 2e-6), (26, 43, "B_q", 1.645222e-03, 2e-6),
]
BB = {}
for (tb, q, kind, val, tol) in spots:
    if (tb, q) not in SPOT:
        continue
    if tb not in BB:
        BB[tb] = Bounds(2 ** tb, PR[PR <= 2 ** tb])
    res = SPOT[(tb, q)]
    if kind == "bmax":
        got = res["bmax"]
    elif kind == "A_true_omega":
        got = BB[tb].dA_q(math.log(q), omega=sum(1 for p in factorint(q) if p != 2 and p < 2 ** tb))
    else:
        got = BB[tb].dB_q(math.log(q))
    chk(abs(got / val - 1) < tol, "T'=2^%d q'=%d %s: here %.9e, note %.9e" % (tb, q, kind, got, val))

print()
print("total time %.0fs" % (time.time() - t_start))
if FAIL:
    print("RESULT: %d FAILED checks" % len(FAIL))
    for m in FAIL:
        print("   -", m)
    sys.exit(1)
print("RESULT: all checks passed")
