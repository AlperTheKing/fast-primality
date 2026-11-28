#!/usr/bin/env python3
"""
Referee 2, script 2: attempt to break Lemma A (notes/sampler_bound_A.md) and Lemma B
(notes/sampler_bound_B.md) experimentally at scaled-down T'.

Own code throughout (sieve, character groups, conductors, bounds retyped from the statements of
the two notes).  For a modulus q the vector  v[r] = sum of w(p) over odd primes p < T', p = r mod q
is transformed by an FFT over the group (Z/q)^*, which gives N(chi) for every character chi mod q
at once; classes r with gcd(r,q) > 1 contain only primes dividing q, so restricting to units is
exactly the conditioning "p does not divide q".

Families:
  F1  all q in an initial range                       (every nonprincipal chi, primitive or not)
  F2  special moduli: primes near powers of two (below and above T'), prime powers,
      products of many small primes, highly composite moduli
  F3  adversarial imprimitive characters: chi* of small conductor f induced to q = f * (product of
      k primes chosen so that removing them pushes N(chi) away from 0); k from 0 to thousands.
      Here log q is huge but the Lemma-level statements (in terms of f, parity, omega) apply.
  F4  scaling ladder: primes q ~ 2^k, k = 2..: max and rms of b(chi) over chi mod q.

Usage:  python3 r2_attack.py TBITS [--quick]
"""
import sys, math, time
import numpy as np
import mpmath as mp

mp.mp.dps = 30
SQ3 = math.sqrt(3.0)
LOG2 = math.log(2.0)
LOG3 = math.log(3.0)

# ---------------------------------------------------------------- constants of the two notes
# (as printed in the notes; r2_constants.py checks that they are upper roundings)
A_c = (1.1665759, 1.7198688)          # c_0, c_1 of Lemma A
A_cq = 1.7199
B_k3 = {1: (1.0800173, 0.4368767, 0.0126729), 0: (0.8671741, 0.2079680, -0.2328094)}
B_k2 = {1: (1.0921916, 0.0316821), 0: (0.5199200, -0.5820235)}
B_c1, B_c2, B_c3 = 6.0652, 30.1528, 5.9748
cH2 = 1 / (4 * LOG2 ** 2) + 1 / (2 * LOG2 ** 3)
cH0 = 1 / LOG2 + 1 / (2 * LOG2 ** 2) + cH2 / 2

# ---------------------------------------------------------------- elementary number theory
def primes_upto(n):
    sv = np.ones(n + 1, dtype=bool)
    sv[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    return np.nonzero(sv)[0].astype(np.int64)

def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f

def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True

def next_prime(n):
    n += 1
    while not is_prime(n):
        n += 1
    return n

def prim_root(p, e):
    """primitive root modulo p^e, p odd prime"""
    fac = factorize(p - 1)
    g = 2
    while True:
        if all(pow(g, (p - 1) // r, p) != 1 for r in fac):
            break
        g += 1
    if e >= 2 and pow(g, p - 1, p * p) == 1:
        g += p
    return g

def power_table(g, order, mod):
    """pw[k] = g^k mod `mod`, k = 0..order-1 (doubling; needs mod < 2^31)"""
    pw = np.empty(order, dtype=np.int64)
    pw[0] = 1
    n = 1
    gp = g % mod
    while n < order:
        m = min(n, order - n)
        pw[n:n + m] = (pw[:m] * gp) % mod
        n += m
        gp = (gp * gp) % mod
    return pw

def vp(j, p):
    c = 0
    while j % p == 0:
        j //= p
        c += 1
    return c

class Group:
    """(Z/q)^* as a product of cyclic groups; lin[r] = flat index of the unit r (or -1);
       logf, par = log conductor and parity of the character with the same flat index
       (character with index vector j: chi(r) = exp(2 pi i sum_i j_i k_i(r)/n_i))."""
    def __init__(self, q):
        self.q = q
        fac = factorize(q)
        self.fac = fac
        rr = np.arange(q, dtype=np.int64)
        lin = np.zeros(q, dtype=np.int64)
        unit = np.ones(q, dtype=bool)
        dims = []
        comp = []            # per axis-block: (array of log conductor over block dims, parity array)
        for p in sorted(fac):
            e = fac[p]
            P = p ** e
            res = rr % P if P != q else rr
            if p == 2:
                unit &= (res % 2 == 1)
                if e == 1:
                    continue
                j1 = (res % 4 == 3).astype(np.int64)
                if e == 2:
                    lin = lin * 2 + j1
                    dims.append(2)
                    comp.append((np.array([0.0, math.log(4.0)]), np.array([0, 1])))
                    continue
                n2 = 1 << (e - 2)
                pw = power_table(5, n2, P)
                dl = np.full(P, -1, dtype=np.int64)
                dl[pw] = np.arange(n2)
                x = np.where(j1 == 1, (P - res) % P, res)
                j2 = dl[x]
                j2 = np.where(j2 < 0, 0, j2)
                lin = (lin * 2 + j1) * n2 + j2
                dims += [2, n2]
                lc = np.zeros((2, n2))
                lc[1, 0] = math.log(4.0)
                for j in range(1, n2):
                    lc[:, j] = (e - vp(j, 2)) * LOG2
                pa = np.zeros((2, n2), dtype=np.int64)
                pa[1, :] = 1
                comp.append((lc, pa))
            else:
                phi = (p - 1) * p ** (e - 1)
                g = prim_root(p, e)
                pw = power_table(g, phi, P)
                dl = np.full(P, -1, dtype=np.int64)
                dl[pw] = np.arange(phi)
                t = dl[res]
                unit &= (t >= 0)
                lin = lin * phi + np.where(t < 0, 0, t)
                dims.append(phi)
                lc = np.zeros(phi)
                if e == 1:
                    lc[1:] = math.log(p)
                else:
                    for j in range(1, phi):
                        lc[j] = max(1, e - vp(j, p)) * math.log(p)
                comp.append((lc, np.arange(phi) % 2))
        self.dims = dims if dims else [1]
        self.unit = unit
        self.lin = np.where(unit, lin, -1)
        self.phi = int(np.prod(self.dims))
        # conductor and parity of every character, as arrays of shape dims
        nd = len(self.dims)
        logf = np.zeros(self.dims)
        par = np.zeros(self.dims, dtype=np.int64)
        ax = 0
        for lc, pa in comp:
            k = lc.ndim
            shape = [1] * nd
            for i in range(k):
                shape[ax + i] = lc.shape[i]
            logf = logf + lc.reshape(shape)
            par = par + pa.reshape(shape)
            ax += k
        self.logf = logf.ravel()
        self.par = (par % 2).ravel()
        # real characters: 2 j_i = 0 mod n_i on every axis
        real = np.ones(self.dims, dtype=bool)
        for i, n in enumerate(self.dims):
            shape = [1] * nd
            shape[i] = n
            real = real & ((2 * np.arange(n)) % n == 0).reshape(shape)
        self.real = real.ravel()
        self.omega_odd = sum(1 for p in fac if p != 2)      # odd primes dividing q (A's omega if all < T)
        self.omega_2q = self.omega_odd + 1                  # omega(2q) (B's omega)

    def transform(self, v):
        """v: array of length q (class sums).  Returns F with F[j] = sum_r v[r] conj(chi_j(r))."""
        a = np.zeros(self.phi)
        u = self.unit
        a[self.lin[u]] = v[u]
        return np.fft.fftn(a.reshape(self.dims)).ravel()

    def char_values(self, jflat):
        """explicit values chi_j(r), r = 0..q-1 (0 at non-units); for tests and family F3"""
        idx = np.unravel_index(jflat, self.dims)
        lin = self.lin
        ph = np.zeros(self.q)
        rem = lin.copy()
        for i in range(len(self.dims) - 1, -1, -1):
            n = self.dims[i]
            k = rem % n
            rem = rem // n
            ph += idx[i] * k / n
        val = np.exp(2j * np.pi * ph)
        val[~self.unit] = 0
        return val

def smooth_prime(X):
    """smallest prime q >= X such that q-1 is 13-smooth (keeps the FFT of length q-1 cheap)"""
    best = None
    lim = int(1.3 * X)
    def rec(m, primes):
        nonlocal best
        if m >= X - 1 and m % 2 == 0 and (best is None or m + 1 < best) and is_prime(m + 1):
            best = m + 1
        for i, p in enumerate(primes):
            if m * p < lim and (best is None or m * p + 1 < best):
                rec(m * p, primes[i:])
    rec(1, [2, 3, 5, 7, 11, 13])
    return best

class PrimeGroup:
    """lean version of Group for a prime modulus q (index k of g^k; character j: chi(g) = e(j/(q-1)))"""
    def __init__(self, q):
        self.q = q
        self.fac = {q: 1}
        g = prim_root(q, 1)
        self.pw = power_table(g, q - 1, q)
        self.phi = q - 1
        self.omega_odd = 1
        self.omega_2q = 2
    @property
    def logf(self):
        lf = np.full(self.phi, math.log(self.q)); lf[0] = 0.0
        return lf
    @property
    def par(self):
        return np.arange(self.phi) % 2
    @property
    def real(self):
        r = np.zeros(self.phi, dtype=bool); r[0] = True; r[self.phi // 2] = True
        return r
    def transform(self, v):
        return np.fft.fft(v[self.pw])

# ---------------------------------------------------------------- the two bounds at a given T
class Bounds:
    def __init__(self, T, pr):
        self.T = T
        Tm = mp.mpf(T)
        L = mp.log(Tm)
        self.L = float(L)
        T2 = float(T) ** 2
        self.T2 = T2
        # ---- A
        W = lambda u: 3 * (Tm - u) ** 2 - 3 * (Tm - u) + 1
        def cuts(lo, hi):
            pts = [lo]
            k = mp.ceil(lo + mp.mpf("0.001"))
            while k < hi:
                pts.append(k)
                k += 1
            pts.append(hi)
            return pts
        I = mp.quad(lambda t: mp.exp(t / 2) * W(mp.exp(t)) / t, cuts(mp.log(2), L))
        Z0 = mp.quad(lambda t: (mp.exp(t) / t - 1) * (6 * (Tm - mp.exp(t)) - 3) * mp.exp(t), cuts(mp.log(17), mp.log(Tm - 1)))
        P = (mp.mpf("1.25506") * mp.sqrt(Tm) + mp.mpf("3.76518") * Tm ** (mp.mpf(1) / 3) * mp.log(L)) / L
        self.A_I = float(I)
        self.A_Z0 = float(Z0)
        self.A_P = float(P)
        self.A_M = 0.75 * float(I) + 36.05 * T2
        self.A_R = T2 * (3 * float(P) + 3 * math.log(self.L) + 29.7)
        # ---- B
        U = Tm - 2
        l2 = mp.log(2)
        h0 = U * U / l2
        h1 = 2 * U / l2 + U * U / (2 * l2 ** 2)
        h2 = 2 / l2 + 2 * U / l2 ** 2 + U * U * (1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3))
        I1 = mp.quad(lambda t: (Tm - mp.exp(t)) ** 2 * mp.exp(t / 2) / t, cuts(mp.log(2), L))
        J = mp.mpf(15) / 16 * (I1 + mp.sqrt(2) * (2 * h0 + mp.mpf(8) / 3 * h1 + mp.mpf(32) / 15 * h2))
        self.B_J = float(J)
        self.B_Jstar = float(Tm ** mp.mpf(2.5) / L * (1 + mp.mpf(46) / (15 * L) + mp.mpf(6304) / (225 * L ** 2))
                             + 15 / (8 * l2) * Tm ** mp.mpf(2.25) + mp.mpf("13.2233") * Tm * Tm)
        # exact prime power sums
        pp = mp.mpf(0)
        pi2 = mp.mpf(0)
        k = 2
        while 2 ** k <= T:
            # primes with p^k < T  (B) and p^k <= T (A)
            lim = int(round(T ** (1.0 / k))) + 2
            ps = [int(p) for p in pr[pr <= lim]]
            sB = sum((T - p ** k) ** 2 for p in ps if p ** k < T)
            cA = sum(1 for p in ps if p ** k <= T)
            pp += mp.mpf(sB) / k
            pi2 += mp.mpf(cA) / k
            k += 1
        self.B_PP = float(pp)
        self.A_Pi2 = float(pi2)
        self.B_PPstar = float(Tm * Tm * (mp.mpf("1.25506") * mp.sqrt(Tm) / L + Tm ** (mp.mpf(1) / 3) / 3
                                         + Tm ** mp.mpf(0.25) * mp.log(L / (3 * l2))))
        self.B_Den0 = float((Tm - 2) * (Tm * Tm - Tm - 816) / L)
        self.B_V = (cH0 * LOG2 + math.log(self.L / LOG2), cH0)       # V_0, V_1

    # Lemma A, (2.1): conductor f, parity a, omega = number of odd primes < T dividing q
    def A_lemma(self, logf, par, omega):
        C = logf / SQ3 + np.where(par == 1, A_c[1], A_c[0])
        den = self.A_Z0 - 3 * omega * self.T2
        return np.where(den > 0, (C * self.A_M + self.A_R + 3 * omega * self.T2) / np.where(den > 0, den, 1.0), np.inf)

    # Lemma A, (2.2): q and omega only
    def A_q(self, logq, omega):
        C = logq / SQ3 + A_cq
        den = self.A_Z0 - 3 * omega * self.T2
        return (C * self.A_M + self.A_R + 3 * omega * self.T2) / den if den > 0 else float("inf")

    # Lemma B: conductor f, parity a, omega = omega(2q); J = integral, PP exact (or the closed forms)
    def B_lemma(self, logf, par, omega, closed=False):
        k3o, k3e = B_k3[1], B_k3[0]
        k2o, k2e = B_k2[1], B_k2[0]
        odd = (par == 1)
        A3 = np.minimum(np.minimum(logf / 5 + np.where(odd, k3o[0], k3e[0]), 4 * logf / 15 + np.where(odd, k3o[1], k3e[1])),
                        2 * logf / 5 + np.where(odd, k3o[2], k3e[2]))
        A2 = np.minimum(2 * logf / 3 + np.where(odd, k2o[0], k2e[0]), logf + np.where(odd, k2o[1], k2e[1]))
        V = np.where(odd, self.B_V[1], self.B_V[0])
        J = self.B_Jstar if closed else self.B_J
        PP = self.B_PPstar if closed else self.B_PP
        num = 6 * A3 * J + 3 * PP + self.T2 * (B_c1 * A3 + B_c2 * A2 + B_c3 + 3 * V + 3 * omega + 0.75)
        den = self.B_Den0 - 3 * omega * self.T2
        return np.where(den > 0, num / np.where(den > 0, den, 1.0), np.inf)

    # Corollary B1: q and T only
    def B_q(self, logq, closed=False):
        om = 1 + logq / LOG3
        r = self.B_lemma(np.array([logq]), np.array([1]), om, closed)
        # V_0 instead of V_1 (Corollary B1 uses V_0)
        r = r + 3 * (self.B_V[0] - self.B_V[1]) * self.T2 / (self.B_Den0 - 3 * om * self.T2)
        return float(r[0])

# ---------------------------------------------------------------- helpers
def exact_sum(a):
    """exact sum of an int64 array with entries < 2^50 (python int)"""
    idx = np.arange(0, len(a), 4096)
    return sum(int(x) for x in np.add.reduceat(a, idx))

class Stat:
    def __init__(self, name):
        self.name = name
        self.best = (-1.0, None)
    def upd(self, ratio, info):
        if ratio > self.best[0]:
            self.best = (ratio, info)
    def __str__(self):
        return "%-58s %.4f  at %s" % (self.name, self.best[0], self.best[1])

def selftest(T, podd, wf):
    """(a) the multiset {|N(chi)|} from the FFT equals the eigenvalue moduli of the regular
           representation matrix M[s,t] = v[t s^-1] (no characters used);
       (b) explicit character values are multiplicative; conductor and parity agree with the definitions;
       (c) FFT output equals the direct sum with the explicit character values."""
    for q in list(range(3, 61)) + [63, 64, 72, 75, 81, 96, 105, 120, 125, 128, 135, 144]:
        G = Group(q)
        v = np.bincount(podd % q, weights=wf, minlength=q)
        F = G.transform(v)
        units = [r for r in range(q) if math.gcd(r, q) == 1]
        assert len(units) == G.phi
        if is_prime(q) and q > 3:
            G2 = PrimeGroup(q)                       # the lean path used for large prime moduli
            assert np.allclose(G2.transform(v), F, rtol=1e-12, atol=1e-9 * abs(F[0]))
            assert np.array_equal(G2.par, G.par) and np.allclose(G2.logf, G.logf) and np.array_equal(G2.real, G.real)
        if q <= 60:
            inv = {r: pow(r, -1, q) for r in units}
            Mx = np.array([[v[(t * inv[s]) % q] for t in units] for s in units])
            ev = np.sort(np.abs(np.linalg.eigvals(Mx)))
            assert np.allclose(ev, np.sort(np.abs(F)), rtol=1e-9, atol=1e-9 * abs(F[0])), q
        divs = [d for d in range(1, q + 1) if q % d == 0]
        nprim = 0
        for j in range(G.phi):
            ch = G.char_values(j)
            # multiplicativity on a few pairs
            for (x, y) in [(units[1 % len(units)], units[-1]), (units[len(units) // 2], units[len(units) // 3])]:
                assert abs(ch[(x * y) % q] - ch[x] * ch[y]) < 1e-9
            cond = next(d for d in divs if all(abs(ch[r] - 1) < 1e-9 for r in units if (r - 1) % d == 0))
            assert abs(math.exp(G.logf[j]) - cond) < 1e-6, (q, j, cond, math.exp(G.logf[j]))
            assert abs(ch[q - 1] - (-1) ** int(G.par[j])) < 1e-9, (q, j)
            assert abs(F[j] - np.sum(np.conj(ch) * v)) < 1e-9 * abs(F[0]), (q, j)
            nprim += (cond == q)
        # number of primitive characters: multiplicative, p-2 for p, p^(e-2)(p-1)^2 for p^e (e >= 2)
        exp = 1
        for p, e in G.fac.items():
            exp *= (p - 2) if e == 1 else p ** (e - 2) * (p - 1) ** 2
        assert nprim == exp, (q, nprim, exp)
    return True

# ---------------------------------------------------------------- main
def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    if sys.argv[1].startswith("T="):          # any integer T >= 2^16 (the lemmas are stated for every such T)
        T = int(sys.argv[1][2:])
        tb = T.bit_length() - 1
        print("NOTE: T' = %d is not a power of two; in the lines below 'T'=2^%d' is only a label (floor of log2 T')" % (T, tb))
    else:
        tb = int(sys.argv[1])
        T = 1 << tb
    pr = primes_upto(T - 1)
    podd = pr[1:]
    d = T - podd
    w = 3 * d * d - 3 * d + 1
    wf = w.astype(np.float64)
    Z = exact_sum(w)
    Zf = float(Z)
    B = Bounds(T, pr)
    sqT = math.sqrt(T)
    print("=" * 110)
    print("T' = %s: %d odd primes; Z = sum w(p) = %.9e" % (("2^%d" % tb) if T == (1 << tb) else ("%d (%s)" % (T, "prime" if is_prime(T) else "composite")), len(podd), Zf))
    print("   A: I L/T^2.5 = %.6f, Z0/Z = %.6f, Pi_2 = %.3f <= P = %.3f;   B: J/(T^2.5/L) = %.6f (J* %.6f), PP/T^2 = %.4f (PP* %.4f), Den0/D0 = %.6f"
          % (B.A_I * B.L / T ** 2.5, B.A_Z0 / Zf, B.A_Pi2, B.A_P, B.B_J * B.L / T ** 2.5, B.B_Jstar * B.L / T ** 2.5,
             B.B_PP / B.T2, B.B_PPstar / B.T2, B.B_Den0 / (Zf + float(3 * (T - 2) ** 2 - 3 * (T - 2) + 1))))
    assert B.A_Z0 <= Zf and B.A_Pi2 <= B.A_P and B.B_PP <= B.B_PPstar and B.B_J <= B.B_Jstar
    assert B.B_Den0 <= Zf + float(3 * (T - 2) ** 2 - 3 * (T - 2) + 1)
    # Rosser-Schoenfeld (3.5), (3.6) for all real 17 <= x < T (sup of x/log x on [n,n+1) is at n+1)
    n = np.arange(0, T, dtype=np.int64)
    pic = np.zeros(T, dtype=np.int64)
    pic[pr] = 1
    pic = np.cumsum(pic)
    xs = np.arange(17, T - 1, dtype=np.float64)
    ok35 = bool(np.all(pic[17:T - 1] > (xs + 1) / np.log(xs + 1)))
    ok36 = bool(np.all(pic[2:T] < 1.25506 * n[2:T] / np.log(n[2:T])))
    print("   Rosser-Schoenfeld: pi(x) > x/log x for all real 17 <= x < T': %s;  pi(n) < 1.25506 n/log n for 2 <= n < T': %s" % (ok35, ok36))
    del n, pic, xs
    if tb <= 20:
        selftest(T, podd, wf)
        print("   self-test of the character machinery (eigenvalues of the regular representation, definitions of conductor and parity): ok")

    S = {k: Stat(k) for k in ("A  Lemma A (2.1): f, a, omega",
                              "A  (2.2): q, omega",
                              "B  Lemma B: f, a, omega(2q), J integral, PP exact",
                              "B  Corollary B1: q only (J integral, PP exact)",
                              "B  Corollary B1 with closed forms J*, PP*")}
    Sprim = Stat("A (2.1), imprimitive characters only")
    SprimB = Stat("B Lemma, imprimitive characters only")
    SrealA = Stat("A (2.1), real characters only")
    SrealB = Stat("B Lemma, real characters only")
    nchar = [0, 0]
    ladder = []

    def do_modulus(q, record_ladder=False):
        G = PrimeGroup(q) if (q > 3000 and is_prime(q)) else Group(q)
        v = np.bincount(podd % q, weights=wf, minlength=q)
        F = G.transform(v)
        D = F[0].real
        b = np.abs(F[1:]) / D
        del F
        logf = G.logf[1:]
        par = G.par[1:]
        rl = G.real[1:]
        lq = math.log(q)
        omA = sum(1 for p in G.fac if p != 2 and p < T)
        omB = G.omega_2q
        bA = B.A_lemma(logf, par, omA)
        bB = B.B_lemma(logf, par, omB)
        nchar[0] += len(b)
        imp = logf < lq - 1e-9
        nchar[1] += int(imp.sum())
        i = int(np.argmax(b / bA))
        S["A  Lemma A (2.1): f, a, omega"].upd(b[i] / bA[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bA[i]))
        i = int(np.argmax(b / bB))
        S["B  Lemma B: f, a, omega(2q), J integral, PP exact"].upd(b[i] / bB[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bB[i]))
        if rl.any():
            r = np.where(rl, b / bA, -1)
            i = int(np.argmax(r))
            SrealA.upd(r[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bA[i]))
            r = np.where(rl, b / bB, -1)
            i = int(np.argmax(r))
            SrealB.upd(r[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bB[i]))
        if imp.any():
            r = np.where(imp, b / bA, -1)
            i = int(np.argmax(r))
            Sprim.upd(r[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bA[i]))
            r = np.where(imp, b / bB, -1)
            i = int(np.argmax(r))
            SprimB.upd(r[i], "q=%d f=%d a=%d b=%.6e bound=%.6e" % (q, round(math.exp(logf[i])), par[i], b[i], bB[i]))
        bm = float(b.max())
        aq = B.A_q(lq, omA)
        bq = B.B_q(lq)
        bqc = B.B_q(lq, closed=True)
        S["A  (2.2): q, omega"].upd(bm / aq, "q=%d max b=%.6e bound=%.6e" % (q, bm, aq))
        S["B  Corollary B1: q only (J integral, PP exact)"].upd(bm / bq, "q=%d max b=%.6e bound=%.6e" % (q, bm, bq))
        S["B  Corollary B1 with closed forms J*, PP*"].upd(bm / bqc, "q=%d max b=%.6e bound=%.6e" % (q, bm, bqc))
        if record_ladder:
            ladder.append((q, lq, bm, float(np.sqrt(np.mean(b * b))), aq, bq, float((b / bA).max()), float((b / bB).max())))
        return bm

    # ---- F1
    Q1 = {16: 6000, 17: 5000, 18: 5000, 19: 4000, 20: 4000, 21: 3000, 22: 2500, 23: 2000, 24: 1500}.get(tb, 300)
    if T != (1 << tb):
        Q1 = min(Q1, 1500)
    if quick:
        Q1 = min(Q1, 200)
    for q in range(3, Q1 + 1):
        do_modulus(q)
    print("   F1: all q in [3,%d]: %d nonprincipal characters (%d imprimitive)   [%.0fs]" % (Q1, nchar[0], nchar[1], time.time() - t0))
    for k in S:
        print("       max true/bound  " + str(S[k]))
    print("       max true/bound  " + str(Sprim))
    print("       max true/bound  " + str(SprimB))
    print("       max true/bound  " + str(SrealA))
    print("       max true/bound  " + str(SrealB))
    sys.stdout.flush()

    # ---- F2
    special = []
    for k in range(10, 24 if not quick else 19):
        special.append(next_prime(1 << k))
    special += [3 ** 7, 3 ** 9, 3 ** 11, 3 ** 13, 5 ** 5, 5 ** 7, 5 ** 9, 7 ** 5, 7 ** 7, 11 ** 4, 11 ** 6, 13 ** 5, 17 ** 4, 101 ** 2, 101 ** 3,
                1009 ** 2, 2 ** 12, 2 ** 15, 2 ** 18, 2 ** 20, 2 ** 22,
                2 * 3 * 5 * 7 * 11, 3 * 5 * 7 * 11 * 13, 2 * 3 * 5 * 7 * 11 * 13, 3 * 5 * 7 * 11 * 13 * 17, 2 * 3 * 5 * 7 * 11 * 13 * 17,
                3 * 5 * 7 * 11 * 13 * 17 * 19, 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19,
                2 ** 5 * 3 ** 3 * 5 ** 2, 2 ** 6 * 3 ** 4 * 5 ** 2 * 7, 2 ** 4 * 3 ** 2 * 5 * 7 * 11 * 13, 3 ** 3 * 5 ** 2 * 7 * 11 * 13,
                4 * 1009, 8 * 10007, 3 * 100003, 5 * 7 * 100003, 1000003, 2000003, 4000037, 999983 * 3, 1299709, 1299721]
    if quick:
        special = [m for m in special if m < 600000]
    special = sorted(set(special))
    n0 = nchar[0]
    for q in special:
        do_modulus(q)
    print("   F2: %d special moduli between %d and %d: %d more characters   [%.0fs]" % (len(special), special[0], special[-1], nchar[0] - n0, time.time() - t0))
    for k in S:
        print("       max true/bound  " + str(S[k]))
    print("       max true/bound  " + str(Sprim))
    print("       max true/bound  " + str(SprimB))
    print("       max true/bound  " + str(SrealA))
    print("       max true/bound  " + str(SrealB))
    sys.stdout.flush()

    # ---- F4 ladder (run before F3; primes q ~ 2^k)
    kmax = 24 if not quick else 18
    for k in range(2, kmax + 1):
        q = next_prime(1 << k) if k <= 12 else smooth_prime(1 << k)
        do_modulus(q, record_ladder=True)
    for q in ([smooth_prime(3 << (k - 1)) for k in range(tb - 3, min(tb + 4, 24))] if not quick else []):
        do_modulus(q, record_ladder=True)                 # extra moduli around T'
    ladder.sort()
    print("   F4: scaling ladder, primes q near 2^k and 3*2^(k-1) with smooth q-1 (all nonprincipal characters mod q)   [%.0fs]" % (time.time() - t0))
    print("       %10s %8s %12s %12s %10s %10s %9s %9s | %9s %9s" % ("q", "log q", "max b", "rms b", "max*sqrtT", "rms*sqrtT", "A(2.2)", "B1", "max/A2.1", "max/B"))
    for (q, lq, bm, br, aq, bq, ra, rb) in ladder:
        print("       %10d %8.3f %12.5e %12.5e %10.4f %10.4f %9.2e %9.2e | %9.4f %9.4f" % (q, lq, bm, br, bm * sqT, br * sqT, aq, bq, ra, rb))
    print("       random-phase model for q >> T': rms*sqrtT ~ %.3f ; max*sqrtT ~ rms*sqrt(log q)"
          % (math.sqrt(float(np.sum(wf * wf))) / Zf * sqT))
    for k in S:
        print("       max true/bound  " + str(S[k]))
    sys.stdout.flush()

    # ---- F3 adversarial imprimitive characters
    print("   F3: chi* of conductor f induced to q = f * (k further primes), the k primes chosen among those with chi*(p) = -N*/|N*| direction")
    S3A = Stat("A Lemma (2.1), family F3")
    S3B = Stat("B Lemma, family F3")
    S3A_small = Stat("A Lemma (2.1), family F3, restricted to bound <= 3*bound(k=0)")
    S3B_small = Stat("B Lemma, family F3, restricted to bound <= 3*bound(k=0)")
    for f in (3, 4, 5, 7, 8, 11, 12, 13, 15, 16, 24, 29, 60, 101, 163, 1009):
        G = Group(f)
        res = podd % f
        ffac = factorize(f)
        Wf_removed = sum(int(3 * (T - p) ** 2 - 3 * (T - p) + 1) for p in ffac if p != 2 and p < T)
        om_f_odd = sum(1 for p in ffac if p != 2)
        om_2f = om_f_odd + 1
        for j in range(1, G.phi):
            if abs(G.logf[j] - math.log(f)) > 1e-9:
                continue                                    # primitive characters mod f only
            if f > 30 and j not in (1, G.phi // 2, G.phi - 2):
                continue
            ch = G.char_values(j)
            cv = ch[res]
            Nstar = np.sum(cv * wf)
            if abs(Nstar) == 0:
                continue
            u = Nstar / abs(Nstar)
            score = np.real(-cv * np.conj(u))                # removing p adds  -chi(p) W(p)  to N
            smax = score.max()
            sel = np.nonzero(score > smax - 1e-9)[0]         # one value of chi*(p), smallest primes first
            if len(sel) == 0:
                continue
            vstar = cv[sel[0]]
            cs = np.concatenate(([0.0], np.cumsum(wf[sel])))
            k = np.arange(len(cs))
            Dk = Zf - Wf_removed - cs
            Nk = np.abs(Nstar - vstar * cs)
            bk = Nk / Dk
            par = np.full(len(cs), G.par[j])
            lf = np.full(len(cs), math.log(f))
            bA = B.A_lemma(lf, par, k + om_f_odd)
            bB = B.B_lemma(lf, par, k + om_2f)
            for (st, sts, bb) in ((S3A, S3A_small, bA), (S3B, S3B_small, bB)):
                r = np.where(np.isfinite(bb), bk / bb, 0)
                i = int(np.argmax(r))
                st.upd(r[i], "T'=2^%d f=%d a=%d k=%d (largest removed prime %d) b=%.5e bound=%.5e" % (tb, f, G.par[j], i, podd[sel[i - 1]] if i else 0, bk[i], bb[i]))
                r2 = np.where(bb <= 3 * bb[0], r, 0)
                i = int(np.argmax(r2))
                sts.upd(r2[i], "T'=2^%d f=%d a=%d k=%d (largest removed prime %d) b=%.5e bound=%.5e" % (tb, f, G.par[j], i, podd[sel[i - 1]] if i else 0, bk[i], bb[i]))
    for st in (S3A, S3A_small, S3B, S3B_small):
        print("       max true/bound  " + str(st))
    print("   total: %d nonprincipal characters in F1, F2, F4 (%d imprimitive); time %.0fs" % (nchar[0], nchar[1], time.time() - t0))
    worst = max([S[k].best[0] for k in S] + [Sprim.best[0], SprimB.best[0], SrealA.best[0], SrealB.best[0], S3A.best[0], S3B.best[0]])
    print("   SUMMARY T'=2^%d | F1+F2+F4: A(2.1) %.4f, A(2.2) %.4f, B lemma %.4f, B1 %.4f, B1 closed %.4f | F3: A(2.1) %.4f, B lemma %.4f"
          % (tb, S["A  Lemma A (2.1): f, a, omega"].best[0], S["A  (2.2): q, omega"].best[0],
             S["B  Lemma B: f, a, omega(2q), J integral, PP exact"].best[0], S["B  Corollary B1: q only (J integral, PP exact)"].best[0],
             S["B  Corollary B1 with closed forms J*, PP*"].best[0], S3A.best[0], S3B.best[0]))
    print("   LARGEST RATIO true/bound at T'=2^%d over all families and all five forms of the bounds: %.4f  -> %s"
          % (tb, worst, "no violation" if worst < 1 else "VIOLATION"))
    sys.stdout.flush()

if __name__ == "__main__":
    main()
