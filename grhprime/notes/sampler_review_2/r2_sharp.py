#!/usr/bin/env python3
"""
Referee 2, script 3.

Part 1 (calculus identities with real arithmetic data, T = 2^16): the two devices that remove log p,
  A (4.4):      N_Lambda = g(T) psi(T,chi) - g'(T) psi_1(T,chi) + int_2^T psi_1(u,chi) g''(u) du
  B Lemma 3.1:  S_Lambda = Psi_2(T,chi)/log T + int_2^T Psi_2(x,chi) g_B(x) dx ,  g_B = -(1/2) h'''
are compared with the directly computed sums (Gauss-Legendre on every unit interval), and the moments of
Lemma 3.2 with quadrature.

Part 2 (sharper statements implied by the same proofs, prime moduli q, every nonprincipal character):
  level 2: the majorant -zeta'/zeta(sigma) for |Re L'/L(sigma,chi)| is replaced by the exact value
           (A: Proposition 7, inequality (4.6); B: Lemma 5.1 without its last inequality);
  level 3: in addition the true denominator D, the exact prime-power sum and exact boundary terms.
If one of the two proofs had an error hidden by the slack of the majorant, these levels would show it.
L'/L(sigma,chi) for all chi mod q comes from Hurwitz zeta values and one FFT.

Usage: python3 r2_sharp.py TBITS
"""
import sys, math, time
import numpy as np
import mpmath as mp
from scipy import special

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from r2_attack import primes_upto, prim_root, power_table, smooth_prime, next_prime, exact_sum, Bounds, cH0, cH2, B_c1, B_c2, B_c3

LOG2 = math.log(2.0)
SQ3 = math.sqrt(3.0)
S0 = (1 + SQ3) / 2
ELL = 0.5699609930945328
cH1 = 1 / (2 * LOG2 ** 2) + cH2
BERN = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510]

def hurwitz(s, a, N=14):
    """zeta(s,a) and d/ds zeta(s,a) for real s > 1 and an array a in (0,1]  (Euler-Maclaurin, complex step)"""
    h = 1e-30
    z = complex(s, h)
    tot = np.zeros(a.shape, dtype=np.complex128)
    for n in range(N):
        tot += np.exp(-z * np.log(n + a))
    x = N + a
    lx = np.log(x)
    tot += np.exp((1 - z) * lx) / (z - 1) + 0.5 * np.exp(-z * lx)
    poch = z                                    # z (z+1) ... (z+2k-2)
    fact = 2.0
    for k in range(1, len(BERN) + 1):
        tot += BERN[k - 1] / fact * poch * np.exp((-z - 2 * k + 1) * lx)
        poch = poch * (z + 2 * k - 1) * (z + 2 * k)
        fact = fact * (2 * k + 1) * (2 * k + 2)
    return tot.real, tot.imag / h

def part1():
    print("PART 1. the two log-removal identities with real data, T = 2^16")
    T = 1 << 16
    pr = primes_upto(T)
    # von Mangoldt * chi on integers 0..T, for a few characters
    lam = np.zeros(T + 1)
    for p in pr:
        pk = int(p)
        while pk <= T:
            lam[pk] = math.log(p)
            pk *= int(p)
    n = np.arange(T + 1, dtype=np.float64)
    Tf = float(T); L = math.log(Tf)
    xg, wg = np.polynomial.legendre.leggauss(8)
    xg = 0.5 * (xg + 1); wg = 0.5 * wg
    W = lambda u: 3 * (Tf - u) ** 2 - 3 * (Tf - u) + 1
    dW = lambda u: 3 - 6 * (Tf - u)
    gA = lambda u: W(u) / np.log(u)
    d1gA = lambda u: dW(u) / np.log(u) - W(u) / (u * np.log(u) ** 2)
    d2gA = lambda u: 6 / np.log(u) - 2 * dW(u) / (u * np.log(u) ** 2) + W(u) * (np.log(u) + 2) / (u * u * np.log(u) ** 3)
    def gB(x):
        l = np.log(x)
        return ((Tf - x) ** 2 * (1 / (x ** 3 * l ** 2) + 3 / (x ** 3 * l ** 3) + 3 / (x ** 3 * l ** 4))
                + 3 * (Tf - x) * (1 / (x ** 2 * l ** 2) + 2 / (x ** 2 * l ** 3)) + 3 / (x * l ** 2))
    # cubic character mod 7: 3 is a primitive root, chi(3) = e(1/3)
    tab7 = np.zeros(7, dtype=complex)
    for k in range(6):
        tab7[pow(3, k, 7)] = np.exp(2j * np.pi * k / 3)
    clist = [("chi_-3 (odd, real)", np.array([0, 1, -1], dtype=complex)[np.arange(T + 1) % 3]),
             ("chi mod 5, chi(2)=i (odd, complex)", np.array([0, 1, 1j, -1j, -1], dtype=complex)[np.arange(T + 1) % 5]),
             ("chi_5 (even, real)", np.array([0, 1, -1, -1, 1], dtype=complex)[np.arange(T + 1) % 5]),
             ("cubic chi mod 7 (even, complex)", tab7[np.arange(T + 1) % 7])]
    ok = True
    for name, ch in clist:
        c = lam * ch
        psi = np.cumsum(c)                          # psi(n)
        psi1 = n * psi - np.cumsum(c * n)           # psi_1(n) = sum_{m<=n} c(m)(n-m)
        Psi2 = n * n * psi - 2 * n * np.cumsum(c * n) + np.cumsum(c * n * n)
        with np.errstate(divide="ignore", invalid="ignore"):
            NL = np.sum(np.where(n >= 2, c * W(n) / np.log(np.maximum(n, 2)), 0))                     # 2 <= m <= T
            SL = np.sum(np.where((n >= 2) & (n < T), c * (Tf - n) ** 2 / np.log(np.maximum(n, 2)), 0))  # 2 <= n < T
        m = np.arange(2, T, dtype=np.float64)[:, None]
        u = m + xg[None, :]
        im = np.arange(2, T)
        intA = np.sum((psi1[im][:, None] + psi[im][:, None] * (u - m)) * d2gA(u) * wg[None, :])
        rhsA = gA(Tf) * psi[T] - d1gA(Tf) * psi1[T] + intA
        intB = np.sum((Psi2[im][:, None] + 2 * psi1[im][:, None] * (u - m) + psi[im][:, None] * (u - m) ** 2) * gB(u) * wg[None, :])
        rhsB = Psi2[T] / L + intB
        eA = abs(NL - rhsA) / abs(NL); eB = abs(SL - rhsB) / abs(SL)
        ok &= eA < 1e-9 and eB < 1e-9
        print("   %-36s A (4.4): N_Lambda/T^2 = %+.6f%+.6fi, rel.err %.1e;   B Lemma 3.1: S_Lambda/T^2 = %+.6f%+.6fi, rel.err %.1e"
              % (name, (NL / Tf ** 2).real, (NL / Tf ** 2).imag, eA, (SL / Tf ** 2).real, (SL / Tf ** 2).imag, eB))
    # moments of nu_T (Lemma 3.2) and the signs/boundary values of g (A, 4.3)
    mp.mp.dps = 30
    Tm = mp.mpf(T); lam_ = mp.log(Tm); l2 = mp.log(2); Uu = Tm - 2
    def gBm(x):
        l = mp.log(x)
        return ((Tm - x) ** 2 * (1 / (x ** 3 * l ** 2) + 3 / (x ** 3 * l ** 3) + 3 / (x ** 3 * l ** 4))
                + 3 * (Tm - x) * (1 / (x ** 2 * l ** 2) + 2 / (x ** 2 * l ** 3)) + 3 / (x * l ** 2))
    pts = [mp.mpf(2)] + [mp.mpf(2) ** k for k in range(2, 17)]
    h0 = Uu * Uu / l2; h1 = 2 * Uu / l2 + Uu * Uu / (2 * l2 ** 2); h2 = 2 / l2 + 2 * Uu / l2 ** 2 + Uu * Uu * (1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3))
    m0 = 1 / lam_ + mp.quad(gBm, pts)
    m1 = (Tm - 1) / lam_ + mp.quad(lambda x: (x - 1) * gBm(x), pts)
    m2 = (Tm - 1) ** 2 / lam_ + mp.quad(lambda x: (x - 1) ** 2 * gBm(x), pts)
    e = max(abs(m0 / (h2 / 2) - 1), abs(m1 / ((h1 + h2) / 2) - 1), abs(m2 / (h0 + h1 + h2 / 2) - 1))
    ok &= e < 1e-20
    print("   moments of nu_T (B Lemma 3.2): total mass, int (x-1), int (x-1)^2 against h''(2)/2, (|h'(2)|+h''(2))/2, h(2)+|h'(2)|+h''(2)/2: max rel.err %.1e"
          % float(e))
    print("      H(1)/T^2 = %.6f <= cH0 = %.6f;  |H'(1)|/T^2 = %.6f <= cH1 = %.6f;  h''(2)/T^2 = %.6f <= cH2 = %.6f"
          % (float((h0 + h1 + h2 / 2) / Tm ** 2), cH0, float((h1 + h2) / Tm ** 2), cH1, float(h2 / Tm ** 2), cH2))
    uu = np.linspace(2, Tf, 2000001)
    print("   A 4.3: min of g'' on [2,T] = %.3e (> 0), g(T) L = %.6f (=1), g'(T) L = %.6f (< 3)" % (d2gA(uu).min(), gA(Tf) * L, d1gA(Tf) * L))
    ok &= d2gA(uu).min() > 0
    print("   part 1:", "ok" if ok else "FAIL")
    return ok

def part2(tb):
    t0 = time.time()
    T = 1 << tb
    pr = primes_upto(T - 1)
    podd = pr[1:]
    d = T - podd
    w = 3 * d * d - 3 * d + 1
    wf = w.astype(np.float64)
    Z = float(exact_sum(w))
    B = Bounds(T, pr)
    Tf = float(T); L = B.L; T2 = B.T2
    print("PART 2. T' = 2^%d: sharper forms of both lemmas, prime moduli" % tb)
    # exact pieces for level 3
    # A: (4.12) pieces
    W = lambda u: 3 * (Tf - u) ** 2 - 3 * (Tf - u) + 1
    g2 = W(2.0) / LOG2
    mg1_2 = (6 * (Tf - 2) - 3) / LOG2 + W(2.0) / (2 * LOG2 ** 2)          # -g'(2)
    g1T = 3 / L - 1 / (Tf * L * L)
    I0 = float(mp.quad(lambda t: (3 * (mp.mpf(T) - mp.exp(t)) ** 2 - 3 * (mp.mpf(T) - mp.exp(t)) + 1) / t, [mp.log(2)] + list(range(1, int(L) + 1)) + [mp.log(T)]))
    # prime powers with weights W (A) and (T-n)^2 (B), by prime
    ppA = {}; ppB = {}
    k = 2
    while 2 ** k <= T:
        lim = int(round(T ** (1.0 / k))) + 2
        for p in pr[pr <= lim]:
            p = int(p)
            if p ** k <= T:
                ppA[p] = ppA.get(p, 0.0) + W(float(p ** k)) / k
            if p ** k < T:
                ppB[p] = ppB.get(p, 0.0) + (T - p ** k) ** 2 / k
        k += 1
    ppA_tot = sum(ppA.values()); ppB_tot = sum(ppB.values())
    Tprime = 1.0 if all(T % int(p) for p in pr[pr <= int(T ** 0.5) + 1]) else 0.0
    sum_r = float(np.sum(3 * d - 1))                                       # sum of r(p) over odd primes < T
    Uu = Tf - 2
    h0 = Uu * Uu / LOG2; h1 = 2 * Uu / LOG2 + Uu * Uu / (2 * LOG2 ** 2); h2 = 2 / LOG2 + 2 * Uu / LOG2 ** 2 + Uu * Uu * cH2
    H1 = h0 + h1 + h2 / 2; dH1 = h1 + h2
    qs = [5, 7, 11, 13, 17, 29, 37, 67, 101, 131, 257, 521, 1031, 2053, 4099] + [smooth_prime(1 << k) for k in range(13, 22)] \
         + [smooth_prime(3 << (k - 1)) for k in range(14, 22)]
    qs = sorted(set(qs))
    best = {"A2": (0, None), "A3": (0, None), "B2": (0, None), "B3": (0, None), "A1": (0, None), "B1": (0, None)}
    nch = 0
    rows = []
    for q in qs:
        g = prim_root(q, 1)
        pw = power_table(g, q - 1, q)
        v = np.bincount(podd % q, weights=wf, minlength=q)
        F = np.fft.fft(v[pw])
        D = F[0].real
        b = np.abs(F[1:]) / D
        par = (np.arange(1, q - 1) % 2)
        a_arr = pw.astype(np.float64) / q
        G = {}
        LD2 = None
        for sig in (1.25, S0, 1.5, 2.0):
            hz, dhz = hurwitz(sig, a_arr)
            Ls = np.fft.fft(hz)[1:]
            dLs = np.fft.fft(dhz)[1:]
            ld = -math.log(q) + dLs / Ls
            assert np.all(np.abs(ld.real) <= {1.25: 3.4666545, S0: 2.2172076, 1.5: 1.5052354, 2.0: 0.5699610}[sig] + 1e-9), (q, sig)
            G[sig] = 0.5 * math.log(q / math.pi) + 0.5 * special.digamma((sig + par) / 2) + ld.real
            if sig == 2.0:
                LD2 = np.abs(ld)
        for sig in G:
            assert np.all(G[sig] > 0), (q, sig)       # = sum of Re 1/(sigma-rho) > 0
        omA = 1 if q < T else 0
        omB = 2
        lq = math.log(q)
        # level 1 (the lemmas as stated)
        bA1 = B.A_lemma(np.full(q - 2, lq), par, omA)
        bB1 = B.B_lemma(np.full(q - 2, lq), par, omB)
        # level 2
        C2 = (2 / SQ3) * G[S0]
        bA2 = (C2 * B.A_M + B.A_R + 3 * omA * T2) / (B.A_Z0 - 3 * omA * T2)
        A3 = np.minimum(np.minimum(0.4 * G[1.25], 8 / 15 * G[1.5]), 0.8 * G[2.0])
        A2 = np.minimum(4 / 3 * G[1.5], 2 * G[2.0])
        V = np.where(par == 1, B.B_V[1], B.B_V[0])
        bB2 = (6 * A3 * B.B_J + 3 * B.B_PP + T2 * (B_c1 * A3 + B_c2 * A2 + B_c3 + 3 * V + 3 * omB + 0.75)) / (B.B_Den0 - 3 * omB * T2)
        # level 3
        PhiT = C2 * (Tf ** 1.5 + 2 * Tf - 1) + Tf * L + (1 + ELL) * (Tf - 1) + LOG2
        Phi2 = C2 * (2 * math.sqrt(2) + 3) + 3 * LOG2 + 1 + ELL
        dPhi2 = C2 * (1.5 * math.sqrt(2) + 2) + LOG2 + 2 + ELL
        NLb = Tf + 2 * g1T * PhiT + Phi2 * mg1_2 + dPhi2 * g2 + 0.75 * C2 * B.A_I + I0            # (4.12)
        numA3 = NLb + W(2.0) + Tprime + (ppA_tot - ppA.get(q, 0.0))
        bA3 = numA3 / D
        SLb = 2 * A3 * (B.B_J + h2 / 2) + A2 * (dH1 + 2 * H1) + LD2 * H1 + V * T2                  # (6.1) and the bound for the trivial zeros
        rq = (3 * (T - q) - 1) if q < T else 0.0
        numB3 = 3 * SLb + 3 * (ppB_tot - ppB.get(q, 0.0)) + 3 * (Tf - 2) ** 2 + (sum_r - rq)
        bB3 = numB3 / D
        nch += len(b)
        for key, bb in (("A1", bA1), ("B1", bB1), ("A2", bA2), ("A3", bA3), ("B2", bB2), ("B3", bB3)):
            r = b / bb
            i = int(np.argmax(r))
            if r[i] > best[key][0]:
                best[key] = (float(r[i]), "q=%d a=%d b=%.5e bound=%.5e" % (q, par[i], b[i], bb[i]))
        rows.append((q, lq, float((b / bA1).max()), float((b / bA2).max()), float((b / bA3).max()),
                     float((b / bB1).max()), float((b / bB2).max()), float((b / bB3).max()),
                     float(np.mean(A3 / (lq / 5 + np.where(par == 1, 1.0800173, 0.8671741))))))
    print("   %9s %7s | %8s %8s %8s | %8s %8s %8s | %s" % ("q", "log q", "A lvl1", "A lvl2", "A lvl3", "B lvl1", "B lvl2", "B lvl3", "mean sharp A_3 / uniform A_3(5/4)"))
    for r in rows:
        print("   %9d %7.3f | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f | %.3f" % r)
    print("   %d characters; largest ratios true/bound:" % nch)
    for key, name in (("A1", "A level 1 (Lemma A (2.1))"), ("A2", "A level 2 (exact Re L'/L(sigma_0))"), ("A3", "A level 3 (also true D, exact prime powers and boundary terms)"),
                      ("B1", "B level 1 (Lemma B)"), ("B2", "B level 2 (exact Re L'/L at 5/4, 3/2, 2)"), ("B3", "B level 3 (also true D, exact prime powers, exact H(1), H'(1), h''(2))")):
        print("      %-70s %.4f  at %s" % (name, best[key][0], best[key][1]))
    worst = max(v[0] for v in best.values())
    print("   part 2, T'=2^%d: largest ratio %.4f -> %s   [%.0fs]" % (tb, worst, "no violation" if worst < 1 else "VIOLATION", time.time() - t0))
    return worst < 1

def selftest_hurwitz():
    mp.mp.dps = 25
    a = np.array([0.1, 0.37, 0.5, 0.93, 1.0])
    for s in (1.25, S0, 2.0):
        hz, dhz = hurwitz(s, a)
        for i, ai in enumerate(a):
            ex = mp.zeta(s, ai); dex = mp.diff(lambda x: mp.zeta(x, ai), s)
            assert abs(hz[i] - float(ex)) < 1e-11 * abs(float(ex)) and abs(dhz[i] - float(dex)) < 1e-9 * abs(float(dex)), (s, ai, hz[i], ex, dhz[i], dex)
    # L'/L for the two characters mod 5 against the FLINT values of r2_zeros (Conrey 4: real even; Conrey 2: chi(2) = i)
    q = 5; g = prim_root(q, 1); pw = power_table(g, q - 1, q)
    hz, dhz = hurwitz(1.25, pw / q)
    ld = -math.log(q) + np.fft.fft(dhz) / np.fft.fft(hz)
    assert abs(ld[2].real - 0.611087) < 2e-6 and abs(ld[1].real - 0.113259) < 2e-6, ld
    return True

if __name__ == "__main__":
    print("Hurwitz zeta self-test (mpmath; FLINT values for q = 5):", "ok" if selftest_hurwitz() else "FAIL")
    if len(sys.argv) > 1 and sys.argv[1] == "part1":
        part1()
    else:
        part2(int(sys.argv[1]) if len(sys.argv) > 1 else 20)
