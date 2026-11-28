#!/usr/bin/env python3
"""
Referee 2, script 4: checks of both derivations against actual zeros (computed with FLINT/Arb by
r2_zeros.c, files zeros/z_<q>_<m>.txt).  Own code; the formulas are retyped from the notes.

For each primitive character chi mod q (parity a):
  [N]  number of zeros found against the main term of the counting formula
  [ZS] the identity   sum_rho Re 1/(sigma-rho) = (1/2)log(q/pi) + (1/2)psi((sigma+a)/2) + Re L'/L(sigma,chi)
       (A: (4.8)/(4.9); B: Lemma 5.1) at sigma = 5/4, (1+sqrt3)/2, 3/2, 2
  [Z]  C_chi = Z_2 = sum 1/|rho(rho+1)|,  Z_3 = sum 1/|rho(rho+1)(rho+2)|  against the bounds
       C(f,a) of A (Prop. 7) and A_2, A_3 of B (Cor. 5.3), also in their sharp forms with Re L'/L
  [L5] Lemma 5 of A: the constants lambda_0, b_1 (a=1), b_0, lambda_{-1} (a=0) against the zero sums
  [EF1] explicit formula for psi_1(u,chi) (A, Proposition 4) at several large u
  [EF2] explicit formula for Psi_2(x,chi) (B, Proposition 4.1) at several large x
  [PW] pointwise bounds with the TRUE zero sums: A Corollary 8 and B Corollary 4.2, all integers <= 2^22
  [INT] integrated bounds with the TRUE zero sums: A Proposition 9 and B Proposition 6.1 for many
        integers T in [2^16, 2^24]  (the Lemmas hold for every integer T >= 2^16)

Run:  python3 r2_zero_checks.py            (after run_zeros.sh)
"""
import sys, os, math, glob, time
import numpy as np
from scipy import integrate, special

HERE = os.path.dirname(os.path.abspath(__file__))
LOG2 = math.log(2.0)
S0 = (1 + math.sqrt(3)) / 2
ZZ = {1.25: 3.466654481244758, S0: 2.2172075404874574, 1.5: 1.5052353557882672, 2.0: 0.5699609930945328}  # -zeta'/zeta
cH2 = 1 / (4 * LOG2 ** 2) + 1 / (2 * LOG2 ** 3)
cH1 = 1 / (2 * LOG2 ** 2) + cH2
cH0 = 1 / LOG2 + 1 / (2 * LOG2 ** 2) + cH2 / 2
U = 1 << 24                      # direct sums up to here
UPW = 1 << 22                    # pointwise bounds are tested at all integers up to here
t00 = time.time()

def li_diff(y, x):
    return special.expi(math.log(y)) - special.expi(math.log(x))

# ------------------------------------------------------------------ prime powers up to U
def prime_powers(U):
    sv = np.ones(U + 1, dtype=bool); sv[:2] = False
    for i in range(2, int(U ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    pr = np.nonzero(sv)[0].astype(np.int64)
    ns = [pr]; ks = [np.ones(len(pr))]; ps = [pr]
    k = 2
    while 2 ** k <= U:
        lim = int(round(U ** (1.0 / k))) + 1
        pk = pr[pr <= lim]
        pw = pk ** k
        m = pw <= U
        ns.append(pw[m]); ks.append(np.full(m.sum(), float(k))); ps.append(pk[m])
        k += 1
    n = np.concatenate(ns); kk = np.concatenate(ks); p = np.concatenate(ps)
    o = np.argsort(n, kind="stable")
    return n[o], kk[o], p[o]

PPN, PPK, PPP = prime_powers(U)

def read_zero_file(fn):
    d = {"zeros": [], "logder": {}, "jet": {}}
    for line in open(fn):
        w = line.split()
        if not w:
            continue
        if w[0] in ("q", "m", "parity", "order", "expo", "count"):
            d[w[0]] = int(w[1])
        elif w[0] == "H":
            d["H"] = float(w[1])
        elif w[0] == "chi":
            d["chi"] = np.array([int(x) for x in w[1:]])
        elif w[0] == "logder":
            d["logder"][round(float(w[1]), 6)] = complex(float(w[2]), float(w[3]))
        elif w[0] == "jet":
            d["jet"][(int(w[1]), int(w[2]))] = complex(float(w[3]), float(w[4]))
        elif w[0] == "zero":
            d["zeros"].append(float(w[1]))
    d["zeros"] = np.array(d["zeros"])
    return d

def tz_term(x, m):
    """one term  int_1^x (x-y)^2 y^{-m-1} dy - (x-1)^2/(m+2)  of B's formula (4.1), closed form"""
    lx = math.log(x)
    if m == 0:
        I = x * x * lx - 2 * x * (x - 1) + (x * x - 1) / 2
    elif m == 1:
        I = x * x - 1 - 2 * x * lx
    elif m == 2:
        I = (x * x - 1) / 2 - 2 * x + 2 + lx
    else:   # two integrations by parts
        return 2 * (x - 1) ** 2 / (m * (m + 2)) - 2 * (x - 1) / (m * (m - 1)) + 2 * (1 - x ** (2.0 - m)) / (m * (m - 1) * (m - 2))
    return I - (x - 1) ** 2 / (m + 2)

_C3 = {}
def trivial_zero_sum(x, a):
    """TZ_a(x) = sum_{k>=0} [ int_1^x (x-y)^2 y^{-m_k-1} dy - (x-1)^2/(m_k+2) ],  m_k = a + 2k   (B, formula (4.1)).
       m <= 2 by the special closed forms; m >= 3: sum of the integrated-by-parts form, with
       sum 2/(m(m+2)) = 1/m_first (telescoping), sum 2/(m(m-1)) = 2(1-log 2) (odd m >= 3) or 2 log 2 - 1 (even m >= 4)."""
    x = np.asarray(x, dtype=np.float64)
    lx = np.log(x)
    if a == 1:
        first = x * x - 1 - 2 * x * lx - (x - 1) ** 2 / 3                       # m = 1
        m0 = 3
        c2 = 2 * (1 - LOG2)
    else:
        first = (x * x * lx - 2 * x * (x - 1) + (x * x - 1) / 2 - (x - 1) ** 2 / 2          # m = 0
                 + (x * x - 1) / 2 - 2 * x + 2 + lx - (x - 1) ** 2 / 4)                     # m = 2
        m0 = 4
        c2 = 2 * LOG2 - 1
    if a not in _C3:
        mm = np.arange(m0, 4000001, 2, dtype=np.float64)
        _C3[a] = float(np.sum(2.0 / (mm * (mm - 1) * (mm - 2))))
    tail = np.zeros_like(x)
    small = x < 2000.0                                   # for larger x the terms x^(2-m) are below 1e-4 in total
    if small.any():
        xs_ = x[small]
        t = np.zeros_like(xs_)
        for m in range(m0, 140, 2):
            t = t + 2 * xs_ ** (2.0 - m) / (m * (m - 1) * (m - 2))
        tail[small] = t
    return first + (x - 1) ** 2 / m0 - (x - 1) * c2 + _C3[a] - tail

def selfcheck_tz():
    import mpmath as mp
    mp.mp.dps = 25
    for x in (2.5, 17.3, 400.0):
        for m in range(0, 30):
            pts = [1, min(x, 1 + 20.0 / (m + 1)), x] if 1 + 20.0 / (m + 1) < x else [1, x]
            direct = mp.quad(lambda y: (x - y) ** 2 * y ** (-m - 1), pts) - mp.mpf(x - 1) ** 2 / (m + 2)
            assert abs(float(direct) - tz_term(x, m)) < 1e-9 * max(1.0, x * x), (x, m, float(direct), tz_term(x, m))
        for a in (0, 1):
            ms = np.arange(a, 400001, 2)
            tot = sum(tz_term(x, int(m)) for m in ms[:40])
            mm = ms[40:].astype(np.float64)
            tot += float(np.sum(2 * (x - 1) ** 2 / (mm * (mm + 2)) - 2 * (x - 1) / (mm * (mm - 1)) + 2 / (mm * (mm - 1) * (mm - 2))))
            tot += (x - 1) ** 2 / (ms[-1] + 2.0) - (x - 1) / (ms[-1] + 1.0)        # remainder of the two slowly convergent series
            val = float(trivial_zero_sum(np.array([x]), a)[0])
            assert abs(val - tot) < 1e-7 * max(1.0, x * x), (a, x, val, tot)
    return True

def main():
    files = sorted(glob.glob(os.path.join(HERE, "zeros", "z_*.txt")), key=lambda f: [int(t) for t in os.path.basename(f)[2:-4].split("_")])
    print("r2_zero_checks.py: direct sums over prime powers up to U = 2^24 (%d prime powers)" % len(PPN))
    print("closed form of the trivial-zero sum of B's (4.1) against direct quadrature:", "ok" if selfcheck_tz() else "FAIL")
    worst = {"ZS": 0.0, "L5": 0.0, "EF1": 0.0, "EF2": 0.0, "PWA": 0.0, "PWB": 0.0, "INTA": 0.0, "INTB": 0.0, "Z3/A3": 0.0, "C/C(f,a)": 0.0}
    allok = True
    for fn in files:
        d = read_zero_file(fn)
        if "count" not in d:
            print("--- %s: not finished, skipped" % os.path.basename(fn))
            continue
        q, a, H = d["q"], d["parity"], d["H"]
        g = d["zeros"]
        rho = 0.5 + 1j * g
        chi_tab = np.where(d["chi"] >= 0, np.exp(2j * np.pi * d["chi"] / d["expo"]), 0)
        real = d["order"] <= 2
        lq = math.log(q)
        Nmain = (H / math.pi) * math.log(q * H / (2 * math.pi * math.e))
        print("=" * 110)
        print("chi mod %d, Conrey number %d, order %d, parity a=%d (%s): %d zeros with |gamma| <= %g (main term of N: %.1f), lowest |gamma| = %.6f"
              % (q, d["m"], d["order"], a, "real" if real else "complex", len(g), H, Nmain, np.abs(g).min()))
        dens = lambda x: math.log(q * x / (2 * math.pi)) / math.pi            # zeros with |gamma| in dx, both signs
        tail2 = (math.log(q * H / (2 * math.pi)) + 1) / (math.pi * H)       # int_H^oo dens(x) x^-2 dx
        tail3 = (math.log(q * H / (2 * math.pi)) / 2 + 0.25) / (math.pi * H * H)
        # ---- [ZS]
        G = {}
        for sig in (1.25, S0, 1.5, 2.0):
            t = sig - 0.5
            lhs = float(np.sum(t / (t * t + g * g)))
            tl, _ = integrate.quad(lambda x: t / (t * t + x * x) * dens(x), H, np.inf, limit=200)
            ld = d["logder"][round(sig, 6)]
            rhs = 0.5 * math.log(q / math.pi) + 0.5 * special.digamma((sig + a) / 2) + ld.real
            G[sig] = rhs
            rel = abs(lhs + tl - rhs) / rhs
            worst["ZS"] = max(worst["ZS"], rel)
            print("   [ZS] sigma=%.4f: zeros %.7f + tail %.7f = %.7f   vs   (1/2)log(q/pi)+(1/2)psi+Re L'/L = %.7f   rel.diff %.1e   (Re L'/L = %+.6f, majorant %.4f)"
                  % (sig, lhs, tl, lhs + tl, rhs, rel, ld.real, ZZ[sig]))
            assert abs(ld.real) <= ZZ[sig] + 1e-12
        # ---- [Z]
        Z2 = float(np.sum(1 / np.abs(rho * (rho + 1)))) + tail2
        Z3 = float(np.sum(1 / np.abs(rho * (rho + 1) * (rho + 2)))) + tail3
        psi = lambda s: special.digamma((s + a) / 2)
        Cfa = (2 / math.sqrt(3)) * (0.5 * math.log(q / math.pi) + 0.5 * psi(S0) + ZZ[S0])
        Csharp = (2 / math.sqrt(3)) * G[S0]
        F = {s: 0.5 * math.log(q / math.pi) + 0.5 * psi(s) + ZZ[s] for s in (1.25, 1.5, 2.0)}
        A3 = min(0.4 * F[1.25], 8 / 15 * F[1.5], 0.8 * F[2.0]); A2 = min(4 / 3 * F[1.5], 2 * F[2.0])
        A3s = min(0.4 * G[1.25], 8 / 15 * G[1.5], 0.8 * G[2.0]); A2s = min(4 / 3 * G[1.5], 2 * G[2.0])
        print("   [Z]  C_chi = Z_2 = %.6f  <=  sharp (4.6) %.6f  <=  C(f,a) %.6f ;   B: Z_2 <= sharp %.6f <= A_2 %.6f"
              % (Z2, Csharp, Cfa, A2s, A2))
        print("        Z_3 = %.7f  <=  sharp %.7f  <=  A_3 %.6f     (Z_3/A_3 = %.4f, Z_3/sharp = %.4f; first zero pair gives %.0f%% of Z_3)"
              % (Z3, A3s, A3, Z3 / A3, Z3 / A3s, 100 * float(np.sort(1 / np.abs(rho * (rho + 1) * (rho + 2)))[-2:].sum()) / Z3))
        ok = Z2 <= Csharp <= Cfa and Z2 <= A2s <= A2 and Z3 <= A3s <= A3
        allok &= ok
        worst["Z3/A3"] = max(worst["Z3/A3"], Z3 / A3s); worst["C/C(f,a)"] = max(worst["C/C(f,a)"], Z2 / Csharp)
        # ---- [L5]
        l2 = d["logder"][2.0]
        S1 = np.sum(1 / (rho * (2 - rho))) + tail2          # real part of the tail ~ sum 1/gamma^2
        S2 = np.sum(1 / ((1 + rho) * (2 - rho))) + tail2
        Srr = np.sum(1 / (rho * (rho + 1))) - tail2         # 1/(rho(rho+1)) ~ -1/gamma^2
        j = d["jet"]
        if a == 1:
            lam0 = j[(0, 1)] / j[(0, 0)]
            b1 = j[(-1, 2)] / j[(-1, 1)]
            e1 = abs(lam0 - (l2 + 1 - 2 * S1)); e2 = abs(b1 - (l2 + 1 - LOG2 - 3 * S2))
            S1c = (l2 + 1 - lam0) / 2; S2c = (l2 + 1 - LOG2 - b1) / 3
            print("   [L5] a=1: L'/L(0) = %.7f%+.7fi vs l2+1-2 S1 = %.7f%+.7fi (diff %.1e);  b_1 = %.7f%+.7fi vs l2+1-log2-3 S2 (diff %.1e)   |L(-1)| = %.1e"
                  % (lam0.real, lam0.imag, (l2 + 1 - 2 * S1).real, (l2 + 1 - 2 * S1).imag, e1, b1.real, b1.imag, e2, abs(j[(-1, 0)])))
        else:
            b0 = j[(0, 2)] / j[(0, 1)]
            lamm1 = j[(-1, 1)] / j[(-1, 0)]
            e1 = abs(b0 - (l2 - 2 * S1)); e2 = abs(lamm1 - (l2 - 1 + LOG2 - 3 * S2))
            S1c = (l2 - b0) / 2; S2c = (l2 - 1 + LOG2 - lamm1) / 3
            print("   [L5] a=0: b_0 = %.7f%+.7fi vs l2-2 S1 = %.7f%+.7fi (diff %.1e);  L'/L(-1) = %.7f%+.7fi vs l2-1+log2-3 S2 (diff %.1e)   |L(0)| = %.1e"
                  % (b0.real, b0.imag, (l2 - 2 * S1).real, (l2 - 2 * S1).imag, e1, lamm1.real, lamm1.imag, e2, abs(j[(0, 0)])))
        Srr_c = 2 * S1c - 3 * S2c
        print("        sum 1/(rho(rho+1)): zeros+tail %.7f%+.7fi  vs  2 S1 - 3 S2 from L-values %.7f%+.7fi" % (Srr.real, Srr.imag, Srr_c.real, Srr_c.imag))
        worst["L5"] = max(worst["L5"], e1, e2, abs(Srr - Srr_c))
        # ---- direct sums: prefix sums over prime powers
        coef = chi_tab[PPP % q] ** np.round(PPK).astype(np.int64) / PPK          # chi(p^k)/k ... times log p^k/log p^k
        lam_coef = coef * np.log(PPN.astype(np.float64))                          # Lambda(n) chi(n)
        nf = PPN.astype(np.float64)
        C0 = np.concatenate(([0], np.cumsum(lam_coef)))
        C1 = np.concatenate(([0], np.cumsum(lam_coef * nf)))
        C2 = np.concatenate(([0], np.cumsum(lam_coef * nf * nf)))
        def psi1(u):
            i = np.searchsorted(PPN, u, side="right")
            return u * C0[i] - C1[i]
        def Psi2(x):
            i = np.searchsorted(PPN, x, side="right")
            return x * x * C0[i] - 2 * x * C1[i] + C2[i]
        # ---- [EF1]  A, Proposition 4
        us = np.array([97.3, 1234.5, 30011.7, 4.0e5 + 0.5, 3.3e6 + 0.25, 1.6e7 + 0.75])
        r1 = lambda u: sum(u ** (-2.0 * k) / (2 * k * (2 * k + 1)) for k in range(1, 60))
        r0 = lambda u: sum(u ** (1.0 - 2 * k) / (2 * k * (2 * k - 1)) for k in range(1, 60))
        out = []
        for u in us:
            zs = np.sum(np.exp((rho + 1) * math.log(u)) / (rho * (rho + 1)))
            if a == 1:
                form = -zs - lam0 * u + math.log(u) + 1 + b1 - r1(u)
            else:
                form = -zs - u * math.log(u) + (1 - b0) * u + lamm1 - r0(u)
            diff = abs(psi1(u) - form)
            allow = u ** 1.5 * tail2
            out.append("u=%.3g: |psi_1|/u^1.5=%.4f diff/u^1.5=%.1e" % (u, abs(psi1(u)) / u ** 1.5, diff / u ** 1.5))
            worst["EF1"] = max(worst["EF1"], diff / allow)
        print("   [EF1] A Prop. 4 (zero sum truncated at H; worst-case truncation %.1e u^1.5):  %s" % (tail2, ";  ".join(out)))
        # ---- [EF2]  B, Proposition 4.1
        xs = us
        out = []
        for x in xs:
            lx = math.log(x)
            zs = np.sum(2 * (np.exp((rho + 2) * lx) - 1) / (rho * (rho + 1) * (rho + 2)))
            form = -(x - 1) ** 2 * l2 - (zs - 2 * (x - 1) * Srr_c - 2 * (x - 1) ** 2 * S1c) - float(trivial_zero_sum(np.array([x]), a)[0])
            diff = abs(Psi2(x) - form)
            allow = 2 * x ** 2.5 * tail3
            out.append("x=%.3g: |Psi_2|/x^2.5=%.5f diff/x^2.5=%.1e" % (x, abs(Psi2(x)) / x ** 2.5, diff / x ** 2.5))
            worst["EF2"] = max(worst["EF2"], diff / allow)
        print("   [EF2] B Prop. 4.1 (worst-case truncation %.1e x^2.5):  %s" % (2 * tail3, ";  ".join(out)))
        # ---- [PW] pointwise bounds with the true zero sums, all integers 2 <= n <= U
        n = np.arange(2, UPW + 1, dtype=np.float64)
        idx = np.searchsorted(PPN, n, side="right")
        p1 = np.abs(n * C0[idx] - C1[idx])
        ell = ZZ[2.0]
        PhiA = Z2 * (n ** 1.5 + 2 * n - 1) + n * np.log(n) + (1 + ell) * (n - 1) + LOG2
        rA = p1 / PhiA
        iA = int(np.argmax(rA))
        P2 = n * n * C0[idx] - 2 * n * C1[idx] + C2[idx]
        lhsB = np.abs(P2 + (n - 1) ** 2 * l2 + trivial_zero_sum(n, a))
        rhsB = 2 * Z3 * (n ** 2.5 + 1) + 2 * Z2 * (n - 1) + 2 * Z2 * (n - 1) ** 2
        rB = lhsB / rhsB
        iB = int(np.argmax(rB))
        big = n >= 1e4
        iB2 = int(np.argmax(np.where(big, lhsB / (2 * Z3 * n ** 2.5), 0)))
        print("   [PW] A Cor. 8 with C = C_chi (true): max |psi_1(n)|/Phi(n) = %.4f at n = %d;   B Cor. 4.2 with true Z_3, Z_2: max LHS/RHS = %.4f at n = %d;"
              % (rA[iA], int(n[iA]), rB[iB], int(n[iB])))
        print("        zero part of Psi_2 against its main bound alone: max |.|/(2 Z_3 n^2.5) over n >= 10^4 = %.4f at n = %d"
              % (lhsB[iB2] / (2 * Z3 * n[iB2] ** 2.5), int(n[iB2])))
        worst["PWA"] = max(worst["PWA"], rA[iA]); worst["PWB"] = max(worst["PWB"], rB[iB])
        del n, idx, p1, PhiA, rA, P2, lhsB, rhsB, rB
        # ---- [INT] integrated bounds with the true zero sums, integers T in [2^16, 2^24]
        # N_Lambda(T) = sum_{2<=m<=T} Lambda(m) chi(m) W_T(m)/log m ,  S_Lambda(T) = sum_{2<=n<T} Lambda(n) chi(n) (T-n)^2/log n
        D0 = np.concatenate(([0], np.cumsum(coef)))
        D1 = np.concatenate(([0], np.cumsum(coef * nf)))
        D2 = np.concatenate(([0], np.cumsum(coef * nf * nf)))
        Ts = np.unique(np.round(np.exp(np.linspace(16 * LOG2, 24 * LOG2, 1601))).astype(np.int64))
        bestA = (0, 0); bestB = (0, 0); bestB_main = (0, 0)
        for T in Ts:
            T = int(T); Tf = float(T); L = math.log(Tf)
            i_le = np.searchsorted(PPN, T, side="right"); i_lt = np.searchsorted(PPN, T, side="left")
            sq = lambda i: Tf * Tf * D0[i] - 2 * Tf * D1[i] + D2[i]
            NL = 3 * sq(i_le) - 3 * (Tf * D0[i_le] - D1[i_le]) + D0[i_le]
            SL = sq(i_lt)
            I = (3 * li_diff(Tf ** 2.5, 2 ** 2.5) - (6 * Tf - 3) * li_diff(Tf ** 1.5, 2 ** 1.5) + (3 * Tf * Tf - 3 * Tf + 1) * li_diff(Tf ** 0.5, 2 ** 0.5))
            bndA = Z2 * (0.75 * I + 36.04 * Tf * Tf) + Tf * Tf * (3 * math.log(L) + 26.62)
            Uu = Tf - 2
            h0 = Uu * Uu / LOG2; h1 = 2 * Uu / LOG2 + Uu * Uu / (2 * LOG2 ** 2); h2 = 2 / LOG2 + 2 * Uu / LOG2 ** 2 + Uu * Uu * cH2
            I1 = Tf * Tf * li_diff(Tf ** 0.5, 2 ** 0.5) - 2 * Tf * li_diff(Tf ** 1.5, 2 ** 1.5) + li_diff(Tf ** 2.5, 2 ** 2.5)
            J = 15 / 16 * (I1 + math.sqrt(2) * (2 * h0 + 8 / 3 * h1 + 32 / 15 * h2))
            Va = cH0 if a == 1 else cH0 * LOG2 + math.log(L / LOG2)
            bndB = 2 * Z3 * J + Tf * Tf * (cH2 * Z3 + (cH1 + 2 * cH0) * Z2 + cH0 * ZZ[2.0] + Va)
            if abs(NL) / bndA > bestA[0]:
                bestA = (abs(NL) / bndA, T)
            if abs(SL) / bndB > bestB[0]:
                bestB = (abs(SL) / bndB, T)
        print("   [INT] %d integers T in [2^16,2^24]:  A Prop. 9 with C = C_chi: max |N_Lambda|/bound = %.4f at T = %d;   B Prop. 6.1 with true Z_3, Z_2: max |S_Lambda|/bound = %.4f at T = %d"
              % (len(Ts), bestA[0], bestA[1], bestB[0], bestB[1]))
        worst["INTA"] = max(worst["INTA"], bestA[0]); worst["INTB"] = max(worst["INTB"], bestB[0])
        sys.stdout.flush()
    print("=" * 110)
    print("SUMMARY over all characters:")
    print("   identity [ZS]: largest relative difference %.1e" % worst["ZS"])
    print("   Lemma 5 of A [L5]: largest absolute difference %.1e" % worst["L5"])
    print("   explicit formulas: largest |difference| / (worst-case truncation allowance):  psi_1 (A) %.3f,  Psi_2 (B) %.3f   (must be < 1)" % (worst["EF1"], worst["EF2"]))
    print("   pointwise bounds with true zero sums: A Cor. 8 max ratio %.4f;  B Cor. 4.2 max ratio %.4f   (must be <= 1)" % (worst["PWA"], worst["PWB"]))
    print("   integrated bounds with true zero sums: A Prop. 9 max ratio %.4f;  B Prop. 6.1 max ratio %.4f   (must be <= 1)" % (worst["INTA"], worst["INTB"]))
    print("   zero sums: max Z_3/(sharp A_3) = %.4f, max C_chi/(sharp C) = %.4f; all orderings Z <= sharp <= uniform hold: %s" % (worst["Z3/A3"], worst["C/C(f,a)"], allok))
    good = (worst["ZS"] < 2e-3 and worst["EF1"] < 1 and worst["EF2"] < 1 and worst["PWA"] <= 1 and worst["PWB"] <= 1
            and worst["INTA"] <= 1 and worst["INTB"] <= 1 and allok)
    print("RESULT:", "ALL CHECKS PASSED" if good else "SOMETHING FAILED", "  (%.0fs)" % (time.time() - t00))

if __name__ == "__main__":
    main()
