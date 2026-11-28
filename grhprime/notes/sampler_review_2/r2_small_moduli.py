#!/usr/bin/env python3
"""Referee 2: moduli below 100 separately (all nonprincipal characters), five values of T'."""
import sys, os, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2_attack import primes_upto, Group, Bounds
print("moduli 3 <= q < 100, all nonprincipal characters: largest true/bound")
for tb in (16, 18, 20, 22, 24):
    T = 1 << tb
    pr = primes_upto(T - 1); podd = pr[1:]; d = T - podd
    w = (3 * d * d - 3 * d + 1).astype(np.float64)
    B = Bounds(T, pr)
    best = {"A": (0, ""), "B": (0, ""), "Aq": (0, ""), "Bq": (0, "")}
    n = 0
    for q in range(3, 100):
        G = Group(q)
        F = G.transform(np.bincount(podd % q, weights=w, minlength=q))
        b = np.abs(F[1:]) / F[0].real
        lf, pa = G.logf[1:], G.par[1:]
        omA = sum(1 for p in G.fac if p != 2 and p < T)
        n += len(b)
        for key, bb in (("A", B.A_lemma(lf, pa, omA)), ("B", B.B_lemma(lf, pa, G.omega_2q))):
            i = int(np.argmax(b / bb))
            if b[i] / bb[i] > best[key][0]:
                best[key] = (b[i] / bb[i], "q=%d f=%d a=%d b=%.4e" % (q, round(math.exp(lf[i])), pa[i], b[i]))
        for key, bb in (("Aq", B.A_q(math.log(q), omA)), ("Bq", B.B_q(math.log(q)))):
            if b.max() / bb > best[key][0]:
                best[key] = (b.max() / bb, "q=%d max b=%.4e" % (q, b.max()))
    print("  T'=2^%d (%d characters): A (2.1) %.4f [%s]; A (2.2) %.4f [%s]; B Lemma %.4f [%s]; B Cor. B1 %.4f [%s]"
          % (tb, n, best["A"][0], best["A"][1], best["Aq"][0], best["Aq"][1], best["B"][0], best["B"][1], best["Bq"][0], best["Bq"][1]))
