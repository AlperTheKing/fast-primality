#!/usr/bin/env python3
"""joint.py -- how much slack is in the product bound f(A) f(C)^(m-1) of the audit's Theorem 6.4(b)?

Under a law nu (base law conditioned on Jacobi symbol -1) the anchored test accepts with
probability  F(nu) = sum over anchor sets O of nu(E(O))^m, where the sets E(O) partition E_1.
The audit bounds F by  nu(E_1) * max_O nu(E(O))^(m-1) <= f(A) f(C)^(m-1).

This script works on the quotient G / ker(psi), psi(a) = a^((N-1)/2^k) (every set involved
is a union of fibres of psi, and averaging a law over ker(psi) keeps the hypothesis), and gives
  * the elementary improvement: maximise sum x_j^m subject to x_j <= f(C), sum x_j <= f(A)
    (a valid upper bound for F, in closed form);
  * a rigorous LOWER bound for the supremum of F under the hypothesis: Frank-Wolfe ascent of
    the convex function F over the laws satisfying the INNER polygon constraints
    Re(e^(-i theta) E chi) <= delta cos(pi/K) (which imply |E chi| <= delta); the law found is
    re-checked against the true constraint |E chi| <= delta for every character of the quotient;
  * the value of the explicit "single tilt" law (density 1 - delta + 2 delta J + delta h 1_E(O)).
"""
import sys
from fractions import Fraction
from functools import lru_cache
from math import pi, cos

import numpy as np
from scipy.optimize import linprog

import calc
from transfer_lp import UnitGroup, pair_reps


@lru_cache(maxsize=None)
def build(N, k):
    UG = UnitGroup(N)
    e = (N - 1) >> k
    psi = {a: pow(a, e, N) for a in UG.units}
    Kset = set(a for a in UG.units if psi[a] == 1)
    chars = UG.chars_trivial_on(Kset)
    h = UG.phi // len(Kset)
    assert len(chars) == h
    vals = sorted(set(psi.values()))
    assert len(vals) == h
    atom = {z: i for i, z in enumerate(vals)}
    rep = {}
    for a in UG.units:
        rep.setdefault(psi[a], a)
    minus = np.zeros(h, dtype=bool)
    for a in UG.units:
        j = UG.jac[UG.index[a]]
        i = atom[psi[a]]
        if a == rep[psi[a]]:
            minus[i] = (j == -1)
        else:
            assert minus[atom[psi[a]]] == (j == -1), "Jacobi symbol not constant on fibres"
    # orbits of anchors
    orb = {}
    for z in vals:
        if pow(z, 1 << (k - 1), N) == N - 1:
            key = min(pow(z, i, N) for i in range(1, 1 << k, 2))
            orb.setdefault(key, []).append(atom[z])
    orbs = list(orb.values())
    for o in orbs:
        assert all(minus[i] for i in o)
    reps = pair_reps(UG, chars)
    repidx = np.array([UG.index[rep[z]] for z in vals])      # phases computed once per character
    ph = [UG.phases(c)[repidx] for c in reps]
    orders = [UG.order(c) for c in reps]
    allph = [UG.phases(c)[repidx] for c in chars if any(c)]
    return UG, h, minus, orbs, ph, orders, allph


def constraint_matrix(ph, orders, L, h, delta, inner):
    rows = []
    for p, o in zip(ph, orders):
        K = 2 if o == 2 else o * max(1, -(-24 // o))
        rho = delta * (cos(pi / K) if (inner and o != 2) else 1.0)
        ang = 2 * pi * p / L
        for j in range(K):
            rows.append(np.cos(ang - 2 * pi * j / K) - rho)
    return np.array(rows)


def lp(A_ub, minus, w):
    res = linprog(-w, A_ub=A_ub, b_ub=np.zeros(A_ub.shape[0]), A_eq=minus.astype(float)[None, :], b_eq=[1.0],
                  bounds=(0, None), method="highs")
    assert res.status == 0, res.message
    return res.x


def run(N, k, m, delta, starts=12, out=sys.stdout, fw=True):
    UG, h, minus, orbs, ph, orders, allph = build(N, k)
    st = calc.structure(N, UG.fac)
    A = Fraction(1, 2 ** (st["r"] - 1) * st["D"])
    C = Fraction(1, 2 ** (k * (st["r"] - 1)) * st["D"])
    f = lambda x: float(x) + 2 * (1 - float(x)) * delta / (1 - delta)
    n = len(orbs)
    assert Fraction(n) * C == A

    def F(y):
        return sum(y[o].sum() ** m for o in orbs)

    def true_bias(y):
        mu = y / y.sum()
        return max(abs(np.sum(mu * np.exp(2j * pi * p / UG.L))) for p in allph)

    uniform = float(A * C ** (m - 1))
    product = f(A) * f(C) ** (m - 1)
    q = int(f(A) // f(C))
    elem = q * f(C) ** m + (f(A) - q * f(C)) ** m
    # explicit single-tilt law on the quotient: atoms of one orbit get weight 1 - 3 delta + delta*hE,
    # other J = -1 atoms 1 - 3 delta, J = +1 atoms 1 + delta   (hE = index of the subgroup = 2/C)
    hE = 2 / float(C)
    dens = np.where(minus, 1 - 3 * delta, 1 + delta).astype(float)
    dens[orbs[0]] += delta * hE
    y1 = dens / dens[minus].sum()
    tilt = F(y1)
    tb = true_bias(y1)
    best = {}
    for inner in ((True, False) if fw else ()):
        Aub = constraint_matrix(ph, orders, UG.L, h, delta, inner)
        rng = np.random.default_rng(12345)
        bestF, besty = -1.0, None
        for sidx in range(starts):
            w = np.zeros(h)
            if sidx < min(n, 4):
                for j in range(sidx + 1):          # tilt towards 1, 2, 3, 4 orbits
                    w[orbs[j]] = 1.0
            else:
                for o in orbs:
                    w[o] = rng.random()
            y = lp(Aub, minus, w)
            for it in range(60):
                g = np.zeros(h)
                for o in orbs:
                    g[o] = m * y[o].sum() ** (m - 1)
                y2 = lp(Aub, minus, g)
                if F(y2) <= F(y) * (1 + 1e-13):
                    break
                y = y2
            if F(y) > bestF:
                bestF, besty = F(y), y
        best[inner] = (bestF, true_bias(besty), sorted((float(besty[o].sum()) for o in orbs), reverse=True)[:4])
    print("N=%d level k=%d rounds m=%d delta=%g: %d anchor sets, A=%s, C=%s, quotient of order %d" % (N, k, m, delta, n, A, C, h), file=out)
    print("   uniform law                                   %.6e" % uniform, file=out)
    print("   explicit single-tilt law                      %.6e   (max |E chi| = %.3e: %s)"
          % (tilt, tb, "feasible" if tb <= delta * (1 + 1e-9) else "NOT FEASIBLE"), file=out)
    if fw:
        print("   best law found, inner polygon (feasible)      %.6e   (max |E chi| = %.6e <= delta: %s; largest nu(E(O)): %s)"
              % (best[True][0], best[True][1], best[True][1] <= delta * (1 + 1e-9), ", ".join("%.6f" % v for v in best[True][2])), file=out)
        print("   best vertex found, outer polygon (relaxation) %.6e   (max |E chi| = %.6e)" % (best[False][0], best[False][1]), file=out)
    else:
        print("   (Frank-Wolfe ascent not run for this modulus)", file=out)
    print("   elementary bound  q f(C)^m + (f(A)-q f(C))^m  %.6e   (q = %d)" % (elem, q), file=out)
    print("   product bound f(A) f(C)^(m-1) (audit)         %.6e" % product, file=out)
    out.flush()


if __name__ == "__main__":
    # Frank-Wolfe ascent only on the two quotients of order 64 (it took more than 15 minutes
    # per delta on the quotient of order 384 of N = 1649 on the loaded machine); for the other
    # moduli the bracket [single-tilt law, elementary bound] is printed.
    for delta in (4e-4, 0.005, 0.05):
        run(29341, 2, 4, delta)
        run(85, 2, 4, delta)
    for delta in (4e-4, 0.000807, 0.005, 0.05):
        run(1649, 3, 3, delta, fw=False)
        run(410041, 3, 3, delta, fw=False)
        run(410041, 2, 4, delta, fw=False)
