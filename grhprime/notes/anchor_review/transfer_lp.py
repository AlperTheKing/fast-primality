#!/usr/bin/env python3
"""transfer_lp.py -- referee's linear programs for the transfer inequalities.

Question: over all probability laws mu on G = (Z/N)^* whose nonprincipal
character means satisfy |E_mu chi| <= delta, how large can
   (S)  mu(strong liars)                         be            (S7), and
   (A)  mu(E | Jacobi symbol = -1)               be, E an accepting set of an
        anchored round (first round, or a later round for a given anchor)?
The audit claims  (S) <= 1/h + (1-1/h) delta  (h = index of the subgroup H) and
(A) <= f(x) = x + 2(1-x) delta/(1-delta)  (x = uniform conditional mass), both
best possible.

Method.  All sets are computed by evaluating every unit (pow), not from theory.
Characters come from discrete logarithms modulo the prime powers.  The disc
|w| <= delta is replaced by the polygon { Re(e^(-i theta) w) <= delta } over K
directions theta = 2 pi j / K with K a multiple of the order of the character, so
the LP is a RELAXATION (its optimum is an upper bound for the true supremum).
The conditional probability is linearised by the Charnes-Cooper substitution
y = mu / mu(J = -1).  Two programs are solved:
   full     variables = all units of G (small N only);
   quotient variables = cosets of the subgroup K0 of which the target set is a
            coset (legitimate because averaging mu over K0 keeps the hypothesis
            and the objective; for small N both programs are solved and compared).
A lower bound for the supremum is obtained independently from an explicit law
(density 1 - delta + 2 delta J + delta h 1_E, resp. 1 - delta + delta h 1_H),
whose character means are computed numerically for ALL characters of the
quotient (and all characters of G for small N).

usage: transfer_lp.py            (runs the battery, prints a table)
"""
import sys
from fractions import Fraction
from itertools import product
from math import gcd, pi

import numpy as np
from scipy.optimize import linprog

import calc


# HiGHS feasibility tolerances (default 1e-7; the constraints have right-hand side 0, so a looser
# tolerance lets the solver overshoot the bound by about that much when there are many rows)
TOL = {"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10}


def lcm(a, b):
    return a * b // gcd(a, b)


class UnitGroup:
    def __init__(self, N):
        self.N = N
        self.fac = calc.factor(N)
        self.qs, self.ns, self.gens = [], [], []
        dl = []
        for p, e in self.fac.items():
            q = p ** e
            n = q // p * (p - 1)
            g = 2
            while True:
                if g % p:
                    seen = {}
                    a = 1
                    for j in range(n):
                        if a in seen:
                            break
                        seen[a] = j
                        a = a * g % q
                    if len(seen) == n:
                        break
                g += 1
            self.qs.append(q); self.ns.append(n); self.gens.append(g); dl.append(seen)
        self.units = [a for a in range(1, N) if gcd(a, N) == 1]
        self.phi = len(self.units)
        self.index = {a: i for i, a in enumerate(self.units)}
        self.logs = np.array([[dl[i][a % q] for i, q in enumerate(self.qs)] for a in self.units], dtype=np.int64)
        self.L = 1
        for n in self.ns:
            self.L = lcm(self.L, n)
        self.jac = np.array([self._jac(a) for a in self.units], dtype=np.int64)

    def _jac(self, a):
        # product of Legendre symbols (Euler's criterion), with multiplicity
        j = 1
        for p, e in self.fac.items():
            l = pow(a % p, (p - 1) // 2, p)
            l = 1 if l == 1 else -1
            if e % 2:
                j *= l
        return j

    def phases(self, c):
        """integer phases k with chi_c(a) = exp(2 pi i k / L) for all units a"""
        v = np.zeros(self.phi, dtype=np.int64)
        for i, n in enumerate(self.ns):
            v += (c[i] * (self.L // n)) * self.logs[:, i]
        return v % self.L

    def order(self, c):
        o = 1
        for ci, n in zip(c, self.ns):
            o = lcm(o, n // gcd(ci, n))
        return o

    def all_chars(self):
        return list(product(*[range(n) for n in self.ns]))

    def chars_trivial_on(self, Kset):
        """all characters (as exponent tuples) that are 1 on every element of the subgroup Kset"""
        Kidx = np.array([self.index[a] for a in Kset], dtype=np.int64)
        N = self.N
        # order of each local generator modulo Kset restricts the candidates
        cands = []
        for i, (q, n, g) in enumerate(zip(self.qs, self.ns, self.gens)):
            # CRT lift of g: congruent g mod q, 1 mod N/q
            m = N // q
            lift = (g * m * pow(m, -1, q) + q * pow(q, -1, m) * 1) % N if m > 1 else g
            assert lift % q == g % q and (m == 1 or lift % m == 1)
            o, a = 1, lift
            while a not in Kset:
                a = a * lift % N
                o += 1
            cands.append([(n // o) * j for j in range(o)])
        out = []
        for c in product(*cands):
            if not np.any(self.phases(c)[Kidx]):
                out.append(c)
        return out


def polygon_rows(ph, L, order, delta, weights_col):
    """rows  Re(e^(-i theta) sum_a chi(a) y_a) - delta * sum_a y_a <= 0  for K directions"""
    K = order * max(1, -(-24 // order))
    if order == 2:
        K = 2
    ang = 2 * pi * ph / L
    rows = []
    for j in range(K):
        th = 2 * pi * j / K
        rows.append(np.cos(ang - th) - delta * weights_col)
    return rows


def solve(chars_ph, orders, L, n, target, minus, delta, conditional):
    """generic LP on n atoms.  chars_ph: list of integer phase vectors (one per conjugate pair of
    nonprincipal characters); target/minus: boolean masks"""
    ones = np.ones(n)
    rows = []
    for ph, o in zip(chars_ph, orders):
        rows += polygon_rows(ph, L, o, delta, ones)
    A_ub = np.array(rows)
    b_ub = np.zeros(len(rows))
    cobj = -target.astype(float)
    if conditional:
        A_eq = minus.astype(float)[None, :]
    else:
        A_eq = ones[None, :]
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0], bounds=(0, None), method="highs",
                  options=TOL)
    if res.status != 0:
        raise RuntimeError(res.message)
    y = res.x
    return -res.fun, y / y.sum(), len(rows)


def pair_reps(UG, chars):
    """one representative of each pair {chi, conj chi} of nonprincipal characters"""
    seen, reps = set(), []
    for c in chars:
        if not any(c):
            continue
        cc = tuple((-ci) % n for ci, n in zip(c, UG.ns))
        if c in seen or cc in seen:
            continue
        seen.add(c)
        reps.append(c)
    return reps


def max_bias(UG, chars, mu):
    """max over the given nonprincipal characters of |E_mu chi| (mu indexed like UG.units)"""
    worst = 0.0
    for c in chars:
        if not any(c):
            continue
        w = abs(np.sum(mu * np.exp(2j * pi * UG.phases(c) / UG.L)))
        worst = max(worst, w)
    return worst


def analyse(N, deltas, full_limit=700, out=sys.stdout):
    UG = UnitGroup(N)
    units = UG.units
    phi = UG.phi
    s = calc.v2(N - 1)
    d = (N - 1) >> s
    minus = UG.jac == -1
    M = int(minus.sum())
    jobs = []      # (label, target set (list of units), subgroup set, conditional?)
    # --- S7: liars and the subgroup H
    liars, half = [], {}
    for a in units:
        x = pow(a, d, N)
        ok = x in (1, N - 1)
        y = x
        for _ in range(s - 1):
            y = y * y % N
            if y == N - 1:
                ok = True
        half[a] = y if s == 1 else pow(a, (N - 1) // 2, N)
        if ok:
            liars.append(a)
    t = min(calc.v2(p - 1) for p in UG.fac)
    Hset = set(a for a in units if pow(a, (1 << (t - 1)) * d, N) in (1, N - 1))
    assert set(liars) <= Hset
    for a in list(Hset)[:50]:
        for b in list(Hset)[:50]:
            assert a * b % N in Hset
    jobs.append(("S7  subgroup H" + (" = liars" if len(liars) == len(Hset) else " (liars: %d of %d)" % (len(liars), len(Hset))),
                 sorted(Hset), Hset, False))
    # --- anchored rounds
    E1 = [a for a in units if half[a] == N - 1]
    if E1 and M:
        assert all(UG.jac[UG.index[a]] == -1 for a in E1)
        a1 = E1[0]
        inv = pow(a1, -1, N)
        K1 = set(a * inv % N for a in E1)
        jobs.append(("first round E1", E1, K1, True))
        for k in range(2, min(s, 4) + 1):
            e = (N - 1) >> k
            z1 = pow(a1, e, N)
            T = set(pow(z1, i, N) for i in range(1, 1 << k, 2))
            Ez = [a for a in units if pow(a, e, N) in T]
            Lam = set(a * inv % N for a in Ez)
            jobs.append(("later round, level k=%d, one anchor" % k, Ez, Lam, True))
    allchars = UG.all_chars() if phi <= full_limit else None
    for label, target, Kset, cond in jobs:
        # subgroup check (closure on a sample) and index
        assert 1 in Kset
        h = phi // len(Kset)
        assert h * len(Kset) == phi
        tmask = np.zeros(phi, dtype=bool)
        tmask[[UG.index[a] for a in target]] = True
        if cond:
            assert not np.any(tmask & ~minus), "accepting set not inside Jacobi = -1"
            x = Fraction(len(target), M)
        else:
            x = Fraction(len(target), phi)
        # quotient: characters trivial on Kset, coset signatures
        qchars = UG.chars_trivial_on(Kset)
        assert len(qchars) == h, (len(qchars), h)
        sig = np.stack([UG.phases(c) for c in qchars], axis=1)
        cos = {}
        cid = np.empty(phi, dtype=np.int64)
        for i in range(phi):
            cid[i] = cos.setdefault(tuple(sig[i]), len(cos))
        assert len(cos) == h
        rep = [int(np.where(cid == j)[0][0]) for j in range(h)]
        size = np.bincount(cid, minlength=h)
        assert np.all(size == phi // h)
        tq = np.array([tmask[rep[j]] for j in range(h)])
        assert int(tq.sum()) * (phi // h) == len(target), "target is not a union of cosets"
        mq = np.array([minus[rep[j]] for j in range(h)])
        if cond:
            assert all(np.all(minus[cid == j] == mq[j]) for j in range(h)), "Jacobi symbol not constant on cosets"
        reps = pair_reps(UG, qchars)
        qph = [UG.phases(c)[rep] for c in reps]
        qord = [UG.order(c) for c in reps]
        for delta in deltas:
            val_q, law_q, nrows = solve(qph, qord, UG.L, h, tq, mq, delta, cond)
            if cond:
                claim = float(x) + 2 * (1 - float(x)) * delta / (1 - delta)
            else:
                claim = 1 / h + (1 - 1 / h) * delta
            # explicit extremal law on G, checked against every character we can afford
            dens = np.full(phi, 1 - delta)
            if cond:
                dens = dens + 2 * delta * UG.jac + delta * h * tmask
            else:
                dens = dens + delta * h * tmask
            feasible = bool(np.all(dens >= -1e-15))
            mu = dens / dens.sum()
            got = mu[tmask].sum() / (mu[minus].sum() if cond else 1.0)
            bias = max_bias(UG, allchars if allchars is not None else qchars, mu)
            scope = "all %d characters" % (phi - 1) if allchars is not None else "the %d characters of the quotient (the law is constant on cosets, the others vanish)" % (h - 1)
            line = ("N=%d %-34s h=%-4d x=%-8s delta=%-8g LP(quotient,%d rows)=%.10f claim=%.10f diff=%+.1e | explicit law: %s value=%.10f max bias=%.3e over %s"
                    % (N, label, h, x, delta, nrows, val_q, claim, val_q - claim,
                       "nonnegative" if feasible else "NEGATIVE DENSITY", got, bias, scope))
            if allchars is not None:
                reps_f = pair_reps(UG, allchars)
                fph = [UG.phases(c) for c in reps_f]
                ford = [UG.order(c) for c in reps_f]
                val_f, law_f, nrows_f = solve(fph, ford, UG.L, phi, tmask, minus, delta, cond)
                truebias = max_bias(UG, allchars, law_f)
                line += " | LP(full,%d vars,%d rows)=%.10f diff=%+.1e; its optimiser has max |E chi|=%.6e" % (
                    phi, nrows_f, val_f, val_f - claim, truebias)
            print(line, file=out)
            out.flush()


if __name__ == "__main__":
    # transfer_lp.py [--full-limit L] [--deltas d1,d2,...] [N ...]
    args = sys.argv[1:]
    full_limit, deltas, Ns = 700, None, []
    i = 0
    while i < len(args):
        if args[i] == "--full-limit":
            full_limit = int(args[i + 1]); i += 2
        elif args[i] == "--deltas":
            deltas = [float(Fraction(v)) for v in args[i + 1].split(",")]; i += 2
        else:
            Ns.append(int(args[i])); i += 1
    if Ns:
        for N in Ns:
            analyse(N, deltas or [4e-4, 0.05], full_limit=full_limit)
    else:
        for N in [15, 91, 85, 125, 325]:
            analyse(N, [4e-4, 0.000807, 0.005, 0.05, 0.2, 1 / 3])
        for N in [451, 561, 697]:
            analyse(N, [4e-4, 0.05, 1 / 3])
        for N in [703, 1649, 2701, 4913, 8911, 18721, 29341, 31417, 410041]:
            analyse(N, [4e-4, 0.05], full_limit=0)
