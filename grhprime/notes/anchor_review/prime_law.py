#!/usr/bin/env python3
"""prime_law.py -- the transfer inequalities tested on a real, strongly biased base law:
the min-of-three prime law of SPEC 2.3 scaled down to T = 2^b (b = 8 ... 20).

For a small composite N and a small T everything is computed exactly:
  * mu_0(p) proportional to (T-p)^3 - (T-p-1)^3 on odd primes p < T (SPEC 2.3),
  * pi_0 = mu_0(p | N), mu = mu_0 conditioned on p not dividing N, pushed to G = (Z/N)^*,
  * delta(N) = max over ALL nonprincipal characters chi mod N of |E_mu chi|
    (multidimensional FFT over the discrete-logarithm coordinates),
  * the exact acceptance probability of S7 / Phi4 / Phi8 run as in SPEC 2.4 with this law,
and compared with the bounds claimed for that delta:
  S7 per round <= 1/h + (1-1/h) delta  (h = [G:H]);   SPEC: 1/4 + delta
  first anchored round <= f(A), later rounds <= f(C) for every anchor,
  whole procedure <= f(A) f(C)^(m-1),      f(x) = x + 2(1-x) delta/(1-delta).
The inequalities are theorems for every delta < 1; here delta is the TRUE bias of
the scaled-down law, which is large, so the test is far from the asymptotic regime.

Optionally (--mc) the Monte Carlo simulator sim.c is run with the same T and its
acceptance counts are compared with the exact probabilities.

usage: prime_law.py [--mc TRIALS]
"""
import subprocess
import sys
import os
from fractions import Fraction
from math import gcd, sqrt

import numpy as np

import calc
from transfer_lp import UnitGroup

HERE = os.path.dirname(os.path.abspath(__file__))


def primes_below(n):
    sieve = bytearray([1]) * n
    sieve[0:2] = b"\0\0"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n, i)))
    return [i for i in range(n) if sieve[i]]


def analyse(N, b, noscreen=False, mc=0, out=sys.stdout):
    T = 1 << b
    ps = [p for p in primes_below(T) if p % 2]
    w = {p: (T - p) ** 3 - (T - p - 1) ** 3 for p in ps}
    W = sum(w.values())
    UG = UnitGroup(N)
    s = calc.v2(N - 1)
    d = (N - 1) >> s
    pi0 = Fraction(sum(w[p] for p in ps if N % p == 0), W)
    # law on G (exact integer weights)
    mass = {}
    for p in ps:
        if N % p:
            mass[p % N] = mass.get(p % N, 0) + w[p]
    Wu = sum(mass.values())
    # delta: FFT over the discrete-log coordinates
    arr = np.zeros(UG.ns, dtype=float)
    for a, m in mass.items():
        arr[tuple(UG.logs[UG.index[a]])] += m / Wu
    F = np.abs(np.fft.fftn(arr))
    F.flat[0] = 0.0
    delta = float(F.max())
    f = lambda x: x + 2 * (1 - x) * delta / (1 - delta)
    branch = "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")
    res = dict(N=N, b=b, delta=delta, pi0=float(pi0), branch=branch, support=len(mass), phi=UG.phi)
    if branch == "S7":
        liar_mass = 0
        for a, m in mass.items():
            x = pow(a, d, N)
            ok = x in (1, N - 1)
            for _ in range(s - 1):
                x = x * x % N
                ok = ok or x == N - 1
            if ok:
                liar_mass += m
        st = calc.structure(N, UG.fac)
        h = st["idxH"]
        per = Fraction(liar_mass, Wu)                      # mu(liars), conditional on being a unit
        per_proc = (1 - pi0) * per                         # probability that one round is passed
        acc = per_proc ** 7
        res.update(h=h, per_round=float(per), bound_per_round=1 / h + (1 - 1 / h) * delta,
                   spec_per_round=0.25 + delta, uniform=1 / h, acc=float(acc),
                   bound=(1 / h + (1 - 1 / h) * delta) ** 7, exact_acc=acc)
        ok = float(per) <= 1 / h + (1 - 1 / h) * delta + 1e-12
        print("N=%d T=2^%d S7   delta=%.5f pi0=%.2e  mu(liars)=%.6f  uniform 1/h=%.6f  bound 1/h+(1-1/h)delta=%.6f  [1/4+delta=%.6f]  %s   acceptance=%.4e bound^7=%.4e"
              % (N, b, delta, pi0, per, 1 / h, 1 / h + (1 - 1 / h) * delta, 0.25 + delta, "ok" if ok else "VIOLATED",
                 acc, res["bound"]), file=out)
    else:
        k, m = (3, 3) if branch == "Phi8" else (2, 4)
        e = (N - 1) >> k
        R = 0                      # weight of retained bases
        tally = {}
        first = 0
        for a, mm in mass.items():
            if UG.jac[UG.index[a]] != -1:
                continue
            R += mm
            z = pow(a, e, N)
            if pow(z, 1 << (k - 1), N) == N - 1:
                first += mm
                tally[z] = tally.get(z, 0) + mm
        st = calc.structure(N, UG.fac)
        A = Fraction(1, 2 ** (st["r"] - 1) * st["D"]) if st["D"] else Fraction(0)
        C = Fraction(1, 2 ** (k * (st["r"] - 1)) * st["D"]) if st["D"] else Fraction(0)
        nuE1 = Fraction(first, R)
        orbs = {}
        for z, c in tally.items():
            key = min(pow(z, i, N) for i in range(1, 1 << k, 2))
            orbs[key] = orbs.get(key, 0) + c
        nuO = [Fraction(c, R) for c in orbs.values()]
        acc_cond = sum(x ** m for x in nuO)                         # model of Theorem 6.4 (no factor exits)
        Rm = Fraction(R, W)                                         # mu_0(J = -1)
        rho = Rm / (Rm + pi0)
        acc = sum((rho * x) ** m for x in nuO)                      # the procedure itself
        worst_later = max(nuO) if nuO else Fraction(0)
        ok1 = float(nuE1) <= f(float(A)) + 1e-12
        ok2 = float(worst_later) <= f(float(C)) + 1e-12
        ok3 = float(acc_cond) <= f(float(A)) * f(float(C)) ** (m - 1) + 1e-15
        res.update(A=float(A), C=float(C), nuE1=float(nuE1), worst_later=float(worst_later), acc=float(acc),
                   acc_cond=float(acc_cond), bound=f(float(A)) * f(float(C)) ** (m - 1), exact_acc=acc,
                   uniform=float(A * C ** (m - 1)))
        print("N=%d T=2^%d %s delta=%.5f pi0=%.2e  first round nu(E1)=%.6f (uniform A=%.6f, f(A)=%.6f) %s | later rounds: max over %d anchors-orbits %.6f (uniform C=%.6f, f(C)=%.6f) %s | acceptance=%.4e (uniform %.4e, bound f(A)f(C)^%d=%.4e) %s"
              % (N, b, branch, delta, pi0, nuE1, A, f(float(A)), "ok" if ok1 else "VIOLATED", len(nuO), worst_later, C,
                 f(float(C)), "ok" if ok2 else "VIOLATED", acc, res["uniform"], m - 1, res["bound"],
                 "ok" if ok3 else "VIOLATED"), file=out)
        ok = ok1 and ok2 and ok3
    res["ok"] = ok
    if mc:
        cmd = [os.path.join(HERE, "sim"), "--T", str(b), "--trial", "0", "--trials", str(mc), "--seed", str(1000 + b)]
        if noscreen:
            cmd.append("--noscreen")
        cmd.append(str(N))
        o = subprocess.run(cmd, capture_output=True, text=True).stdout.strip()
        kv = dict(t.split("=", 1) for t in o.split() if "=" in t)
        if "accepted" in kv:
            got = int(kv["accepted"])
            pacc = float(res["exact_acc"])
            exp = mc * pacc
            sd = sqrt(mc * pacc * (1 - pacc)) if pacc > 0 else 0.0
            zsc = (got - exp) / sd if sd > 0 else 0.0
            # first-round pass rate is a much sharper statistic
            p0 = int(kv["pass0"]) / int(kv["reach0"])
            if branch == "S7":
                e0 = float((1 - pi0) * Fraction(liar_mass, Wu))
            else:
                e0 = float(rho * nuE1)
            sd0 = sqrt(e0 * (1 - e0) / int(kv["reach0"]))
            print("      Monte Carlo (sim.c, %d trials): accepted %d, expected %.1f (z = %+.2f); first-round pass rate %.6f, exact %.6f (z = %+.2f)"
                  % (mc, got, exp, zsc, p0, e0, (p0 - e0) / sd0 if sd0 else 0.0), file=out)
        else:
            print("      Monte Carlo: " + o, file=out)
    out.flush()
    return res


if __name__ == "__main__":
    mc = int(sys.argv[sys.argv.index("--mc") + 1]) if "--mc" in sys.argv else 0
    cases = [(8911, True), (1024651, False), (451, False), (1387, False),
             (29341, False), (85, False), (3277, False), (2701, True),
             (410041, False), (1649, False), (9881, False), (18721, True), (31417, True)]
    allok = True
    for N, noscreen in cases:
        for b in (8, 10, 12, 14, 16, 20):
            if (1 << b) > 64 * N and b > 12:
                continue
            r = analyse(N, b, noscreen=noscreen, mc=mc if b in (10, 14) else 0)
            allok = allok and r["ok"]
    print("all inequalities respected:", allok)
