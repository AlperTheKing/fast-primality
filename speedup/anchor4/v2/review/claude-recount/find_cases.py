#!/usr/bin/env python3
"""find_cases.py -- look for inputs of `a4v2 count` that exercise what the author's logs do
not contain: torus anchors of partial order, and a ring chain run first (chain=1).

Uses only the fixed chains of recount.py (written from the notes).  For every odd composite
non-square n in [LOW, HIGH), the discriminant c of the notes (-1, 2 or the base a) and every
t with ((t^2 - c)/n) = -1 it reports

  P n a t q j v   the torus chain from z0 = t + X passes all its tests and gives an anchor
                  of partial order q^j at q (q^v || n+1, 0 < j < v)
  F n a t         as P but with full torus anchors only and at least one of them odd
  C n a t         z0^n = conj z0 and the scalar chain with base N(z0) passes (ring chain
                  first is possible)

usage: find_cases.py LOW HIGH [-j 4] > cases.txt
"""
import sys
from math import isqrt
from multiprocessing import Pool

import recount as rc


def bases(n):
    """(euler, admissible): bases with (a/n) = -1 that pass / need not pass the scalar chain"""
    euler, adm = [], []
    for a in range(2, n):
        if rc.jacobi(a, n) != -1:
            continue
        adm.append(a)
        if pow(a, (n - 1) // 2, n) == n - 1:
            euler.append(a)
    return euler, adm


def one(n):
    out = []
    euler, adm = bases(n)
    if not adm:
        return out
    if n % 4 == 3:
        plans = [(-1, euler[:2], adm[:1])]
    elif n % 8 == 5:
        plans = [(2, euler[:2], adm[:1])]
    else:
        plans = [(a, [a], []) for a in euler[:4]] + [(a, [], [a]) for a in adm[:2] if a not in euler[:4]]
    odd_sq = [q for q in rc.PRIMES[1:] if (n + 1) % (q * q) == 0]
    for c, ae, aa in plans:
        if rc.jacobi(c, n) != -1:
            continue
        R = rc.Ring(n, c)
        for t in range(2 if c == -1 else 1, n):
            z0 = (t, 1)
            if rc.jacobi(R.norm(z0), n) != -1:
                continue
            if R.pow(z0, n) == R.conj(z0):
                a = (ae + aa)[0]
                fc = rc.fixed_chains(n, a, c, t, 1)
                if not fc["problems"] and not fc.get("ta_problems"):
                    out.append("C %d %d %d" % (n, a, t))
            if not ae:
                continue
            u0 = R.conj_over(z0)
            if R.pow(u0, n + 1) != R.one:
                continue
            fc = rc.fixed_chains(n, ae[0], c, t, 2)
            if fc.get("ta_problems") or fc["problems"]:
                continue
            kinds = {q: i for q, i in fc["ta"].items() if i["kind"] in ("full", "partial")}
            part = [(q, i) for q, i in kinds.items() if i["kind"] == "partial"]
            for a in ae:
                for q, i in part:
                    out.append("P %d %d %d %d %d %d" % (n, a, t, q, i["j"], i["v"]))
                if not part and any(q != 2 for q in kinds):
                    out.append("F %d %d %d" % (n, a, t))
    return out


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    jobs = int(sys.argv[sys.argv.index("-j") + 1]) if "-j" in sys.argv else 4
    if jobs > 4:
        raise SystemExit("at most 4 workers")
    ns = []
    for n in range(lo | 1, hi, 2):
        f = rc.factor(n)
        if (len(f) == 1 and f[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        ns.append(n)
    with Pool(jobs) as pool:
        for res in pool.imap(one, ns, chunksize=8):
            for line in res:
                print(line)


if __name__ == "__main__":
    main()
