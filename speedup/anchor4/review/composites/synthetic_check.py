#!/usr/bin/env python3
"""Reviewer's check of Lemma 2 / Lemma 3 on small composites with ARBITRARY valid anchors.

For every odd composite non-square n in [LO, HI): c as in A4; every base b (scalar side)
and every t (torus side, z0 = t + X) is tried until MAXCFG distinct anchor configurations
are found (anchors valid in the sense of PROOF.md section 2, i.e. they pass the tests of
step 3).  For each configuration, with full levels and with level-one levels:

  * exact count by exact_model (CRT) -- and, with BRUTE=1, also by brute_force (all n^2
    elements): the two must agree;
  * Lemma 3:  p_ring <= F * D^(1-omega)  and  p_ring <= D^(1-Omega);
  * Lemma 2:  p_scalar = d^(1-omega) |L|/(n-1) <= d^(1-Omega).

usage: synthetic_check.py LO HI [MAXCFG] [BRUTE]
"""
import os, subprocess, sys
from fractions import Fraction
from math import gcd
import exact_model as em

HERE = os.path.dirname(os.path.abspath(__file__))
LO, HI = int(sys.argv[1]), int(sys.argv[2])
MAXCFG = int(sys.argv[3]) if len(sys.argv) > 3 else 3
BRUTE = len(sys.argv) > 4 and sys.argv[4] == "1"


def val(m, q):
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v


def disc(n):
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    a = 3
    while True:
        if all(a % d for d in range(2, a)) and em.jacobi(a, n) == -1:
            return a
        a += 2


def scalar_anchors(n, b):
    """[(q, v, g)] or None if the base proves n composite in step 3"""
    out = []
    for q, v in sorted(em.factorize(n - 1).items()):
        g = pow(b, (n - 1) // q ** v, n)
        x = pow(g, q ** (v - 1), n)
        if pow(x, q, n) != 1:
            return None
        if q == 2:
            if x != n - 1:
                return None
            out.append((q, v, g))
            continue
        if x == 1:
            continue
        if gcd(x - 1, n) != 1:
            return None
        out.append((q, v, g))
    return out


def torus_anchors(n, c, t):
    R = em.Ring(n, c)
    z0 = (t, 1)
    if gcd(R.norm(z0), n) != 1:
        return None
    u0 = R.mul(R.conj(z0), R.inv(z0))
    out = []
    for q, v in sorted(em.factorize(n + 1).items()):
        if q == 2 and n % 4 != 3:
            continue
        g = R.pow(u0, (n + 1) // q ** v)
        x = R.pow(g, q ** (v - 1))
        if R.pow(x, q) != R.one:
            return None
        if q == 2:
            if x != (n - 1, 0):
                return None
            out.append((q, v, g))
            continue
        if x == R.one:
            continue
        if gcd((x[0] - 1) % n, n) != 1:
            return None
        out.append((q, v, g))
    return out


def levels(anch, mode, n, ring=None):
    out = []
    for q, v, g in anch:
        k = v if mode == "full" else 1 if mode == "one" else max(1, v - 1)
        if ring is None:
            out.append((q, k, pow(g, q ** (v - k), n)))
        else:
            out.append((q, k, ring.pow(g, q ** (v - k))))
    return out


cases = viol = mism = attained = 0
maxratio = Fraction(0)
maxwhere = None
for n in range(LO | 1, HI, 2):
    fac = em.factorize(n)
    if len(fac) == 1 and sum(fac.values()) == 1:
        continue
    if all(e % 2 == 0 for e in fac.values()):
        continue
    c = disc(n)
    if gcd(c, n) != 1 or em.jacobi(c, n) != -1:
        continue
    R = em.Ring(n, c)
    om, Om = len(fac), sum(fac.values())
    # distinct scalar configurations
    sconf = {}
    for b in range(2, n - 1):
        if gcd(b, n) != 1:
            continue
        s = scalar_anchors(n, b)
        if s:
            key = tuple((q, v, g) for q, v, g in s)
            sconf.setdefault(key, b)
            if len(sconf) >= MAXCFG:
                break
    tconf = {(): 0}
    for t in range(1, n):
        s = torus_anchors(n, c, t)
        if s:
            key = tuple((q, v, g) for q, v, g in s)
            tconf.setdefault(key, t)
            if len(tconf) >= MAXCFG + 1:
                break
    for skey in sconf:
        for tkey in tconf:
            for mode in ("full", "one", "mixed"):
                scal = levels(skey, mode, n)
                tor = levels(tkey, mode, n, R)
                acc, den, info = em.ring_round_exact(n, c, scal, tor)
                sacc, sden, L = em.scalar_round_exact(n, scal)
                cases += 1
                d = 1
                for q, k, _ in scal:
                    d *= q ** k
                D = 1
                torus_two = any(q == 2 for q, _, _ in tor)
                for q, k, _ in scal:
                    if q == 2 and torus_two:
                        continue
                    D *= q ** k
                for q, k, _ in tor:
                    D *= q ** k
                F = Fraction(info["H"], info["Rstar"])
                p = Fraction(acc, den)
                b1, b2 = F * Fraction(1, D ** (om - 1)), Fraction(1, D ** (Om - 1))
                ps = Fraction(sacc, sden)
                eq = Fraction(L, n - 1) * Fraction(1, d ** (om - 1))
                if p > b1 or p > b2 or ps != eq or ps > Fraction(1, d ** (Om - 1)) or info["defects"]:
                    viol += 1
                    print("VIOLATION", n, fac, c, mode, scal, tor, float(p), float(b1), float(b2), float(ps), float(eq),
                          info["defects"])
                if acc and Fraction(acc, info["Rstar"] // 2) == b1:
                    attained += 1
                rr = p / min(b1, b2)
                if rr > maxratio:
                    maxratio, maxwhere = rr, (n, fac, c, mode, [(q, k) for q, k, _ in scal], [(q, k) for q, k, _ in tor])
                if BRUTE:
                    args = [os.path.join(HERE, "brute_force"), str(n), str(c)]
                    for q, k, h in scal:
                        args += ["S", str(q), str(k), str(h)]
                    for q, k, h in tor:
                        args += ["T", str(q), str(k), str(h[0]), str(h[1])]
                    out = subprocess.run(args, capture_output=True, text=True).stdout.split()
                    jp, jz, jm, Htot, Hminus, bacc, bsacc = (int(x) for x in out)
                    if not (bacc == acc and jz + jm == den and Htot == info["H"] and bsacc == sacc and jp == jm):
                        mism += 1
                        print("MISMATCH model/brute", n, c, mode, scal, tor, (bacc, acc), (jz + jm, den),
                              (Htot, info["H"]), (bsacc, sacc))
print(f"range [{LO},{HI}): {cases} anchor configurations, {viol} violations of Lemma 2/3, "
      f"{mism} model/brute-force mismatches, bound F*D^(1-omega) attained (relative to |R*|/2) in {attained}; "
      f"largest p_ring / min(F D^(1-w), D^(1-W)) = {float(maxratio):.6f} at {maxwhere}")
