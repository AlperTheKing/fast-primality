#!/usr/bin/env python3
"""calc.py -- referee's exact-probability calculators (own code; nothing from the audit).

Three independent levels, all returning the same record so they can be compared:

  T1  bf.c / naive_ref.py : every base enumerated, no theory (separate programs).
  T2  crt_record()        : every residue modulo each prime power enumerated by
                            localbf.c; the global counts are assembled with the
                            Chinese remainder theorem only.
  T3  formula_record()    : the closed formulas under review (Monier's count, the
                            index of H, D, and 2^((1-r)(1+k(m-1)))/D^m).

A record is a dict with the fields of a bf.c line; line_of() prints it in the
bf.c format, so equality of calculators is equality of strings.

All arithmetic is exact (Python integers and Fractions).
"""
import os
import subprocess
import sys
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod

HERE = os.path.dirname(os.path.abspath(__file__))
KCAP = 24

# ----------------------------------------------------------------------------
# primality and factoring
# ----------------------------------------------------------------------------
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
# The first twelve primes as strong-test bases are a proof of primality for
# n < 318665857834031151167461 (Sorenson and Webster, "Strong pseudoprimes to
# twelve prime bases", Math. Comp. 86 (2017) 985-1003).  Above that limit this
# routine is only a probable-prime test (40 further bases); callers say so.
MR_PROVEN_LIMIT = 318665857834031151167461


def is_prime(n):
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = _MR_BASES if n < MR_PROVEN_LIMIT else _MR_BASES + tuple(range(41, 200, 4))
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def trial_prime(n):
    """primality by trial division (certificate-free, slow; for n up to ~10^13)"""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            return False
        f += 2
    return True


def _rho(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        x = y = 2
        dd = 1
        f = lambda v: (v * v + c) % n
        while dd == 1:
            x = f(x)
            y = f(f(y))
            dd = gcd(abs(x - y), n)
        if dd != n:
            return dd
        c += 1


def factor(n):
    """factorisation as dict prime -> exponent (trial division, then Pollard rho)"""
    fac = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
    f = 41
    while f * f <= n and f < 200000:
        while n % f == 0:
            fac[f] = fac.get(f, 0) + 1
            n //= f
        f += 2
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            fac[m] = fac.get(m, 0) + 1
            continue
        r = isqrt(m)
        if r * r == m:
            stack += [r, r]
            continue
        dd = _rho(m)
        stack += [dd, m // dd]
    return dict(sorted(fac.items()))


def v2(n):
    return (n & -n).bit_length() - 1


def is_square(n):
    r = isqrt(n)
    return r * r == n


_PRIMES_997 = [p for p in range(2, 998) if all(p % f for f in range(2, isqrt(p) + 1))]


def prescreen(N, trial=997):
    """SPEC 2.2 in its order.  Returns ('composite', reason) or ('branch', name)."""
    if N % 2 == 0:
        return ("composite", "even")
    for p in _PRIMES_997:
        if p > trial:
            break
        if N % p == 0:
            return ("composite", "trial:%d" % p)
    if is_square(N):
        return ("composite", "square")
    if is_square(8 * N + 1):
        return ("composite", "8N+1")
    if N % 8 == 1 and is_square(16 * N + 9):
        return ("composite", "16N+9")
    return ("branch", "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7"))


# ----------------------------------------------------------------------------
# T3: the closed formulas under review
# ----------------------------------------------------------------------------
def structure(N, fac):
    s = v2(N - 1)
    d = (N - 1) >> s
    ps = sorted(fac)
    r = len(ps)
    ts = [v2(p - 1) for p in ps]
    us = [(p - 1) >> t for p, t in zip(ps, ts)]
    gs = [gcd(d, u) for u in us]
    t = min(ts)
    G = prod(gs)
    L = (1 + (2 ** (r * t) - 1) // (2 ** r - 1)) * G                       # Monier
    idxH = 2 ** (r - 1) * prod(2 ** (ti - t) * p ** (fac[p] - 1) * (u // g)
                                 for p, ti, u, g in zip(ps, ts, us, gs))
    if all(ti >= s for ti in ts):
        D = prod(p ** (fac[p] - 1) * 2 ** (ti - s) * (u // g) for p, ti, u, g in zip(ps, ts, us, gs))
    else:
        D = None
    phi = prod(p ** (fac[p] - 1) * (p - 1) for p in ps)
    return dict(N=N, s=s, d=d, r=r, ps=ps, es=[fac[p] for p in ps], ts=ts, us=us, gs=gs, t=t,
                G=G, L=L, idxH=idxH, D=D, phi=phi)


def formula_acc(st, k, m):
    """claimed exact acceptance probability of the m-round anchored test at level k
    (bases uniform on the units of Jacobi symbol -1); needs 2^k | N-1, N not a square"""
    if st["D"] is None:
        return Fraction(0)
    r = st["r"]
    return Fraction(1, 2 ** ((r - 1) * (1 + k * (m - 1))) * st["D"] ** m)


def formula_record(N, fac):
    st = structure(N, fac)
    s, r, G = st["s"], st["r"], st["G"]
    square = all(e % 2 == 0 for e in fac.values())
    rec = dict(N=N, s=s, phi=st["phi"], M=0 if square else st["phi"] // 2, L=st["L"],
               nE1=0, nE1p=0, emis=0, levels={})
    ok = st["D"] is not None
    if ok:
        rec["nE1"] = 2 ** ((s - 1) * r) * G
    for k in range(2, min(s, KCAP) + 1):
        if ok:
            S = 2 ** (k - 1) * 2 ** ((s - k) * r) * G
            norb = 2 ** ((k - 1) * (r - 1))
            nval = 2 ** ((k - 1) * r)
            rec["levels"][k] = dict(norb=norb, smin=S, smax=S, nval=nval, bad=0,
                                    lit=(norb * S ** 4 if k == 2 else norb * S ** 3 if k == 3 else 0),
                                    sum2=norb * S ** 2, sum3=norb * S ** 3, sum4=norb * S ** 4)
        else:
            rec["levels"][k] = dict(norb=0, smin=0, smax=0, nval=0, bad=0, lit=0, sum2=0, sum3=0, sum4=0)
    return rec


# ----------------------------------------------------------------------------
# T2: local enumeration (localbf.c) + Chinese remainder theorem
# ----------------------------------------------------------------------------
def local(p, e, d, s, mode=None):
    q = p ** e
    if mode is None:
        mode = 0 if q <= 3_000_000 else 1
    out = subprocess.run([os.path.join(HERE, "localbf"), str(p), str(e), str(d), str(s), str(mode)],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError("localbf failed: " + out.stderr)
    loc = dict(q=q, p=p, e=e, mode=mode, m={}, lev={})
    for ln in out.stdout.splitlines():
        w = ln.split()
        if w[0] == "units":
            loc["units"], loc["epsp"], loc["epsm"] = int(w[1]), int(w[3]), int(w[5])
        elif w[0] == "x1":
            loc["x1"] = int(w[1])
        elif w[0] == "m":
            loc["m"][int(w[1])] = int(w[2])
        elif w[0] == "half-":
            loc["hp"], loc["hm"] = int(w[1]), int(w[2])
        elif w[0] == "lev":
            k, z, eps, c = int(w[1]), int(w[2]), int(w[3]), int(w[4])
            ent = loc["lev"].setdefault(k, {}).setdefault(z, [0, 0])
            ent[0 if eps > 0 else 1] += c
        elif w[0] == "generator":
            loc["generator"] = int(w[1])
    return loc


def crt_record(N, fac, kmax=None, mode=None, locs=None):
    s = v2(N - 1)
    d = (N - 1) >> s
    ps = sorted(fac)
    if locs is None:
        locs = [local(p, fac[p], d, s, mode) for p in ps]
    r = len(ps)
    phi = prod(l["units"] for l in locs)
    # units with Jacobi symbol -1: sign patterns with product -1
    M = (phi - prod(l["epsp"] - l["epsm"] for l in locs)) // 2
    L = prod(l["x1"] for l in locs) + sum(prod(l["m"][j] for l in locs) for j in range(s))
    tot = prod(l["hp"] + l["hm"] for l in locs)
    dif = prod(l["hp"] - l["hm"] for l in locs)
    rec = dict(N=N, s=s, phi=phi, M=M, L=L, nE1=(tot - dif) // 2, nE1p=(tot + dif) // 2, emis=None,
               levels={}, modes=[l["mode"] for l in locs])
    top = min(s, KCAP, 12) if kmax is None else min(s, kmax)
    for k in range(2, top + 1):
        tabs = [l["lev"].get(k, {}) for l in locs]
        if any(len(t) == 0 for t in tabs):
            rec["levels"][k] = dict(norb=0, smin=0, smax=0, nval=0, bad=0, lit=0, sum2=0, sum3=0, sum4=0)
            continue
        # index the local values by odd exponents of one of them
        idx = []
        for l, t in zip(locs, tabs):
            q = l["q"]
            w = next(iter(t))
            mp = {pow(w, j, q): j for j in range(1, 1 << k, 2)}
            assert len(mp) == 1 << (k - 1), "local anchor of wrong order"
            assert all(z in mp for z in t), "local value outside the odd powers"
            a = {mp[z]: c[0] + c[1] for z, c in t.items()}
            b = {mp[z]: c[0] - c[1] for z, c in t.items()}
            idx.append((a, b))
        odd = list(range(1, 1 << k, 2))
        mod = 1 << k
        Ss = []
        nval = 0
        for rho in product(odd, repeat=r - 1):
            S = 0
            for u in odd:
                js = [u] + [u * x % mod for x in rho]
                pa = prod(idx[i][0].get(js[i], 0) for i in range(r))
                pb = prod(idx[i][1].get(js[i], 0) for i in range(r))
                c = (pa - pb) // 2            # number of global a with these local values and Jacobi symbol -1
                assert (pa - pb) % 2 == 0
                if c:
                    nval += 1
                S += c
            if S:
                Ss.append(S)
        rec["levels"][k] = dict(norb=len(Ss), smin=min(Ss) if Ss else 0, smax=max(Ss) if Ss else 0,
                                nval=nval, bad=0,
                                lit=(sum(S ** 4 for S in Ss) if k == 2 else sum(S ** 3 for S in Ss) if k == 3 else 0),
                                sum2=sum(S ** 2 for S in Ss), sum3=sum(S ** 3 for S in Ss),
                                sum4=sum(S ** 4 for S in Ss))
    return rec


# ----------------------------------------------------------------------------
# common helpers on records
# ----------------------------------------------------------------------------
def line_of(rec, kcap=KCAP):
    out = [rec["N"], rec["s"], rec["phi"], rec["M"], rec["L"], rec["nE1"], rec["nE1p"],
           0 if rec["emis"] is None else rec["emis"]]
    ks = sorted(k for k in rec["levels"] if k <= kcap)
    out.append(len(ks))
    for k in ks:
        lv = rec["levels"][k]
        out += [k, lv["norb"], lv["smin"], lv["smax"], lv["nval"], lv["bad"], lv["lit"],
                lv["sum2"], lv["sum3"], lv["sum4"]]
    return " ".join(str(v) for v in out)


def parse_line(ln):
    w = [int(v) for v in ln.split()]
    rec = dict(N=w[0], s=w[1], phi=w[2], M=w[3], L=w[4], nE1=w[5], nE1p=w[6], emis=w[7], levels={})
    nlev = w[8]
    for i in range(nlev):
        b = 9 + 10 * i
        rec["levels"][w[b]] = dict(norb=w[b + 1], smin=w[b + 2], smax=w[b + 3], nval=w[b + 4], bad=w[b + 5],
                                   lit=w[b + 6], sum2=w[b + 7], sum3=w[b + 8], sum4=w[b + 9])
    return rec


def acc_phi(rec, k, m):
    """exact acceptance probability of the m-round anchored test at level k from a record"""
    if rec["M"] == 0 or k not in rec["levels"]:
        return Fraction(0)
    return Fraction(rec["levels"][k]["sum%d" % m], rec["M"] ** m)


def acc_spec(rec, branch):
    """exact acceptance probability of the SPEC procedure of the given branch,
    bases uniform on the units (S7) / on the units of Jacobi symbol -1 (Phi4, Phi8)"""
    if branch == "S7":
        return Fraction(rec["L"], rec["phi"]) ** 7
    if branch == "Phi4":
        return Fraction(rec["levels"][2]["lit"], rec["M"] ** 4) if rec["M"] else Fraction(0)
    if branch == "Phi8":
        return Fraction(rec["levels"][3]["lit"], rec["M"] ** 3) if rec["M"] else Fraction(0)
    raise ValueError(branch)


if __name__ == "__main__":
    # self-test: T2 and T3 against each other on a few N
    for N in (85, 325, 561, 1649, 2701, 4913, 8911, 18721, 29341, 31417, 410041, 1024651):
        fac = factor(N)
        a, b = line_of(crt_record(N, fac)), line_of(formula_record(N, fac))
        print(N, fac, "T2==T3" if a == b else "MISMATCH\n  " + a + "\n  " + b)
