#!/usr/bin/env python3
"""Check atk_nt.local_inert / local_split against direct enumeration of all local pairs mod p,
for given (n, p) with p | n: every element of F_{p^2} outside F_p (inert) and every ordered pair of
distinct alpha, beta in F_p^* (split), with S3, S4 and the level of x^s computed from the definition.

  python3 atk_localcheck.py
"""
import math
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_nt as T
from sympy import isprime, nextprime

rng = random.Random(3)


def level_direct(u_pow, s, r, one, minus_one, mul):
    """u_pow(e) returns x^e; level of x^s: -1, j, or None (j up to r - 1)."""
    u = u_pow(s)
    if u == one:
        return -1
    for j in range(0, r):
        if u == minus_one:
            return j
        u = mul(u, u)
    return None


def direct(n, p):
    r = T.v2(n * n - 1)
    s = (n * n - 1) >> r
    h = (n + 1) // 2
    nu = T.nonresidue(p, rng)
    inert = {}
    mul2 = lambda u, v: T.f2mul(u, v, p, nu)
    for x0 in range(p):
        for x1 in range(1, p):
            x = (x0, x1)
            N = (x0 * x0 - nu * x1 * x1) % p          # norm x^(p+1) = -c
            w = T.f2pow(x, h, p, nu)
            if w[1] != 0:
                continue                               # S3
            if T.f2pow(x, n + 1, p, nu) != (N, 0):
                continue                               # S4
            lev = level_direct(lambda e: T.f2pow(x, e, p, nu), s, r, (1, 0), (p - 1, 0), mul2)
            epsc = 1 if pow(N, (p - 1) // 2, p) == 1 else -1
            key = (epsc, lev, (2 * x0) % p == 0)
            inert[key] = inert.get(key, 0) + 1
    split = {}
    mul1 = lambda u, v: (u[0] * v[0] % p, u[1] * v[1] % p)
    for al in range(1, p):
        for be in range(1, p):
            if al == be:
                continue
            if pow(al, h, p) != pow(be, h, p):
                continue                               # S3
            ab = al * be % p
            if pow(al, n + 1, p) != ab or pow(be, n + 1, p) != ab:
                continue                               # S4
            lev = level_direct(lambda e: (pow(al, e, p), pow(be, e, p)), s, r, (1, 1), (p - 1, p - 1), mul1)
            epsc = 1 if pow(ab, (p - 1) // 2, p) == 1 else -1
            key = (epsc, lev, (al + be) % p == 0)
            split[key] = split.get(key, 0) + 1
    return ({k: v // 2 for k, v in inert.items()}, {k: v // 2 for k, v in split.items()},
            all(v % 2 == 0 for v in inert.values()), all(v % 2 == 0 for v in split.values()))


cases = []
for p in (311, 521, 1019):
    # twin-type, q = m(p+1)+1, q = m(p-1)-1, q = m(p^2-1)/8 + 1, a random cofactor of 40 bits
    for kind, qq in (('q=p+2', p + 2), ('q=m(p+1)+1', None), ('q=m(p-1)-1', None), ('q=m(p^2-1)/8+1', None), ('random', None)):
        if kind == 'q=m(p+1)+1':
            qq = next(m * (p + 1) + 1 for m in range(100, 10 ** 6) if isprime(m * (p + 1) + 1))
        elif kind == 'q=m(p-1)-1':
            qq = next(m * (p - 1) - 1 for m in range(100, 10 ** 6) if isprime(m * (p - 1) - 1))
        elif kind == 'q=m(p^2-1)/8+1':
            qq = next(m * (p * p - 1) // 8 + 1 for m in range(3, 10 ** 6) if isprime(m * (p * p - 1) // 8 + 1))
        elif kind == 'random':
            qq = nextprime(rng.randrange(1 << 39, 1 << 40))
        if not isprime(qq):
            continue
        if p == 1019 and kind not in ('q=p+2', 'q=m(p^2-1)/8+1'):
            continue                      # keep the run short: 1019^2 elements per local enumeration
        cases.append((kind, p, qq))
bad = 0
for kind, p, q in cases:
    n = p * q
    ti, _ = T.local_inert(n, p)
    ts = T.local_split(n, p)
    di, ds, ei, es = direct(n, p)
    clean = lambda d: {k: v for k, v in d.items() if v}
    ok = clean(ti) == clean(di) and clean(ts) == clean(ds) and ei and es
    bad += (not ok)
    print('%-16s p=%d q=%d: inert passing %d, split passing %d, %s' % (
        kind, p, q, sum(di.values()), sum(ds.values()), 'equal' if ok else 'MISMATCH %s %s %s %s' % (ti, di, ts, ds)), flush=True)
print('local tables checked:', len(cases), 'mismatches:', bad)
