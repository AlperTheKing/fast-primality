#!/usr/bin/env python3
"""Tiny literal re-implementation of the torus count of torus_lifted.c for single (n, c):
every z in R = (Z/n)[X]/(X^2-c) is inspected (n^2 elements), H = {units z : z^n = conj(z)},
torus anchors of order q^j straight from the Definition over all of T, lifted condition as worded.
usage: torus_lifted_check.py n c [n c ...]   prints lines 'U n c q v j rep count |H|' like torus_lifted -v"""
import sys
from math import gcd

def mul(x, y, n, c):
    return ((x[0]*y[0] + x[1]*y[1]*c) % n, (x[0]*y[1] + x[1]*y[0]) % n)

def rpow(x, e, n, c):
    r = (1, 0)
    while e:
        if e & 1: r = mul(r, x, n, c)
        x = mul(x, x, n, c); e >>= 1
    return r

def factor(n):
    f, d = [], 2
    while d*d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0: n //= d; e += 1
            f.append((d, e))
        d += 1
    if n > 1: f.append((n, 1))
    return f

def run(n, c):
    cm = c % n
    norm = lambda z: (z[0]*z[0] - cm*z[1]*z[1]) % n
    conj = lambda z: (z[0], (-z[1]) % n)
    H = [z for z in ((a, b) for a in range(n) for b in range(n)) if gcd(norm(z), n) == 1 and rpow(z, n, n, cm) == conj(z)]
    T = [z for z in ((a, b) for a in range(n) for b in range(n)) if norm(z) == 1]
    for q, v in factor(n + 1):
        if q == 2: continue
        ys = []
        for z in H:
            inv = pow(norm(z), -1, n)
            zc = conj(z); u = mul(zc, zc, n, cm); u = (u[0]*inv % n, u[1]*inv % n)
            ys.append(rpow(u, (n + 1)//q**v, n, cm))
        for j in range(1, v + 1):
            qj = q**j
            anch = [g for g in T if rpow(g, qj, n, cm) == (1, 0) and gcd(rpow(g, qj//q, n, cm)[0] - 1, n) == 1]
            seen = set()
            for g in anch:
                if g in seen: continue
                G = [rpow(g, k, n, cm) for k in range(qj)]
                gens = {x for x in G if len({rpow(x, k, n, cm) for k in range(qj)}) == qj}
                seen |= gens
                Gs = set(G)
                cnt = 0
                for y in ys:
                    if rpow(y, q**v, n, cm) != (1, 0): continue
                    l = 0
                    while rpow(y, q**(j + l), n, cm) != (1, 0): l += 1
                    t = rpow(y, q**l, n, cm)
                    if t in Gs and (l == 0 or t in gens): cnt += 1
                rep = min(x[0]*n + x[1] for x in gens)
                print("U %d %d %d %d %d %d %d %d" % (n, c, q, v, j, rep, cnt, len(H)))

args = [int(x) for x in sys.argv[1:]]
for i in range(0, len(args), 2):
    run(args[i], args[i+1])
