#!/usr/bin/env python3
"""The clause "when l >= 1, y^(q^l) generates <g>" of the lifted condition: is it ever the deciding one?
For every y with l >= 1 (l least with y^(q^(j+l)) = 1) the element t = y^(q^l) is tested for
order exactly q^j.  If that always holds, 't in <g>' already implies 't generates <g>' (|<g>| = q^j),
so the clause never rejects anything.  Checked (a) in the abstract groups prod Z/q^(b_i) with
|S| <= 200000, (b) in (Z/n)^* for every odd composite non-square n < 6000, y = b^((n-1)/q^v)."""
from itertools import product

def factor(n):
    f, d = [], 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d; e += 1
            f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1: f.append((n, 1))
    return f

tested = bad = 0
for q in (3, 5, 7):
    for w in (1, 2, 3):
        for b in product((1, 2, 3), repeat=w):
            mods = [q ** x for x in b]
            size = 1
            for m in mods: size *= m
            if size > 200000: continue
            for j in range(1, min(b) + 1):
                for y in product(*[range(m) for m in mods]):
                    l = 0
                    while any((q ** (j + l) * yi) % m for yi, m in zip(y, mods)): l += 1
                    if l >= 1:
                        t = [(q ** l * yi) % m for yi, m in zip(y, mods)]
                        tested += 1
                        if not any((q ** (j - 1) * ti) % m for ti, m in zip(t, mods)): bad += 1
print("abstract: elements with l >= 1: %d, of these y^(q^l) of order below q^j: %d" % (tested, bad))
tested = bad = 0
for n in range(9, 6000, 2):
    fac = factor(n)
    if len(fac) == 1 and fac[0][1] == 1: continue
    r = int(n ** 0.5)
    if r * r == n or (r + 1) * (r + 1) == n: continue
    for q, v in factor(n - 1):
        if q == 2 or any((p - 1) % q for p, _ in fac): continue
        for bb in range(1, n):
            y = pow(bb, (n - 1) // q ** v, n)
            if pow(y, q ** v, n) != 1: continue
            for j in range(1, v + 1):
                l = 0
                while pow(y, q ** (j + l), n) != 1: l += 1
                if l >= 1:
                    tested += 1
                    if pow(y, q ** (l + j - 1), n) == 1: bad += 1
print("(Z/n)^*, n < 6000: (n,q,j,b) with l >= 1: %d, of these y^(q^l) of order below q^j: %d" % (tested, bad))
