#!/usr/bin/env python3
"""Reviewer's own check of the table of Lemma 4 (Damgard-Frandsen, Lemma 36).

Part 1 (formula): for every odd non-square composite n < LIMIT with Omega <= 4 and every
sign vector chi with prod chi_i^e_i = -1, F = prod |H_i| / |R_i^*| with the local counts of
Damgard-Frandsen Lemma 26 (|H_i| = gcd(n/p - 1, p^2 - 1) inert, gcd(n^2/p^2 - 1, p - 1) split;
|R_i^*| = p^(2(e-1)) (p-1)(p-chi)), compared with the table in exact integers:
     F <= 2^tau n^(-a/b)   <=>   (prod h)^b * n^a <= 2^(tau b) * (prod |R_i^*|)^b
Part 2 (enumeration): for small n and the c that A4 would choose (and one more c), |H| and
|R^*| are counted by running over every element of R; the result is compared with the
formula of part 1.  This checks that the cited local counts describe A4's H.

usage: df36_check.py [LIMIT=1000000] [ENUM_LIMIT=130]
"""
import sys
from math import gcd
from itertools import product

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
ENUM = int(sys.argv[2]) if len(sys.argv) > 2 else 130
ROW = {(2, 2): (1, 2, 3), (3, 1): (0, 4, 3), (3, 2): (0, 2, 3), (3, 3): (1, 2, 5),
       (4, 2): (1, 10, 9), (4, 3): (1, 2, 3), (4, 4): (1, 2, 15)}

spf = list(range(LIMIT + 1))
i = 2
while i * i <= LIMIT:
    if spf[i] == i:
        for j in range(i * i, LIMIT + 1, i):
            if spf[j] == j:
                spf[j] = i
    i += 1

def factor(n):
    f = []
    while n > 1:
        p, e = spf[n], 0
        while n % p == 0:
            n //= p
            e += 1
        f.append((p, e))
    return f

def local(n, p, e, chi):
    if chi == -1:
        h = gcd(n // p - 1, p * p - 1)
    else:
        h = gcd((n // p) ** 2 - 1, p - 1)
    return h, p ** (2 * (e - 1)) * (p - 1) * (p - chi)

viol = pairs = 0
worst = {}
for n in range(9, LIMIT, 2):
    f = factor(n)
    Om = sum(e for _, e in f)
    if Om < 2 or Om > 4 or all(e % 2 == 0 for _, e in f):
        continue
    om = len(f)
    tau, a, b = ROW[(Om, om)]          # KeyError here would mean a class outside the table
    for chi in product((1, -1), repeat=om):
        s = 1
        for (p, e), x in zip(f, chi):
            if e & 1:
                s *= x
        if s != -1:
            continue
        H = Rs = 1
        for (p, e), x in zip(f, chi):
            h, r = local(n, p, e, x)
            H *= h
            Rs *= r
        pairs += 1
        lhs, rhs = H ** b * n ** a, (1 << (tau * b)) * Rs ** b
        if lhs > rhs:
            viol += 1
            if viol <= 20:
                print("VIOLATION", n, f, chi)
        ratio = (lhs / rhs) ** (1.0 / b)       # F / bound
        if (Om, om) not in worst or ratio > worst[(Om, om)][0]:
            worst[(Om, om)] = (ratio, n, f, chi)
print("part 1: %d pairs (n, chi) with n < %d, violations %d" % (pairs, LIMIT, viol))
for k in sorted(worst):
    print("   row (Omega,omega)=%s: max F/bound = %.4f at n=%d %s chi=%s" % (k, *worst[k]))

# ---- part 2: enumeration of R for small n
def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0

def rmul(x, y, c, n):
    return ((x[0] * y[0] + c * x[1] * y[1]) % n, (x[0] * y[1] + x[1] * y[0]) % n)

def rpow(x, e, c, n):
    r = (1, 0)
    while e:
        if e & 1:
            r = rmul(r, x, c, n)
        x = rmul(x, x, c, n)
        e >>= 1
    return r

def a4_c(n):
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    q = 2
    while True:
        if all(q % t for t in range(2, int(q ** 0.5) + 1)) and jacobi(q, n) == -1:
            return q
        q += 1

mism = cases = 0
for n in range(9, ENUM, 2):
    f = factor(n)
    if len(f) == 1 and f[0][1] == 1:
        continue
    if all(e % 2 == 0 for _, e in f):
        continue
    cs = [a4_c(n)]
    extra = next((c for c in range(3, 4 * n) if jacobi(c, n) == -1 and c not in cs), None)
    if extra:
        cs.append(extra)
    for c in cs:
        assert jacobi(c, n) == -1
        Hc = Rc = 0
        for x0 in range(n):
            for x1 in range(n):
                nm = (x0 * x0 - c * x1 * x1) % n
                if gcd(nm, n) != 1:
                    continue
                Rc += 1
                if rpow((x0, x1), n, c, n) == (x0, (-x1) % n):
                    Hc += 1
        H = Rs = 1
        for p, e in f:
            h, r = local(n, p, e, jacobi(c, p))
            H *= h
            Rs *= r
        cases += 1
        if (H, Rs) != (Hc, Rc):
            mism += 1
            print("ENUM MISMATCH n=%d c=%d formula (%d,%d) enumerated (%d,%d)" % (n, c, H, Rs, Hc, Rc))
        Om, om = sum(e for _, e in f), len(f)
        if Om <= 4:
            tau, a, b = ROW[(Om, om)]
            if Hc ** b * n ** a > (1 << (tau * b)) * Rc ** b:
                mism += 1
                print("ENUM TABLE VIOLATION n=%d c=%d" % (n, c))
print("part 2: %d pairs (n, c) with n < %d enumerated over all of R, mismatches %d" % (cases, ENUM, mism))
sys.exit(1 if viol or mism else 0)
