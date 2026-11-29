#!/usr/bin/env python3
"""Numerical check of the cited bound (Damgard-Frandsen, Lemma 36) as used by A4.

For an odd non-square n = prod p_i^e_i and a sign vector chi (chi_i = (c/p_i)) with
prod chi_i^e_i = -1 the Frobenius kernel H = {z in R^* : z^n = conj(z)} has
  |H_i| = gcd(n - p, p^2 - 1)  (inert)      |H_i| = gcd(n^2 - 1, p - 1)  (split)
and |R_i^*| = p^(2(e-1)) (p - 1)(p - chi).  The script evaluates F = |H|/|R^*| for
every such (n, chi) with Omega <= 4 below the limit and compares with the table
  (2,2): 2 n^-2/3   (3,1): n^-4/3   (3,2): n^-2/3   (3,3): 2 n^-2/5
  (4,2): 2 n^-10/9  (4,3): 2 n^-2/3 (4,4): 2 n^-2/15
It also records the largest F * n^(exponent) seen per row.
"""
import itertools, sys
from fractions import Fraction
from math import gcd

ROW = {(2, 2): (2, Fraction(2, 3)), (3, 1): (1, Fraction(4, 3)), (3, 2): (1, Fraction(2, 3)), (3, 3): (2, Fraction(2, 5)),
       (4, 2): (2, Fraction(10, 9)), (4, 3): (2, Fraction(2, 3)), (4, 4): (2, Fraction(2, 15))}
lim = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
spf = list(range(lim + 1))
for i in range(2, int(lim ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, lim + 1, i):
            if spf[j] == j:
                spf[j] = i
worst = {}
viol = 0
count = 0
for n in range(9, lim + 1, 2):
    m, fac = n, []
    while m > 1:
        p, e = spf[m], 0
        while m % p == 0:
            m //= p
            e += 1
        fac.append((p, e))
    Om = sum(e for _, e in fac)
    w = len(fac)
    if Om < 2 or Om > 4 or all(e % 2 == 0 for _, e in fac):
        continue
    coef, ex = ROW[(Om, w)]
    for chi in itertools.product((1, -1), repeat=w):
        s = 1
        for (p, e), x in zip(fac, chi):
            if e % 2:
                s *= x
        if s != -1:
            continue
        F = Fraction(1)
        for (p, e), x in zip(fac, chi):
            h = gcd(n - p, p * p - 1) if x == -1 else gcd(n * n - 1, p - 1)
            F *= Fraction(h, p ** (2 * (e - 1)) * (p - 1) * (p - x))
        count += 1
        # F <= coef * n^(-a/b)  <=>  F^b * n^a <= coef^b
        a, b = ex.numerator, ex.denominator
        lhs = F ** b * n ** a
        if lhs > coef ** b:
            viol += 1
            if viol <= 20:
                print("VIOLATION", n, fac, chi, float(F), float(coef) * n ** (-a / b))
        ratio = float(lhs) ** (1.0 / b)
        if (Om, w) not in worst or ratio > worst[(Om, w)][0]:
            worst[(Om, w)] = (ratio, n, fac, chi)
print(f"checked {count} pairs (n, chi) below {lim}; violations {viol}")
for k in sorted(worst):
    r, n, fac, chi = worst[k]
    print(f"  row {k}: max F * n^({ROW[k][1]}) = {r:.4f} (allowed {ROW[k][0]}) at n={n} {fac} chi={chi}")
sys.exit(1 if viol else 0)
