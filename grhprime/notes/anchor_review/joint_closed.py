#!/usr/bin/env python3
"""joint_closed.py -- closed forms behind the table of anchor_review.md, section 4.3.

For the anchored test Phi(k, m) on an N with n anchor sets, first-round mass A and
later-round mass C (uniform), under the hypothesis |E chi| <= delta (delta <= 1/3):
  * single-tilt law (density 1 - delta + 2 delta J + delta h 1_E(O0), O0 one anchor set,
    h = 2/C the index of the subgroup of which E(O0) is a coset): feasible by the argument of
    the audit's Proposition 6.3(b) (its character means are delta for J, delta chi(g) for the
    other characters trivial on that subgroup, 0 otherwise); its acceptance is
        f(C)^m + (n - 1) (C (1 - 3 delta)/(1 - delta))^m,
    because the other anchor sets keep the density 1 - 3 delta on G^-;
  * elementary upper bound  q f(C)^m + (f(A) - q f(C))^m,  q = floor(f(A)/f(C))
    (maximum of the convex function sum x_O^m over 0 <= x_O <= f(C), sum x_O <= f(A));
  * the audit's product bound f(A) f(C)^(m-1).
Exact rational arithmetic.  joint.py computes the same single-tilt values numerically from
the law itself (and checks its character means), for the moduli where it was run.
"""
from fractions import Fraction as F


def row(A, C, n, m, d):
    f = lambda x: x + 2 * (1 - x) * d / (1 - d)
    tilt = f(C) ** m + (n - 1) * (C * (1 - 3 * d) / (1 - d)) ** m
    q = f(A) // f(C)
    elem = q * f(C) ** m + (f(A) - q * f(C)) ** m
    return A * C ** (m - 1), tilt, elem, f(A) * f(C) ** (m - 1)


CASES = [("29341, Phi4 (k=2, m=4), r=3", F(1, 4), F(1, 16), 4, 4),
         ("85, Phi4, r=2, D=4", F(1, 8), F(1, 16), 2, 4),
         ("1649, Phi8 (k=3, m=3), r=2, D=6", F(1, 12), F(1, 48), 4, 3),
         ("410041, Phi8, r=3", F(1, 4), F(1, 64), 16, 3)]

if __name__ == "__main__":
    for name, A, C, n, m in CASES:
        for d in (F(4, 10000), F(807, 1000000), F(5, 1000), F(5, 100)):
            u, t, e, p = row(A, C, n, m, d)
            assert u <= t <= e <= p
            print("%-34s delta=%-9g uniform %.6e  single-tilt (feasible) %.6e  elementary %.6e  product %.6e"
                  % (name, float(d), u, t, e, p))
