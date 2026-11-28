#!/usr/bin/env python3
"""class_max.py -- the short-base bounds of SPEC 2.5 as functions of delta (exact rationals).

  * which class row carries the maximum of f(A) f(C)^(m-1), on a grid over 0 <= delta <= 1/3;
  * the values at delta = 4e-4;
  * the largest delta for which each bound stays <= 1e-4 (the margin left to the delta lemma).
"""
from fractions import Fraction as Fr


def f(x, d):
    return x + 2 * (1 - x) * d / (1 - d)


PHI4 = {"r=1 (1/25,1/25)": (Fr(1, 25), Fr(1, 25)), "r=2 sqfree D>=4 (1/8,1/16)": (Fr(1, 8), Fr(1, 16)),
        "r=2 non-sqfree (1/10,1/20)": (Fr(1, 10), Fr(1, 20)), "r=3 (1/4,1/16)": (Fr(1, 4), Fr(1, 16)),
        "r>=4 (1/8,1/64)": (Fr(1, 8), Fr(1, 64))}
PHI8 = {"r=1 (1/289,1/289)": (Fr(1, 289), Fr(1, 289)), "r=2 sqfree D>=6 (1/12,1/48)": (Fr(1, 12), Fr(1, 48)),
        "r=2 non-sqfree (1/34,1/136)": (Fr(1, 34), Fr(1, 136)), "r=3 (1/4,1/64)": (Fr(1, 4), Fr(1, 64)),
        "r>=4 (1/8,1/512)": (Fr(1, 8), Fr(1, 512))}
SPEC8 = {"(1/25,1/25)": (Fr(1, 25), Fr(1, 25)), "(1/10,1/40)": (Fr(1, 10), Fr(1, 40)), "(1/4,1/64)": (Fr(1, 4), Fr(1, 64))}


def bound(rows, m, d):
    return max((f(A, d) * f(C, d) ** (m - 1), name) for name, (A, C) in rows.items())


def argmax_ranges(rows, m, label):
    grid = [Fr(i, 30000) for i in range(0, 10000)]          # 0 .. 1/3 (at delta = 1/3 every f(x) equals 1)
    prev, start = None, None
    out = []
    for d in grid:
        name = bound(rows, m, d)[1]
        if name != prev:
            if prev is not None:
                out.append((start, d, prev))
            prev, start = name, d
    out.append((start, grid[-1], prev))
    print("%s: maximal row on the grid delta = i/30000, 0 <= i < 10000:" % label)
    for a, b, name in out:
        print("     %.6f <= delta <= %.6f : %s" % (float(a), float(b), name))


def threshold(fn):
    lo, hi = Fr(0), Fr(1, 3)
    for _ in range(80):
        mid = (lo + hi) / 2
        if fn(mid) <= Fr(1, 10000):
            lo = mid
        else:
            hi = mid
    return float(lo)


argmax_ranges(PHI4, 4, "Phi4, classes of Corollary 3.3")
argmax_ranges(PHI8, 3, "Phi8, classes of Corollary 3.4")
argmax_ranges(SPEC8, 3, "Phi8, the three pairs of SPEC 2.5")
d = Fr(4, 10000)
print("values at delta = 4e-4:")
print("   S7   (1/4 + delta)^7            %.6e" % float((Fr(1, 4) + d) ** 7))
print("   S7   (1/4 + 3 delta/4)^7        %.6e" % float((Fr(1, 4) + 3 * d / 4) ** 7))
print("   Phi4 f(1/4) f(1/16)^3           %.6e" % float(bound(PHI4, 4, d)[0]))
print("   Phi8 true classes               %.6e  (%s)" % (float(bound(PHI8, 3, d)[0]), bound(PHI8, 3, d)[1]))
print("   Phi8 SPEC pairs                 %.6e  (%s)" % (float(bound(SPEC8, 3, d)[0]), bound(SPEC8, 3, d)[1]))
print("largest delta with bound <= 1e-4:")
print("   S7   (1/4 + delta)^7            %.6f" % threshold(lambda x: (Fr(1, 4) + x) ** 7))
print("   S7   (1/4 + 3 delta/4)^7        %.6f" % threshold(lambda x: (Fr(1, 4) + 3 * x / 4) ** 7))
print("   Phi4 f(1/4) f(1/16)^3           %.6f" % threshold(lambda x: bound(PHI4, 4, x)[0]))
print("   Phi8 true classes               %.6f" % threshold(lambda x: bound(PHI8, 3, x)[0]))
print("   Phi8 SPEC pairs                 %.6f" % threshold(lambda x: bound(SPEC8, 3, x)[0]))
print("largest delta with bound <= 7e-5 (the figure quoted in SPEC 2.5):")
for name, fn in (("S7 (1/4+delta)^7", lambda x: (Fr(1, 4) + x) ** 7), ("Phi4", lambda x: bound(PHI4, 4, x)[0]),
                 ("Phi8 true classes", lambda x: bound(PHI8, 3, x)[0]), ("Phi8 SPEC pairs", lambda x: bound(SPEC8, 3, x)[0])):
    lo, hi = Fr(0), Fr(1, 3)
    for _ in range(80):
        mid = (lo + hi) / 2
        if fn(mid) <= Fr(7, 100000):
            lo = mid
        else:
            hi = mid
    print("   %-30s %.6f" % (name, float(lo)))
# elementary improvement of the product bound (see joint.py): q f(C)^m + (f(A) - q f(C))^m
for name, A, C, m in (("Phi4", Fr(1, 4), Fr(1, 16), 4), ("Phi8", Fr(1, 4), Fr(1, 64), 3)):
    for dd in (Fr(4, 10000), Fr(807, 1000000)):
        fa, fc = f(A, dd), f(C, dd)
        q = fa // fc
        print("   %s delta=%g: product f(A)f(C)^(m-1) = %.6e; elementary refinement q f(C)^m + (f(A)-q f(C))^m = %.6e (q=%d)"
              % (name, float(dd), float(fa * fc ** (m - 1)), float(q * fc ** m + (fa - q * fc) ** m), q))

# ---------------------------------------------------------------------------------------------
# Proof that the row r = 3 carries the maximum for EVERY delta in [0, 1/3) (the audit checked a grid).
# With eps = 1 - 2 delta/(1 - delta) in (0, 1]:  f(x) = 1 - (1 - x) eps.  All rows other than
# (1/12, 1/48) of Phi8 are dominated termwise by the row r = 3.  For that row,
#   (1 - a e)(1 - b e)^2 - (1 - a' e)(1 - b' e)^2 = e * q(e),  a = 3/4, b = 63/64, a' = 11/12, b' = 47/48,
# with q quadratic; q > 0 on [0, 1] because its vertex lies to the right of 1 and q(1) > 0.
a, b, a2, b2 = Fr(3, 4), Fr(63, 64), Fr(11, 12), Fr(47, 48)
c0 = (a2 + 2 * b2) - (a + 2 * b)
c1 = (2 * a * b + b * b) - (2 * a2 * b2 + b2 * b2)
c2 = a2 * b2 * b2 - a * b * b
vertex = -c1 / (2 * c2)
q1 = c0 + c1 + c2
print("row (1/12,1/48) against row (1/4,1/64): difference = eps * q(eps), q(eps) = %s + (%s) eps + %s eps^2" % (c0, c1, c2))
print("   leading coefficient %s > 0, vertex at eps = %s = %.6f > 1, q(1) = %s = %.3e > 0  ->  q > 0 on [0,1]: %s"
      % (c2, vertex, float(vertex), q1, float(q1), c2 > 0 and vertex > 1 and q1 > 0))
for name, (A, C) in PHI8.items():
    if name.startswith("r=3") or name.startswith("r=2 sqfree"):
        continue
    assert A <= Fr(1, 4) and C <= Fr(1, 64), name
for name, (A, C) in PHI4.items():
    assert A <= Fr(1, 4) and C <= Fr(1, 16), name
print("   all other rows are dominated termwise (A <= 1/4 and C <= 1/64, resp. 1/16): True")
