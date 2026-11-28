#!/usr/bin/env python3
"""brute_summary.py FILE... - maxima per procedure straight from the brute-force
tallies (output lines of brute.c), with exact rational arithmetic.

For each odd composite N in the files:
  S7   (N = 3 mod 4): P = (L/phi)^7
  Phi4 (N = 5 mod 8): P = S4(level 2) / M^4
  Phi8 (N = 1 mod 8): P = S3(level 3) / M^3
Screens: square; 8N+1 square; 16N+9 square (only applied when N = 1 mod 8).
Also checks, on every line: Fp = 0 (no unit with Jacobi +1 has a^((N-1)/2) = -1),
W = F and cmin = cmax at every level (the later-round accepting set has the
same size for every anchor), M = phi/2 for non-squares, L <= phi/4 for N != 9.
"""
import sys
from fractions import Fraction
from math import isqrt


def sq(n):
    r = isqrt(n)
    return r * r == n


best = {}       # (proc, lvl) -> [P, firstN, count, eligible]
nlines = nlev = 0
lo, hi = None, 0
for fn in sys.argv[1:]:
    for ln in open(fn):
        parts = ln.split("|")
        N, s, phi, L, M, F, Fp = map(int, parts[0].split())
        nlines += 1
        lo = N if lo is None else min(lo, N)
        hi = max(hi, N)
        assert Fp == 0, N
        assert N == 9 or 4 * L <= phi, N
        is_sq = sq(N)
        assert (M == 0) if is_sq else (2 * M == phi), N
        lev = {}
        for part in parts[1:]:
            k, nanch, W, cmin, cmax, S2, S3, S4 = map(int, part.split())
            assert W == F and cmin == cmax and nanch >= 1, (N, k)
            assert S2 == F * cmax and S3 == F * cmax ** 2 and S4 == F * cmax ** 3
            lev[k] = (cmax, S2, S3, S4)
            nlev += 1
        if N % 4 == 3:
            proc, P = "S7", Fraction(L, phi) ** 7
        elif is_sq:
            continue                                  # rejected by the square screen
        elif N % 8 == 5:
            proc, P = "Phi4", (Fraction(lev[2][3], M ** 4) if F else Fraction(0))
        else:
            proc, P = "Phi8", (Fraction(lev[3][2], M ** 3) if F else Fraction(0))
        tri, q16 = sq(8 * N + 1), sq(16 * N + 9)
        for lvl in (0, 1, 2):
            if lvl >= 1 and tri:
                continue
            if lvl >= 2 and N % 8 == 1 and q16:
                continue
            b = best.setdefault((proc, lvl), [Fraction(-1), 0, 0, 0])
            b[3] += 1
            if P > b[0]:
                b[0], b[1], b[2] = P, N, 1
            elif P == b[0]:
                b[2] += 1

print(f"{nlines} odd composites, {lo} <= N <= {hi}; {nlev} (N, level k) anchor tallies; all line checks passed")
print("| procedure | screens | eligible | maximal acceptance probability | decimal | first N | count |")
print("|---|---|---:|---:|---:|---:|---:|")
names = {0: "square", 1: "square, 8N+1", 2: "square, 8N+1, 16N+9"}
for (proc, lvl), (P, n0, cnt, elig) in sorted(best.items()):
    if proc == "S7":
        root = [Fraction(1, q) for q in range(2, 40) if Fraction(1, q) ** 7 == P]
        txt = f"({root[0]})^7" if root else str(P)
    else:
        txt = str(P)
    print(f"| {proc} | {names[lvl]} | {elig} | {txt} | {float(P):.4e} | {n0} | {cnt} |")
