#!/usr/bin/env python3
"""Reviewer's recomputation of the exponent column of results/random_*_k*.txt.

Each line gives bits, exponent, ring, scalar, ns, nt, dm, dp.  D is rebuilt from dm and dp
(odd parts of both, 2-part of dp when dp is even, else of dm: PROOF.md step 4) and the
exponent of the Theorem is recomputed exactly.  Lines with ns = 0 are fallback lines
(SQFT3 with `ring` rounds): exponent must be floor(log2(331776^t / 16)).
"""
import glob, os, re, sys
from fractions import Fraction
from math import floor
ROWS = [(2, 2, 1, Fraction(2, 3)), (3, 1, 0, Fraction(4, 3)), (3, 2, 0, Fraction(2, 3)), (3, 3, 1, Fraction(2, 5)),
        (4, 2, 1, Fraction(10, 9)), (4, 3, 1, Fraction(2, 3)), (4, 4, 1, Fraction(2, 15))]
def exponent(bits, D, R, d, r):
    best = min(R * max(0, floor(al * (bits - 1)) - tau) + (D ** (R * (om - 1)) * d ** (r * (Om - 1))).bit_length() - 1
               for Om, om, tau, al in ROWS)
    return min(best, (D ** (4 * R) * d ** (4 * r)).bit_length() - 1)
def v2(x):
    return (x & -x).bit_length() - 1
tot = bad = fb = below = 0
for path in sorted(glob.glob(os.path.join(sys.argv[1], "random_*_k*.txt"))):
    K = int(re.search(r"_k(\d+)\.txt", path).group(1))
    n_lines = n_fb = 0
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        bits, E, R, r, ns, nt = int(f[0]), int(f[8]), int(f[9]), int(f[10]), int(f[11]), int(f[12])
        dm = int(f[13]) if f[13] != "-" else 1
        dp = int(f[14]) if f[14] != "-" else 1
        tot += 1; n_lines += 1
        if E < K:
            below += 1
            print("E < K:", path, line.strip()[:160])
        if ns == 0:
            fb += 1; n_fb += 1
            e = (331776 ** R).bit_length() - 1 - 4
        else:
            odd = lambda x: x >> v2(x)
            k2 = v2(dp) if dp % 2 == 0 else v2(dm)
            D = odd(dm) * odd(dp) * 2 ** k2
            e = exponent(bits, D, R, dm, r)
        if e != E:
            bad += 1
            print("MISMATCH", os.path.basename(path), "printed", E, "recomputed", e, "|", line.strip()[:200])
    print("%-28s lines %3d, fallback lines %2d" % (os.path.basename(path), n_lines, n_fb))
print("total lines %d, fallback %d, exponent mismatches %d, E < K: %d" % (tot, fb, bad, below))
