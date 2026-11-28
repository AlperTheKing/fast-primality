#!/usr/bin/env python3
"""Check atk_nt.exact_counts against full enumeration with the plain evaluation of atk_rqft.py
for every squarefree odd composite n in [LO, HI] (all pairs; S1, S2 omitted)."""
import sys, os, math, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A, atk_nt as T
from sympy import factorint, isprime

def brute(n):
    pas = 0; pas_alg = 0; levels = collections.Counter(); M = 0; M_alg = 0
    for b in range(0, n):
        for c in range(0, n):
            D = b * b + 4 * c
            gD, gc, gb = math.gcd(D, n), math.gcd(c, n), math.gcd(b, n)
            good = gD == 1 and gc == 1 and A.jacobi(D, n) == -1 and A.jacobi(-c, n) == 1
            if good or 1 < gD < n or 1 < gc < n:
                M += 1
            if b >= 1 and c >= 1 and A.pair_stage(n, b, c) != 'symbols':
                M_alg += 1
            if good:
                st, j, w, y = A.steps_plain(n, b, c)
                if st == 'pass':
                    pas += 1; levels[j] += 1
                    if gb == 1:
                        pas_alg += 1
    return pas, pas_alg, dict(levels), M, M_alg

lo, hi = int(sys.argv[1]), int(sys.argv[2])
nchk = 0; bad = 0
for n in range(lo | 1, hi + 1, 2):
    f = factorint(n)
    if len(f) < 2 or any(e > 1 for e in f.values()):
        continue
    ex = T.exact_counts(sorted(f))
    br = brute(n)
    got = (ex['pass'], ex['pass_alg'], ex['levels'], ex['M'], ex['M_alg'])
    exp = (br[0], br[1], {k: v for k, v in br[2].items()}, br[3], br[4])
    lv_ok = {k: v for k, v in got[2].items() if v} == exp[2]
    if got[:2] != exp[:2] or not lv_ok or got[3:] != exp[3:] or ex['level_rm1'] != 0:
        bad += 1
        print('MISMATCH', n, 'crt', got, 'brute', exp, 'rm1', ex['level_rm1'])
    nchk += 1
print('squarefree composites checked', nchk, 'mismatches', bad)
