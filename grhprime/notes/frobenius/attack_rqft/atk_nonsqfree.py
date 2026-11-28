#!/usr/bin/env python3
"""Non-squarefree, non-square odd n <= NMAX: full enumeration of the algorithm's sample space
[1, n-1]^2 (S1, S2 omitted): M_alg > n^2/4 (spec 3.3) and the exact acceptance A = pass_alg / M_alg,
compared with the proven 4/p (Lemma 2.7) and the spec's observation A p^2 <= 0.0097 (p = smallest
prime with p^2 | n)."""
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A
from sympy import factorint

nmax = int(sys.argv[1])
worst = (0, None)
cnt = 0
for n in range(9, nmax + 1, 2):
    f = factorint(n)
    if all(e == 1 for e in f.values()) or math.isqrt(n) ** 2 == n:
        continue
    cnt += 1
    M = 0
    acc = 0
    for b in range(1, n):
        for c in range(1, n):
            st = A.pair_stage(n, b, c)
            if st == 'symbols':
                continue
            M += 1
            if st is None and A.steps_ladder(n, b, c, full=False)[0] == 'pass':
                acc += 1
    p = min(q for q, e in f.items() if e >= 2)
    a = acc / M
    ok = 4 * M > n * n
    if not ok or a >= 4 / p:
        print('VIOLATION', n, f, M, acc)
    if a * p * p > worst[0]:
        worst = (a * p * p, n, f, a)
print('non-squarefree non-square odd n <= %d: %d numbers; M_alg > n^2/4 for all: checked; '
      'largest A p^2 = %.4f at n = %d %s (A = %.3e)' % (nmax, cnt, worst[0], worst[1], worst[2], worst[3]))
