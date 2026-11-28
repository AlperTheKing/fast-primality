#!/usr/bin/env python3
"""Numerical check of an elementary argument for the count in Lemma 2.11 (k = 3, all inert):
with k_i = gcd(p_j p_k - 1, p_i^2 - 1),
  Dlt = prod(p_j p_k - 1) - prod(p_i^2 - 1) = (1/2) sum_{i<j} (p_k^2 - 1)(p_i - p_j)^2 > 0,
  k1 k2 k3 divides Dlt (both products are multiples: p_j p_k - 1 = r_i k_i, p_i^2 - 1 = j_i k_i),
hence k1 k2 k3 <= Dlt < (3/2) n^2 / p_min^2."""
import math, random, sys
from sympy import randprime, primerange
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
small = list(primerange(3, 3000))
bad = 0; worst = 0.0; N = 0
for t in range(200000):
    if t % 2:
        ps = rng.sample(small, 3)
    else:
        ps = [randprime(50001, 10 ** rng.randrange(5, 12)) for _ in range(3)]
        if len(set(ps)) < 3:
            continue
    p1, p2, p3 = ps
    n = p1 * p2 * p3
    k = [math.gcd(p2 * p3 - 1, p1 * p1 - 1), math.gcd(p1 * p3 - 1, p2 * p2 - 1), math.gcd(p1 * p2 - 1, p3 * p3 - 1)]
    K = k[0] * k[1] * k[2]
    Dlt = (p2 * p3 - 1) * (p1 * p3 - 1) * (p1 * p2 - 1) - (p1 * p1 - 1) * (p2 * p2 - 1) * (p3 * p3 - 1)
    form = ((p3 * p3 - 1) * (p1 - p2) ** 2 + (p2 * p2 - 1) * (p1 - p3) ** 2 + (p1 * p1 - 1) * (p2 - p3) ** 2)
    ok = (2 * Dlt == form) and Dlt > 0 and Dlt % K == 0 and K <= Dlt and 2 * K * min(ps) ** 2 < 3 * n * n
    bad += not ok
    worst = max(worst, K * min(ps) ** 2 / n ** 2)
    N += 1
print('triples', N, 'failures', bad, 'largest k1 k2 k3 p_min^2 / n^2: %.4f (claimed < 1.5)' % worst)
