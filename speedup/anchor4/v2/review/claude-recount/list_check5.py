#!/usr/bin/env python3
"""list_check5.py -- as list_check4.py, with candidates from a search in [3001, LIMIT):
moduli with q^2 | n+1 and q^2 | p^2 - 1 for every prime p of n (necessary for b > j >= 1),
then the complete search over t of find_cases.py.  Stops after BUDGET seconds of search."""
import sys, time
from math import isqrt
import recount as rc
import list_check as lc
import find_cases as fcs

limit = int(sys.argv[1]) if len(sys.argv) > 1 else 12000
budget = float(sys.argv[2]) if len(sys.argv) > 2 else 15.0
t0 = time.time()
cases, seen, tried = [], {}, 0
for n in range(3001, limit, 2):
    if time.time() - t0 > budget:
        print("search stopped at n=%d (time)" % n)
        break
    f = rc.factor(n)
    if (len(f) == 1 and f[0][1] == 1) or isqrt(n) ** 2 == n:
        continue
    qs = [q for q in rc.PRIMES[1:] if (n + 1) % (q * q) == 0 and all((p * p - 1) % (q * q) == 0 for p, _ in f)]
    if not qs:
        continue
    tried += 1
    for line in fcs.one(n):
        w = line.split()
        if w[0] != "P":
            continue
        _, a, t, q, j, v = (int(x) for x in w[1:])
        c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
        b = min(min(v, rc.val(p - rc.jacobi(c, p), q)) for p, _ in f)
        if b <= j or seen.get((n, a), 0) >= 1:
            continue
        seen[(n, a)] = 1
        cases.append(("torus lift b=%d>j=%d" % (b, j), n, 64, 12, ["-J"], ["-a", str(a), "-t", str(t), "count", str(n)], "~"))
print("moduli searched: %d, candidates with b > j: %d  (%.1fs)" % (tried, len(cases), time.time() - t0), flush=True)
bad = done = pos = 0
with open(lc.LOGS + "/list_lines5.txt", "w") as fh:
    for label, n, B, k, opts, tail, need in cases[:30]:
        msg, res = lc.check(label, n, B, k, opts, tail, need)
        print(msg, flush=True)
        if res:
            done += 1
            bad += not res[0]
            pos += " racc=0 " not in res[1]
            fh.write(res[1] + "\n")
            fh.flush()
print("cases compared: %d, with a difference: %d, with a non-empty ring acceptance: %d   (%.1fs)" % (done, bad, pos, time.time() - t0))
sys.exit(1 if bad else 0)
