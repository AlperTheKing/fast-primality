#!/usr/bin/env python3
"""list_check3.py -- a torus anchor at q = 53 (hashed digit search in R, a4v2.c t_digit) at
n = 537949 = 317 * 1697 (n = 5 mod 8, c = 2; 53 | 317 + 1 with 317 inert, 53 | 1697 - 1 with
1697 split).  The bases that pass the scalar chain are the 4 elements of order 4 modulo both
primes; t is searched among the elements with (conj z0 / z0)^(n+1) = 1.  These bases are
above 4095, the limit of option -a, so this one check uses build/a4v2_wide: the list build
compiled with -DA4_REVIEW_BASE_LIMIT=16777216 (one comparison in the option check changed)."""
import sys, time
import recount as rc
import list_check as lc

t0 = time.time()
n, q, p1, p2 = 537949, 53, 317, 1697
i1 = next(x for x in range(2, p1) if x * x % p1 == p1 - 1)
i2 = next(x for x in range(2, p2) if x * x % p2 == p2 - 1)
bases = sorted((x1 + p1 * ((x2 - x1) * pow(p1, -1, p2) % p2)) for x1 in (i1, p1 - i1) for x2 in (i2, p2 - i2))
cases = []
R = rc.Ring(n, 2)
for a in bases[:2]:
    assert rc.jacobi(a, n) == -1 and pow(a, (n - 1) // 2, n) == n - 1
    found = 0
    for t in range(1, 20000):
        z0 = (t, 1)
        if rc.jacobi(R.norm(z0), n) != -1 or R.pow(R.conj_over(z0), n + 1) != R.one:
            continue
        fc = rc.fixed_chains(n, a, 2, t, 2)
        if fc["problems"] or fc.get("ta_problems") or fc["ta"].get(q, {}).get("kind") != "full":
            continue
        cases.append(("torus q=53", n, 64, 12 if found == 0 else 40, ["-J"], ["-a", str(a), "-t", str(t), "count", str(n)], "53^"))
        found += 1
        if found == 2:
            break
print("bases of the scalar chain: %s; search %.1fs, cases %d" % (bases, time.time() - t0, len(cases)), flush=True)
bad = done = 0
with open(lc.LOGS + "/list_lines3.txt", "w") as fh:
    for label, n, B, k, opts, tail, need in cases:
        msg, res = lc.check(label, n, B, k, opts, tail, need, binary=lc.HERE + "/build/a4v2_wide")
        print(msg, flush=True)
        if res:
            done += 1
            bad += not res[0]
            fh.write(res[1] + "\n")
            fh.flush()
print("cases compared: %d, with a difference: %d   (%.1fs)" % (done, bad, time.time() - t0))
sys.exit(1 if bad else 0)
