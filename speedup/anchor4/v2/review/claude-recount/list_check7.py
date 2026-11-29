#!/usr/bin/env python3
"""list_check7.py -- the three moduli below 16001 with an anchor of partial order and Sylow
subgroups of different sizes that list_check6.py did not visit (it started at 4001 and asked
for three distinct primes): 3367 = 7*13*37, 12691 = 7^3*37, 15067 = 13*19*61."""
import sys, time
import recount as rc
import list_check as lc

t0 = time.time()
cases = []
for n in (3367, 12691, 15067):
    per = 0
    for a in range(2, min(n, 4096)):
        if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
            continue
        c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
        fc = rc.fixed_chains(n, a, c, 0, 0)
        if fc["problems"] or fc["sa"].get(3, {}).get("kind") != "partial":
            continue
        cases.append(("differing b", n, 64, 12, ["-S"], ["-a", str(a), "count", str(n)], "~"))
        per += 1
        if per >= 3:
            break
bad = done = 0
with open(lc.LOGS + "/list_lines7.txt", "w") as fh:
    for label, n, B, k, opts, tail, need in cases:
        msg, res = lc.check(label, n, B, k, opts, tail, need)
        print(msg, flush=True)
        if res:
            done += 1
            bad += not res[0]
            fh.write(res[1] + "\n")
            fh.flush()
print("cases compared: %d, with a difference: %d   (%.1fs)" % (done, bad, time.time() - t0))
sys.exit(1 if bad else 0)
