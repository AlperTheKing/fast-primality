#!/usr/bin/env python3
"""list_check2.py -- the cases of list_check.py that its first run did not reach before it
was stopped (time budget): condition 3+ with an anchor of partial order at four more moduli,
and a torus anchor at q = 53 (hashed digit search in R) at n = 537949 = 317 * 1697."""
import sys, time
import recount as rc
import list_check as lc

t0 = time.time()
cases = []
for n, a in ((18721, 56), (31609, 1307), (32689, 65), (42121, 253)):
    cases.append(("3+ with partial", n, 64, 12, ["--force-dyadic"], ["-a", str(a), "count", str(n)], "+J2"))
n, q = 537949, 53  # 1697 = 1 mod 53 and (2/1697) = 1; 317 = -1 mod 53 and (2/317) = -1; n = 5 mod 8, c = 2
found = 0
for a in range(2, 200):
    if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
        continue
    R = rc.Ring(n, 2)
    for t in range(1, 4000):
        z0 = (t, 1)
        if rc.jacobi(R.norm(z0), n) != -1 or R.pow(R.conj_over(z0), n + 1) != R.one:
            continue
        fc = rc.fixed_chains(n, a, 2, t, 2)
        if fc["problems"] or fc.get("ta_problems") or fc["ta"].get(q, {}).get("kind") != "full":
            continue
        for k in (12, 40):
            cases.append(("torus q=53", n, 64, k, ["-J"], ["-a", str(a), "-t", str(t), "count", str(n)], "53^"))
        found += 1
        if found == 2:
            break
    if found:
        break
print("search %.1fs, cases %d" % (time.time() - t0, len(cases)), flush=True)
bad = done = 0
with open(lc.LOGS + "/list_lines2.txt", "w") as fh:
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
