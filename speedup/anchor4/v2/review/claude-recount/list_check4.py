#!/usr/bin/env python3
"""list_check4.py -- torus anchors of partial order for which elements at positive height
exist (Lemma C with b > j on the torus side: q^(j+1) | p - chi_p for every prime p of n).
None of the complete counts (the author's or logs/extra_lines.txt) contains such a plan, so
the branch "height > 0: the power must generate <g>" of the torus side was never taken by
an accepted element.  Candidates from logs/cases_9_3000.txt; comparison as in list_check.py
(H by the Chinese remainder theorem, all of H and 3000 other elements, element by element)."""
import sys, time
import recount as rc
import list_check as lc

t0 = time.time()
cases, seen = [], {}
for line in open(lc.LOGS + "/cases_9_3000.txt"):
    w = line.split()
    if w[0] != "P":
        continue
    n, a, t, q, j, v = (int(x) for x in w[1:])
    c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
    b = min(min(v, rc.val(p - rc.jacobi(c, p), q)) for p, _ in rc.factor(n))
    if b <= j or seen.get((n, a), 0) >= 2:
        continue
    seen[(n, a)] = seen.get((n, a), 0) + 1
    cases.append(("torus lift b=%d>j=%d" % (b, j), n, 64, 12, ["-J"], ["-a", str(a), "-t", str(t), "count", str(n)], "~"))
print("candidates with b > j: %d" % len(cases), flush=True)
bad = done = 0
with open(lc.LOGS + "/list_lines4.txt", "w") as fh:
    for label, n, B, k, opts, tail, need in cases[:40]:
        msg, res = lc.check(label, n, B, k, opts, tail, need)
        print(msg, flush=True)
        if res:
            done += 1
            bad += not res[0]
            fh.write(res[1] + "\n")
            fh.flush()
print("cases compared: %d, with a difference: %d   (%.1fs)" % (done, bad, time.time() - t0))
sys.exit(1 if bad else 0)
