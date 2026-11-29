#!/usr/bin/env python3
"""list_check6.py -- anchors of partial order where the local Sylow subgroups have DIFFERENT
sizes (the remark after Lemma 1' of PROOF-v2.md).  For n with two prime factors this cannot
happen (v_q(p1 p2 - 1) = min(v_q(p1 - 1), v_q(p2 - 1)) when the two differ, so b_1 = b_2), and
no line of the complete counts has it (partial_profile.py).  Smallest modulus found by this
search: n = 4123 = 7 * 19 * 31, q = 3, 3^2 || n-1, b = (1, 2, 1).  All bases below 4096 that
give an anchor of partial order there, and the same search for a few larger three-prime moduli;
comparison as in list_check.py with EVERY scalar base and every element of H."""
import sys, time
from math import isqrt
import recount as rc
import list_check as lc

t0 = time.time()
cases = []
found_n = 0
for n in range(4001, 40000, 2):
    f = rc.factor(n)
    if len(f) < 3 or isqrt(n) ** 2 == n:
        continue
    s = rc.val(n - 1, 2)
    if any((p - 1) % (1 << s) for p, _ in f):
        continue
    qs = []
    for q in rc.PRIMES[1:]:
        v = rc.val(n - 1, q)
        bs = [min(v, rc.val(p - 1, q)) for p, _ in f]
        if v >= 2 and min(bs) >= 1 and min(bs) != max(bs):
            qs.append((q, bs))
    if not qs:
        continue
    per = 0
    for a in range(2, min(n, 4096)):
        if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
            continue
        c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
        fc = rc.fixed_chains(n, a, c, 0, 0)
        if fc["problems"] or not any(fc["sa"][q]["kind"] == "partial" for q, _ in qs):
            continue
        cases.append(("differing b %s" % (qs[0][1],), n, 64, 12, ["-S"], ["-a", str(a), "count", str(n)], "~"))
        per += 1
        if per >= (8 if n == 4123 else 2):
            break
    found_n += per > 0
    if found_n >= 5 or time.time() - t0 > 10:
        break
print("search %.1fs, moduli %d, cases %d" % (time.time() - t0, found_n, len(cases)), flush=True)
bad = done = 0
with open(lc.LOGS + "/list_lines6.txt", "w") as fh:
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
