#!/usr/bin/env python3
"""partial_profile.py -- for every line with an anchor of partial order q^j (q^v || n-1 or
n+1): the sizes q^(b_i) of the q-Sylow subgroups at the primes of n (b_i = min(v, v_q(p_i - 1))
on the scalar side, min(v, v_q(p_i - chi_i)) on the torus side), classified as in Lemma C.
usage: partial_profile.py LINES.txt [...]"""
import sys
import recount as rc

for f in sys.argv[1:]:
    prof = {}
    nlines = 0
    for line in open(f):
        if not line.startswith("n=") or " racc=" not in line:
            continue
        rec = rc.parse(line)
        n, c = int(rec["n"]), int(rec["c"])
        fac = rc.factor(n)
        for side in ("sa", "ta"):
            for q, k, gap in rc.parse_list(rec[side])[0]:
                if not gap:
                    continue
                nlines += 1
                bs = [min(k + gap, rc.val(p - (1 if side == "sa" else rc.jacobi(c, p)), q)) for p, _ in fac]
                kind = ("all b_i = j" if max(bs) == k else "all b_i equal, > j" if min(bs) == max(bs) else
                        "b_i differ, min = j" if min(bs) == k else "b_i differ, min > j")
                key = (side, kind, "racc>0" if int(rec["racc"]) else "racc=0", "omega=%d" % len(fac))
                prof[key] = prof.get(key, 0) + 1
    print("%s: %d anchors of partial order in use" % (f, nlines))
    for key in sorted(prof):
        print("   %-3s %-22s %-7s %-8s %d" % (key + (prof[key],)))
