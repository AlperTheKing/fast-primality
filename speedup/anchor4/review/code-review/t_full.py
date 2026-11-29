#!/usr/bin/env python3
"""Exhaustive differential test on small n: the program's own ring_round()/scalar_round()
(called through harness.c with scripted coins) against the reviewer's model of PROOF.md
section 3, for EVERY z in R and EVERY b in [1, n-1].

usage: t_full.py LO HI [asan]
For each odd n in [LO, HI), modes 0/1/2, k in {1, 20, 128}, bounds {default, 64},
with and without --no-sqft3.
"""
import os
import subprocess
import sys
from fractions import Fraction

import rv
import spec

lo, hi = int(sys.argv[1]), int(sys.argv[2])
H = rv.HERE + ("/harness-asan" if len(sys.argv) > 3 and sys.argv[3] == "asan" else "/harness")
cache = {}
stats = {"runs": 0, "norounds": 0, "full": 0, "bad": 0, "composite_full": 0}


def complain(*a):
    stats["bad"] += 1
    print("BAD", *a, flush=True)


for n in range(lo | 1, hi, 2):
    prime = rv.is_prime(n)
    for nosq in (0, 1):
        env = dict(os.environ)
        if nosq:
            env["RV_NOSQFT3"] = "1"
        for bound in (0, 64):
            for mode in (0, 1, 2):
                for k in (1, 20, 128):
                    p = subprocess.run([H, "full", str(n), str(k), str(mode), str(bound), "codes"],
                                       capture_output=True, text=True, env=env)
                    stats["runs"] += 1
                    if p.returncode != 0 or p.stderr.strip():
                        complain("harness failed", n, k, mode, bound, nosq, p.stderr[:1500])
                        continue
                    line = p.stdout.strip().split("\n")[-1]
                    if line.startswith("NOROUNDS"):
                        stats["norounds"] += 1
                        if prime and "verdict=composite" in line:
                            complain("prime rejected before the rounds", line)
                        continue
                    P = spec.parse_plan(line)
                    tag = (n, k, mode, bound, nosq)
                    if P["e"] < k:
                        complain("exponent below target", tag, line[:300])
                    try:
                        S = spec.spec_setup(P, bound=bound or None)
                    except spec.SpecError as ex:
                        complain("plan differs from the text:", ex, tag, line[:400])
                        continue
                    stats["full"] += 1
                    sig = (n, P["a"], P["c"], P["t"], P["chain"], tuple(x[:3] for x in P["sa"]),
                           tuple(x[:3] for x in P["ta"]))
                    if sig not in cache:
                        zc = ["8"]
                        for z0 in range(n):
                            for z1 in range(n):
                                if z0 == 0 and z1 == 0:
                                    continue
                                zc.append(str(spec.spec_ring(S, (z0, z1))))
                        bc = [str(spec.spec_scalar(S, b)) for b in range(1, n)]
                        cache[sig] = ("".join(zc), "".join(bc))
                    zc, bc = cache[sig]
                    d = {}
                    for tok in line.split(" "):
                        if "=" in tok:
                            kk, vv = tok.split("=", 1)
                            d[kk] = vv
                    if d["zcodes"] != zc:
                        diff = [i for i in range(n * n) if d["zcodes"][i] != zc[i]]
                        complain("ring round differs from the text at %d coins, first z=(%d,%d) program %s text %s" %
                                 (len(diff), diff[0] // n, diff[0] % n, d["zcodes"][diff[0]], zc[diff[0]]), tag,
                                 line[:300])
                    if d["bcodes"] != bc:
                        diff = [i for i in range(n - 1) if d["bcodes"][i] != bc[i]]
                        complain("scalar round differs from the text at %d coins, first b=%d" % (len(diff), diff[0] + 1),
                                 tag, line[:300])
                    denom = sum(1 for ch in zc[1:] if ch != "9")
                    acc = zc.count("0")
                    accb = bc.count("0")
                    if prime:
                        if acc != denom or accb != n - 1:
                            complain("prime: some coin rejects", tag, acc, denom, accb)
                    else:
                        stats["composite_full"] += 1
                        prob = Fraction(acc, denom) ** P["R"] * Fraction(accb, n - 1) ** P["r"]
                        if prob * 2 ** P["e"] > 1:
                            complain("ERROR BOUND VIOLATED", tag, "prob", float(prob), "claimed 2^-%d" % P["e"],
                                     line[:300])
                        print("composite in rounds", tag, "acc %d/%d accb %d/%d R=%d r=%d e=%d true 2^%.2f" %
                              (acc, denom, accb, n - 1, P["R"], P["r"], P["e"],
                               (float("-inf") if prob == 0 else __import__("math").log2(prob))), flush=True)
    cache.clear()
print("STATS", stats)
