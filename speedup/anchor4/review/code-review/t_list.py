#!/usr/bin/env python3
"""Composite n that reach the random rounds: exact acceptance probability of the program's
own ring_round()/scalar_round() over ALL coins, by feeding every element of
H = {z: z^n = conj z} (with norm symbol -1) and of L = {b: b^(n-1) = 1} through harness.c.
Compared with: the reviewer's model of section 3 (count equality), Lemma 2 (equality),
Lemma 3 (both bounds), and the printed exponent e.

usage: t_list.py FILE [asan] [configs]   FILE: one composite n per line (or 'PLAN n=..' lines)
"""
import math
import os
import random
import subprocess
import sys
from fractions import Fraction

import rv
import spec

src = sys.argv[1]
H = rv.HERE + ("/harness-asan" if "asan" in sys.argv[2:] else "/harness")
quick = "quick" in sys.argv[2:]
rng = random.Random(12345)
nums = []
for line in open(src):
    line = line.strip()
    if not line:
        continue
    if line.startswith("PLAN"):
        nums.append(int(line.split(" ")[1][2:]))
    elif line[0].isdigit():
        nums.append(int(line.split()[0]))
nums = sorted(set(nums))
stats = {"configs": 0, "reached": 0, "bad": 0, "min_slack_bits": None, "skipped_big_H": 0}
worst = None


def complain(*a):
    stats["bad"] += 1
    print("BAD", *a, flush=True)


CONF = [(k, mode, bound, nosq) for nosq in (0, 1) for bound in (0, 64) for mode in (0, 1, 2) for k in (1, 20, 128)]
if quick:
    CONF = [(k, mode, 0, 0) for mode in (0, 1, 2) for k in (1, 20, 128)]

for n in nums:
    if rv.is_prime(n):
        continue
    fac = rv.factor_small(n)
    om, Om = len(fac), sum(fac.values())
    Hcache = {}
    Lset = None
    seen_plans = {}
    for (k, mode, bound, nosq) in CONF:
        env = dict(os.environ)
        if nosq:
            env["RV_NOSQFT3"] = "1"
        stats["configs"] += 1
        p = subprocess.run([H, "plan", str(k), str(mode), str(bound)], input="%d\n" % n, capture_output=True,
                           text=True, env=env)
        if p.returncode != 0 or p.stderr.strip():
            complain("harness plan failed", n, k, mode, bound, nosq, p.stderr[:1500])
            continue
        lines = p.stdout.strip().split("\n")
        if not lines[0].startswith("PLAN"):
            continue
        stats["reached"] += 1
        P = spec.parse_plan(lines[0])
        tag = (n, k, mode, bound, nosq)
        if P["e"] < k:
            complain("exponent below target", tag)
        try:
            S = spec.spec_setup(P, bound=bound or None)
        except spec.SpecError as ex:
            complain("plan differs from the text:", ex, tag, lines[0][:400])
            continue
        c = P["c"]
        sig = (P["a"], c, P["t"], P["chain"], tuple(x[:3] for x in P["sa"]), tuple(x[:3] for x in P["ta"]))
        if sig in seen_plans:
            accz, accb, denom, Hsize, Lsize = seen_plans[sig]
        else:
            if c not in Hcache:
                Hcache[c] = spec.enumerate_H(n, c, fac, rng)
            Hsize, Hl = Hcache[c]
            if Hl is None:
                stats["skipped_big_H"] += 1
                continue
            R = S["R"]
            zs = [z for z in Hl if rv.jacobi(R.norm(z), n) == -1]
            if Lset is None:
                Lset = spec.enumerate_L(n, fac, rng)
            Lsize = len(Lset)
            inp = "".join("z %d %d\n" % z for z in zs) + "".join("b %d\n" % b for b in Lset)
            p = subprocess.run([H, "list", str(n), str(k), str(mode), str(bound)], input=inp, capture_output=True,
                               text=True, env=env)
            if p.returncode != 0 or p.stderr.strip():
                complain("harness list failed", tag, p.stderr[:1500])
                continue
            out = p.stdout.strip().split("\n")[0]
            d = {}
            for tok in out.split(" "):
                if "=" in tok:
                    kk, vv = tok.split("=", 1)
                    d[kk] = vv
            accz, accb = int(d["accz"]), int(d["accb"])
            if int(d["nz"]) != len(zs) or int(d["nb"]) != Lsize:
                complain("harness did not evaluate all coins", tag)
            if int(d["frob"]) or int(d["nonunit"]) or int(d["resampled"]):
                complain("program disagrees on H / the sample space: frob=%s nonunit=%s resampled=%s" %
                         (d["frob"], d["nonunit"], d["resampled"]), tag)
            sz = sum(1 for z in zs if spec.spec_ring(S, z) == 0)
            sb = sum(1 for b in Lset if spec.spec_scalar(S, b) == 0)
            if sz != accz or sb != accb:
                complain("acceptance counts differ from the text: ring %d vs %d, scalar %d vs %d" % (accz, sz, accb, sb),
                         tag, lines[0][:300])
            units = spec.units_R(n, c, fac)
            denom = n * n - 1 - units // 2
            seen_plans[sig] = (accz, accb, denom, Hsize, Lsize)
            # Lemma 2 (equality) and Lemma 3 (two bounds)
            dm, D = S["dm"], S["D"]
            if Fraction(accb, n - 1) != Fraction(Lsize, n - 1) / dm ** (om - 1):
                complain("Lemma 2 equality fails", tag, accb, Lsize, dm, om)
            F = Fraction(Hsize, units)
            pr = Fraction(accz, denom)
            if pr > F / D ** (om - 1):
                complain("Lemma 3 first bound fails", tag, float(pr), float(F / D ** (om - 1)))
            if pr > Fraction(1, D ** (Om - 1)):
                complain("Lemma 3 second bound fails", tag, float(pr), float(Fraction(1, D ** (Om - 1))))
            if Fraction(accb, n - 1) > Fraction(1, dm ** (Om - 1)):
                complain("Lemma 2 bound fails", tag)
        prob = Fraction(accz, denom) ** P["R"] * Fraction(accb, n - 1) ** P["r"]
        lg = float("-inf") if prob == 0 else math.log2(prob)
        if prob * 2 ** P["e"] > 1:
            complain("ERROR BOUND VIOLATED", tag, "true 2^%.3f claimed 2^-%d" % (lg, P["e"]), lines[0][:300])
        slack = -lg - P["e"]
        if stats["min_slack_bits"] is None or slack < stats["min_slack_bits"]:
            stats["min_slack_bits"] = slack
            worst = (tag, "true 2^%.3f claimed 2^-%d" % (lg, P["e"]), "om=%d Om=%d" % (om, Om), lines[0][:260])
        print("n=%d %s k=%d mode=%d B=%d nosq=%d chain=%d R=%d r=%d D=%d dm=%d ring %d/%d scalar %d/%d true=2^%.2f e=%d"
              % (n, "*".join("%d^%d" % kv for kv in fac.items()), k, mode, bound, nosq, P["chain"], P["R"], P["r"],
                 P["D"], P["dm"], accz, denom, accb, n - 1, lg, P["e"]), flush=True)
print("STATS", stats)
print("WORST", worst)
