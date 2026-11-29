#!/usr/bin/env python3
"""summary.py -- coverage numbers of the recount, from the result files of recount.py.

For every recounted line (the numbers below are the recomputed ones, which were found equal
to the printed ones) and the factorization of n:
  ring round     2 * racc * D^(w-1) <= |H|        and   racc * D^(Om-1) <= |S| = neg + zero
  scalar round   sacc * d^(w-1) <= |L|            and   sacc * d^(Om-1) <= n - 1
  whole test     exact Pr[probable prime] of the plan (R, r, learning) times 2^exponent <= 1
and where each is attained.  usage: summary.py RESULT.jsonl [...]
"""
import json, sys
from fractions import Fraction
from math import gcd

import recount as rc

def main():
    rows = []
    for f in sys.argv[1:]:
        rows += [json.loads(l) for l in open(f)]
    tot = dict(lines=0, diffs=0, composite=0, prime=0, ring_first_eq=0, ring_first_viol=0, ring_second_viol=0, scalar_eq=0, scalar_viol=0,
               scalar_Om_viol=0, total_viol=0, lift_scalar_pos=0, lift_torus_pos=0, partial_lines=0, torus_partial_lines=0, E0=0)
    rings, moduli, maxq = set(), set(), 0
    worst = (Fraction(0), None)
    worst_ring = (Fraction(0), None)
    worst_scalar = (Fraction(0), None)
    for r in rows:
        rec = rc.parse(r["line"])
        n = r["n"]
        tot["lines"] += 1
        tot["diffs"] += bool(r["diffs"])
        rings.add((n, r["c"]))
        moduli.add(n)
        fac = rc.factor(n)
        w, Om = len(fac), sum(e for _, e in fac)
        for side in ("sa", "ta"):
            for q, k, gap in rc.parse_list(rec[side])[0]:
                maxq = max(maxq, q)
        if w == 1 and Om == 1:
            tot["prime"] += 1
            if int(rec["racc"]) != int(rec["neg"]) or int(rec["sacc"]) != n - 1 or int(rec["lrej"]):
                print("PRIME NOT FULLY ACCEPTED", r["line"])
            continue
        tot["composite"] += 1
        D, dm = int(rec["D"]), int(rec["dm"])
        racc, sacc, frob = int(rec["racc"]), int(rec["sacc"]), int(rec["frob"])
        S = int(rec["neg"]) + int(rec["zero"])
        L = 1
        for p, _ in fac:
            L *= gcd(n - 1, p - 1)
        if 2 * racc * D ** (w - 1) > frob:
            tot["ring_first_viol"] += 1
            print("RING FIRST BOUND VIOLATED", r["line"])
        if racc and 2 * racc * D ** (w - 1) == frob:
            tot["ring_first_eq"] += 1
        if racc * D ** (Om - 1) > S:
            tot["ring_second_viol"] += 1
            print("RING SECOND BOUND VIOLATED", r["line"])
        if sacc * dm ** (w - 1) > L:
            tot["scalar_viol"] += 1
            print("SCALAR BOUND VIOLATED", r["line"])
        if sacc * dm ** (w - 1) == L:
            tot["scalar_eq"] += 1
        if sacc * dm ** (Om - 1) > n - 1:
            tot["scalar_Om_viol"] += 1
            print("SCALAR Om BOUND VIOLATED", r["line"])
        R, rr, fewer, q, e = (int(rec[x]) for x in ("ring", "scalar", "fewer", "q", "exponent"))
        if not q:
            P = Fraction(racc, S) ** R * Fraction(sacc, n - 1) ** rr
        else:
            later = Fraction(int(rec["racc2"]), S) ** (R - 1)
            P = Fraction(int(rec["lnot"]), S) * later * Fraction(sacc, n - 1) ** rr
            if rec["roots"] != "-":
                for item in rec["roots"].split(","):
                    g, cnt, acc = (int(x) for x in item.split(":"))
                    P += Fraction(cnt, S) * later * Fraction(acc, n - 1) ** fewer
        if P * 2 ** e > 1:
            tot["total_viol"] += 1
            print("WHOLE TEST ABOVE 2^-e", r["line"])
        if P * 2 ** e > worst[0]:
            worst = (P * 2 ** e, r["line"][:120])
        v = Fraction(racc * D ** (Om - 1), S)
        if v > worst_ring[0]:
            worst_ring = (v, r["line"][:120])
        v = Fraction(sacc * dm ** (Om - 1), n - 1)
        if v > worst_scalar[0]:
            worst_scalar = (v, r["line"][:120])
        # anchors of partial order: do elements at positive height exist (b > j in Lemma C)?
        c = r["c"]
        for side, m in (("sa", n - 1), ("ta", n + 1)):
            part = [(qq, k, gap) for qq, k, gap in rc.parse_list(rec[side])[0] if gap]
            if part:
                tot["partial_lines" if side == "sa" else "torus_partial_lines"] += 1
            for qq, k, gap in part:
                b = min(min(k + gap, rc.val(p - (1 if side == "sa" else rc.jacobi(c, p)), qq)) for p, _ in fac)
                if b > k:
                    tot["lift_scalar_pos" if side == "sa" else "lift_torus_pos"] += 1
        if rec["ta"] != "-" and int(rec["em"]) * int(rec["ep"]) > n:
            tot["E0"] += 1
    print("lines %d (with a difference: %d); composite %d, prime %d" % (tot["lines"], tot["diffs"], tot["composite"], tot["prime"]))
    print("distinct moduli %d (%d..%d), distinct rings (n, c) %d, ring elements in these rings %d, scalar bases %d" % (
        len(moduli), min(moduli), max(moduli), len(rings), sum(n * n - 1 for n, c in rings), sum(n - 1 for n in moduli)))
    print("largest anchored prime in use: %d" % maxq)
    for k, v in tot.items():
        print("  %-22s %d" % (k, v))
    print("largest racc*D^(Om-1)/|S|:   %s = %.6f  at %s" % (worst_ring[0], float(worst_ring[0]), worst_ring[1]))
    print("largest sacc*d^(Om-1)/(n-1): %s = %.6f  at %s" % (worst_scalar[0], float(worst_scalar[0]), worst_scalar[1]))
    print("largest Pr*2^e:              %s = %.6f  at %s" % (worst[0], float(worst[0]), worst[1]))

if __name__ == "__main__":
    main()
