#!/usr/bin/env python3
"""exact_check_torus.py CANDIDATES MODE [KMAX] -- like exact_check_all.py but for mode 0/2 (plans with
torus anchors), for composites listed by scan_reach.py --ring.  Exact checks of Lemma 3 and of the Theorem."""
import sys, math
from fractions import Fraction
import a4_indep as A, c_planner_port as P, exact_small as X

path, mode = sys.argv[1], int(sys.argv[2])
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 40
ns = sorted(set(int(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")))
viol = nplans = 0
for n in ns:
    fac = X.factorize(n); om = len(fac); Om = sum(fac.values())
    ex = None; seen = set()
    for K in range(2, KMAX + 1):
        cp = P.c_plan(n, K, mode, no_sqft3=True, no_trial=True)
        if cp["stage"] != "rounds":
            continue
        key = (cp["chain"], tuple(cp["sa"]), tuple(cp["ta"]), cp["R"], cp["r"])
        if key in seen:
            continue
        seen.add(key)
        if ex is None:
            try:
                ex = X.Exact(n, cp["c"], max_H=9_000_000); ex.H()
            except ValueError as e:
                print(n, "skipped:", e); break
        plan = P.plan_object(n, cp)
        pr, ps, tot = ex.probabilities(plan)
        nplans += 1
        F = Fraction(ex.H_order, ex.Rstar)
        msgs = []
        if pr > F / Fraction(plan.D) ** (om - 1): msgs.append("Lemma3-first")
        if pr > Fraction(1, plan.D ** (Om - 1)): msgs.append("Lemma3-second")
        if tot > Fraction(1, 2 ** cp["E"]): msgs.append("THEOREM")
        if msgs: viol += 1
        if msgs or len(seen) <= 2:
            print("%s n=%d=%s K=%d chain=%s sa=%s ta=%s D=%d R=%d r=%d E=%d  pr=%.4g  F*D^(1-w)=%.4g  P=%.4g  2^-E=%.4g %s" % (
                "VIOLATION" if msgs else "ok", n, "*".join(map(str, fac)), K, cp["chain"], P.fmt_list(cp["sa"]), P.fmt_list(cp["ta"]),
                plan.D, cp["R"], cp["r"], cp["E"], float(pr), float(F / Fraction(plan.D) ** (om - 1)), float(tot), 2.0 ** -cp["E"], msgs), flush=True)
print("# plans checked: %d, violations: %d" % (nplans, viol))
