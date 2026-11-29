import sys, math
import a4_indep as A, c_planner_port as P, exact_small as X
from fractions import Fraction
ns = [int(l.split()[0]) for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]
maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
for n in ns:
    if n > maxn: break
    fac = X.factorize(n)
    row = []
    last = None
    ex = None
    for K in range(2, 41):
        for mode in (1,):
            cp = P.c_plan(n, K, mode, no_sqft3=True, no_trial=True)
            if cp["stage"] != "rounds":
                key = cp["stage"]
            else:
                key = (P.fmt_list(cp["sa"]), P.fmt_list(cp["ta"]), cp["R"], cp["r"], cp["E"])
            if key != last:
                if cp["stage"] == "rounds":
                    if ex is None:
                        ex = X.Exact(n, cp["c"])
                    plan = P.plan_object(n, cp)
                    pr, ps, tot = ex.probabilities(plan)
                    row.append("K>=%d: %s R=%d r=%d E=%d P=%.3g (pr=%.3g ps=%.3g) bound2^-E=%.3g %s" % (K, key[0], cp["R"], cp["r"], cp["E"], float(tot), float(pr), float(ps), 2.0**-cp["E"], "VIOLATION" if tot > Fraction(1, 2**cp["E"]) else ""))
                else:
                    row.append("K>=%d: %s" % (K, key))
                last = key
    print(n, fac, "|H|=%s" % (ex.H_order if ex else "?"))
    for r in row: print("     ", r)
