#!/usr/bin/env python3
"""
exact_check_all.py CANDIDATES [KMAX] -- for every composite in the candidate file (output of
scan_reach.py) and every target K in 2..KMAX, take the plan a4.c uses in mode -S with
--no-trial --no-sqft3 (c_planner_port, validated against the C output) and compute with
a4_indep.py's predicates the EXACT acceptance probability of the rounds.  Checks, exactly
(rational arithmetic):
   Lemma 2:  Pr[scalar round] == d^(1-omega) |L| / (n-1)   and  <= d^(1-Omega)
   Lemma 3:  Pr[ring round]   <= F D^(1-omega)             and  <= D^(1-Omega)
   Lemma 4:  F <= 2^tau n^(-alpha) for the row of n (Omega <= 4)
   Theorem:  Pr[probable prime] <= 2^-E  for the E the program would print
Writes one summary line per n (best K = least K for which the A4 rounds run).
"""
import sys, math
from fractions import Fraction
import a4_indep as A, c_planner_port as P, exact_small as X

def row_of(Om, om):
    for r in A.DF_ROWS:
        if r[0] == Om and r[1] == om:
            return r
    return None

def frac_pow_le(F, tau, alpha, n):
    """exact test F <= 2^tau * n^(-alpha), alpha = u/v:  F^v * n^u <= 2^(tau*v)"""
    u, v = alpha.numerator, alpha.denominator
    return F ** v * n ** u <= Fraction(2) ** (tau * v)

def main():
    path = sys.argv[1]
    KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 48
    ns = [int(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    viol = 0
    nplans = 0
    for n in ns:
        fac = X.factorize(n)
        om = len(fac); Om = sum(fac.values())
        ex = None
        seen = set()
        first = None
        for K in range(2, KMAX + 1):
            cp = P.c_plan(n, K, 1, no_sqft3=True, no_trial=True)
            if cp["stage"] != "rounds":
                continue
            key = (tuple(cp["sa"]), cp["R"], cp["r"])
            if key in seen:
                continue
            seen.add(key)
            if ex is None:
                try:
                    ex = X.Exact(n, cp["c"], max_H=12_000_000)
                    ex.H()
                except ValueError as e:
                    print(n, "SKIP", e); ex = None; break
            plan = P.plan_object(n, cp)
            pr, ps, tot = ex.probabilities(plan)
            nplans += 1
            F = Fraction(ex.H_order, ex.Rstar)
            D, d = plan.D, plan.d
            Lsize = len(ex.L())
            msgs = []
            if plan.r:
                if ps != Fraction(Lsize, n - 1) / Fraction(d) ** (om - 1):
                    msgs.append("Lemma2-equality")
                if ps > Fraction(1, d ** (Om - 1)):
                    msgs.append("Lemma2-bound")
            if pr > F / Fraction(D) ** (om - 1):
                msgs.append("Lemma3-first")
            if pr > Fraction(1, D ** (Om - 1)):
                msgs.append("Lemma3-second")
            if Om <= 4:
                rw = row_of(Om, om)
                if rw is None or not frac_pow_le(F, rw[2], rw[3], n):
                    msgs.append("Lemma4-row")
            if tot > Fraction(1, 2 ** cp["E"]):
                msgs.append("THEOREM")
            if msgs:
                viol += 1
                print("VIOLATION", n, fac, "K=%d" % K, P.fmt_list(cp["sa"]), "R=%d r=%d E=%d" % (cp["R"], cp["r"], cp["E"]), msgs,
                      "pr=%s ps=%s F=%s" % (pr, ps, F))
            if first is None:
                first = (K, cp, pr, ps, tot, F)
        if first:
            K, cp, pr, ps, tot, F = first
            print("%d %s K=%d sa=%s R=%d r=%d E=%d pr=%.4g ps=%.4g P=%.4g bound=%.4g F=%.4g |H|=%d slack_bits=%.1f" % (
                n, "*".join("%d^%d" % (p, e) if e > 1 else str(p) for p, e in fac.items()), K, P.fmt_list(cp["sa"]),
                cp["R"], cp["r"], cp["E"], float(pr), float(ps), float(tot), 2.0 ** -cp["E"], float(F), ex.H_order,
                (-math.log2(float(tot)) - cp["E"]) if tot > 0 else float("inf")), flush=True)
        else:
            print(n, "no A4 plan for K<=%d (always fallback)" % KMAX, flush=True)
    print("# plans checked: %d, violations: %d" % (nplans, viol))

if __name__ == "__main__":
    main()
