#!/usr/bin/env python3
"""
stepC.py -- Step C: acceptance frequencies of the C program against the independent
implementation on small composites that reach the random rounds.

usage: stepC.py CANDIDATES --count 36 --nc 4000000 --npy 300000 [--k K | --kmin] [--mode 1]
                [--only n1,n2,...] [--out stepC.json]

For each composite n (taken from the candidate file written by scan_reach.py):
  * the plan the C program uses for (n, K, mode) with --no-trial --no-sqft3 is taken from
    c_planner_port (validated line by line against the C output; every probable-prime
    line printed by the C runs below is compared with it again);
  * C: nc independent runs with OS coins (./a4 -v ... reading n nc times on stdin); the
    outcomes are counted by class: accept / ring round: non-unit / ring round: Frobenius /
    ring round: scalar membership / ring round: torus membership / scalar round;
  * mine: npy independent runs of steps 5-7 of PROOF.md (a4_indep predicates) with fresh
    coins from Python's Mersenne twister, same classes;
  * exact: the exact probability of every class from exact_small.py (enumeration of H and L).
Reported: counts, exact expectations, and two-sided p-values (C vs exact, mine vs exact,
C vs mine).  With hundreds of tests a smallest p-value around 1e-3 is expected by chance.
"""
import sys, os, math, random, subprocess, json, time, collections
from fractions import Fraction
import a4_indep as A, c_planner_port as P, exact_small as X, c_sim
from validate_plans import parse_line

HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.path.join(HERE, os.environ.get("A4BIN", "a4_2116"))
MODEFLAG = {0: "", 1: "-S", 2: "-J"}
CLASSES = ["accept", "ring round: non-unit", "ring round: Frobenius", "ring round: scalar membership",
           "ring round: torus membership", "scalar round"]


def log_binom_pmf(k, n, p):
    if p <= 0:
        return 0.0 if k == 0 else -math.inf
    if p >= 1:
        return 0.0 if k == n else -math.inf
    return (math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
            + k * math.log(p) + (n - k) * math.log1p(-p))


def binom_two_sided(k, n, p):
    """two-sided p-value 2*min(P[X<=k], P[X>=k]) capped at 1 (exact summation near the tail,
    normal approximation when the variance is large)."""
    if p <= 0:
        return 1.0 if k == 0 else 0.0
    mean = n * p
    var = n * p * (1 - p)
    if var > 400:
        z = (k - mean) / math.sqrt(var)
        return math.erfc(abs(z) / math.sqrt(2))
    # exact: sum the smaller tail
    def cdf(kk):
        s = 0.0
        for i in range(0, kk + 1):
            s += math.exp(log_binom_pmf(i, n, p))
        return min(1.0, s)
    lo = cdf(k)
    hi = 1.0 - (cdf(k - 1) if k > 0 else 0.0)
    return min(1.0, 2 * min(lo, hi))


def two_prop(k1, n1, k2, n2):
    """two-sided p-value for equal proportions (normal approximation; 1.0 when too few events)."""
    if k1 + k2 < 10:
        return 1.0
    p = (k1 + k2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    if se == 0:
        return 1.0
    z = (k1 / n1 - k2 / n2) / se
    return math.erfc(abs(z) / math.sqrt(2))


def exact_classes(n, cp, ex, plan):
    """exact probabilities of the outcome classes for the plan (R ring rounds, r scalar rounds)."""
    ring = A.QuadRing(n, cp["c"])
    space = ex.space
    nonunit = n * n - 1 - ex.Rstar                      # nonzero z with symbol 0
    inH_neg = sum(1 for z in ex.H() if A.jacobi(ring.norm(z), n) == -1)
    acc = ex.ring_accept_count(plan)
    # torus membership failures: elements passing Frobenius and the scalar side only
    plan_s = A.Plan(n, cp["c"], plan.minus, [], plan.R, plan.r)
    acc_s = ex.ring_accept_count(plan_s) if plan.plus else acc
    u = Fraction(nonunit, space)
    a = Fraction(acc, space)
    f = Fraction(space - nonunit - inH_neg, space)
    m = Fraction(inH_neg - acc_s, space)
    tm = Fraction(acc_s - acc, space)
    R, r = plan.R, plan.r
    geo = sum(a ** i for i in range(R))
    ps = Fraction(ex.scalar_accept_count(plan), n - 1) if r else Fraction(1)
    out = {
        "ring round: non-unit": u * geo,
        "ring round: Frobenius": f * geo,
        "ring round: scalar membership": m * geo,
        "ring round: torus membership": tm * geo,
        "scalar round": a ** R * (1 - ps ** r),
        "accept": a ** R * ps ** r,
    }
    assert sum(out.values()) == 1
    return out, a, ps


def c_counts(n, K, mode, nc, cp):
    """run the C program nc times on n with OS coins; return Counter by class, and check the
    printed plan of every accepted line against the port."""
    flag = MODEFLAG[mode]
    awk = r'''{ i = index($0, " why="); w = substr($0, i + 5); v = substr($0, 1, index($0, " ") - 1);
               if (v == "probable-prime") { key = "accept"; if (!(seen++)) first = $0 } else key = w;
               k[key]++ }
             END { for (x in k) print k[x] "\t" x; if (first != "") print "LINE\t" first }'''
    cmd = "yes %d | head -n %d | %s -v %s --no-trial --no-sqft3 -k %d | awk '%s'" % (n, nc, A4, flag, K, awk)
    res = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    cnt = collections.Counter()
    planline = None
    for line in res.stdout.splitlines():
        a, b = line.split("\t", 1)
        if a == "LINE":
            planline = b
        else:
            cnt[b] += int(a)
    plan_ok = None
    if planline:
        rec = parse_line(planline)
        plan_ok = (rec is not None and rec["sa"] == P.fmt_list(cp["sa"]) and rec["ta"] == P.fmt_list(cp["ta"])
                   and rec["dm"] == str(cp["dm"]) and rec["D"] == str(cp["D"]) and rec["ring"] == cp["R"]
                   and rec["scalar"] == cp["r"] and rec["E"] == cp["E"] and rec["chain"] == cp["chain"])
    return cnt, plan_ok, planline


def my_counts(n, cp, plan, npy, rnd):
    eng = c_sim.RoundEngine(n, cp["c"], plan)
    c = cp["c"]
    cnt = collections.Counter()
    for _ in range(npy):
        why = None
        for _i in range(plan.R):
            z = A.draw_ring_coin(n, c, rnd)                      # step 5 sampling
            if A.jacobi((z[0] * z[0] - c * z[1] * z[1]) % n, n) == 0:
                why = "ring round: non-unit"
                break
            why = eng.ring_stage(z)
            if why is not None:
                break
        if why is None:
            for _i in range(plan.r):
                why = eng.scalar_stage(A.draw_scalar_coin(n, rnd))
                if why is not None:
                    break
        cnt["accept" if why is None else why] += 1
    return cnt


def main(argv):
    path = argv[0]
    count, nc, npy, K, mode, only, out = 36, 4_000_000, 300_000, None, 1, None, None
    i = 1
    while i < len(argv):
        s = argv[i]
        if s == "--count":
            count = int(argv[i + 1]); i += 1
        elif s == "--nc":
            nc = int(argv[i + 1]); i += 1
        elif s == "--npy":
            npy = int(argv[i + 1]); i += 1
        elif s == "--k":
            K = int(argv[i + 1]); i += 1
        elif s == "--mode":
            mode = int(argv[i + 1]); i += 1
        elif s == "--only":
            only = [int(x) for x in argv[i + 1].split(",")]; i += 1
        elif s == "--out":
            out = argv[i + 1]; i += 1
        i += 1
    ns = [int(l.split()[0]) for l in open(path) if l.strip() and not l.startswith("#")]
    if only:
        ns = only
    rnd = random.Random(0xC0FFEE)
    rows = []
    minp = (1.0, None)
    ntests = 0
    done = 0
    for n in ns:
        if done >= count:
            break
        # least K for which the A4 rounds run (or the K given)
        cp = None
        for KK in ([K] if K else range(2, 49)):
            c0 = P.c_plan(n, KK, mode, no_sqft3=True, no_trial=True)
            if c0["stage"] == "rounds":
                cp, Kuse = c0, KK
                break
        if cp is None:
            print("%d: no A4 plan (fallback or fixed chain rejects) -- skipped" % n, flush=True)
            continue
        try:
            ex = X.Exact(n, cp["c"], max_H=12_000_000)
            ex.H()
        except ValueError as e:
            print("%d: skipped (%s)" % (n, e), flush=True)
            continue
        plan = P.plan_object(n, cp)
        probs, a_ring, ps = exact_classes(n, cp, ex, plan)
        t0 = time.time()
        cc, plan_ok, planline = c_counts(n, Kuse, mode, nc, cp)
        t1 = time.time()
        mc = my_counts(n, cp, plan, npy, rnd)
        t2 = time.time()
        if sum(cc.values()) != nc:
            print("%d: C produced %d lines for %d runs" % (n, sum(cc.values()), nc))
        row = {"n": n, "K": Kuse, "mode": mode, "sa": P.fmt_list(cp["sa"]), "ta": P.fmt_list(cp["ta"]),
               "R": cp["R"], "r": cp["r"], "E": cp["E"], "nc": nc, "npy": npy, "plan_ok": plan_ok,
               "classes": {}}
        print("n=%d K=%d plan: sa=%s ta=%s R=%d r=%d E=%d   (C %.0fs, mine %.0fs)%s" % (
            n, Kuse, row["sa"], row["ta"], cp["R"], cp["r"], cp["E"], t1 - t0, t2 - t1,
            "" if plan_ok is None else ("  printed plan == port: %s" % plan_ok)))
        for cl in CLASSES:
            p = probs[cl]
            if p == 0 and cc[cl] == 0 and mc[cl] == 0:
                continue
            pf = float(p)
            pc = binom_two_sided(cc[cl], nc, pf)
            pm = binom_two_sided(mc[cl], npy, pf)
            p2 = two_prop(cc[cl], nc, mc[cl], npy)
            ntests += 3
            for pv, lab in ((pc, "C-vs-exact"), (pm, "mine-vs-exact"), (p2, "C-vs-mine")):
                if pv < minp[0]:
                    minp = (pv, (n, cl, lab))
            row["classes"][cl] = {"exact": pf, "C": cc[cl], "mine": mc[cl], "p_C": pc, "p_mine": pm, "p_C_vs_mine": p2}
            print("    %-30s exact p=%.6g | C %9d (exp %.1f, p=%.3g) | mine %8d (exp %.1f, p=%.3g) | C~mine p=%.3g" % (
                cl, pf, cc[cl], nc * pf, pc, mc[cl], npy * pf, pm, p2))
        extra = [k for k in cc if k not in CLASSES]
        if extra:
            print("    UNEXPECTED C classes:", {k: cc[k] for k in extra})
            row["unexpected"] = {k: cc[k] for k in extra}
        rows.append(row)
        done += 1
        sys.stdout.flush()
    print("\n%d composites, %d tests, smallest p-value %.3g at %s" % (len(rows), ntests, minp[0], minp[1]))
    if out:
        json.dump({"rows": rows, "ntests": ntests, "min_p": minp}, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:])
