#!/usr/bin/env python3
"""Task (c): Monte Carlo with the stock binary review/composites/a4 (OS generator).

For every plan class of plan_classes.json (one composite n, one plan) the same n is
repeated N times on stdin of ONE process:
    yes n | head -n N | ./a4 <flags> -k K [-S|-J] -v | grep -c probable-prime
and the accepted lines are parsed (E, anchors, D, rounds must be the same on every
accepted line and equal to the plan predicted by plan_harness).

Reported per class: N, accepted X, frequency, printed bound 2^-E, exact probability P
(exact_model.py), ratio X/N / 2^-E, the binomial tail Pr[Bin(N, 2^-E) >= X] (small =
the bound is exceeded), and the two-sided tail of X under Bin(N, P) (small = the binary
disagrees with the exact count).

usage: mc_campaign.py OUT.jsonl START END [NBIG NSMALL PTHRESH]
       classes are sorted by exact probability (largest first); indices [START, END)
"""
import json, math, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
out_path, start, end = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
NBIG = int(sys.argv[4]) if len(sys.argv) > 4 else 10_000_000
NSMALL = int(sys.argv[5]) if len(sys.argv) > 5 else 500_000
PTHRESH = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-7


def log_binom_pmf(N, x, p):
    if p <= 0:
        return 0.0 if x == 0 else -math.inf
    return (math.lgamma(N + 1) - math.lgamma(x + 1) - math.lgamma(N - x + 1) + x * math.log(p) +
            (N - x) * math.log1p(-p))


def upper_tail(N, x, p):
    """Pr[Bin(N, p) >= x]"""
    if x <= 0:
        return 1.0
    if p <= 0:
        return 0.0
    if x <= N * p:
        return max(0.0, 1.0 - lower_tail(N, x - 1, p))
    # sum from x upwards until terms vanish
    s = 0.0
    k = x
    while k <= N:
        t = math.exp(log_binom_pmf(N, k, p))
        s += t
        if k > N * p and t < 1e-18 * max(s, 1e-300):
            break
        k += 1
        if k - x > 200000:
            break
    return min(1.0, s)


def lower_tail(N, x, p):
    """Pr[Bin(N, p) <= x]"""
    if p <= 0:
        return 1.0
    s = 0.0
    for k in range(x, -1, -1):
        t = math.exp(log_binom_pmf(N, k, p))
        s += t
        if k < N * p and t < 1e-18 * max(s, 1e-300):
            break
    return min(1.0, s)


classes = json.load(open(os.path.join(HERE, "plan_classes.json")))
classes.sort(key=lambda o: (-o["P"], o["n"], o["E"]))
with open(out_path, "a") as out:
    for idx in range(start, min(end, len(classes))):
        o = classes[idx]
        N = NBIG if o["P"] >= PTHRESH else NSMALL
        mode = {"A": "", "S": "-S", "J": "-J"}[o["mode"]]
        cmd = (f"yes {o['n']} | head -n {N} | {HERE}/a4 {o['flags']} -k {o['k']} {mode} -v | "
               f"grep probable-prime | sed -E 's/mul=.*time_ns=[0-9]+ //' | sort | uniq -c")
        t0 = time.time()
        res = subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip().split("\n")
        dt = time.time() - t0
        X = 0
        plans = set()
        for line in res:
            if not line.strip():
                continue
            cnt, rest = line.strip().split(" ", 1)
            X += int(cnt)
            plans.add(rest)
        rec = dict(idx=idx, n=o["n"], fac=o["fac"], flags=o["flags"], mode=o["mode"], k=o["k"], N=N, X=X, E=o["E"],
                   R=o["R"], r=o["r"], chain=o["chain"], dm=o["dm"], dp=o["dp"], D=o["D"], P=o["P"],
                   seconds=round(dt, 1))
        B = 2.0 ** -o["E"]
        rec["freq"] = X / N
        rec["bound"] = B
        rec["freq_over_bound"] = X / N / B
        rec["tail_vs_bound"] = upper_tail(N, X, B)
        rec["p_two_sided_vs_exact"] = min(1.0, 2 * min(upper_tail(N, X, o["P"]), lower_tail(N, X, o["P"])))
        rec["plans_seen"] = sorted(plans)
        ok = True
        for pl in plans:
            m = re.match(r"probable-prime error<=2\^-(\d+) .* dm=(\S+) dp=(\S+) D=(\S+) ring=(\d+) scalar=(\d+) fallback=(\d)", pl)
            if not m or (int(m.group(1)), m.group(2), m.group(3), m.group(4), int(m.group(5)), int(m.group(6)),
                         m.group(7)) != (o["E"], o["dm"], o["dp"], o["D"], o["R"], o["r"], "0"):
                ok = False
        rec["plan_matches_harness"] = ok and len(plans) <= 1
        out.write(json.dumps(rec) + "\n")
        out.flush()
        print(f"[{idx}] n={o['n']} {o['flags']} {mode} k={o['k']} N={N} X={X} freq={X/N:.3g} bound=2^-{o['E']}={B:.3g} "
              f"exact={o['P']:.3g} freq/bound={X/N/B:.3g} tail_vs_bound={rec['tail_vs_bound']:.3g} "
              f"p_vs_exact={rec['p_two_sided_vs_exact']:.3g} plan_ok={rec['plan_matches_harness']} {dt:.0f}s", flush=True)
