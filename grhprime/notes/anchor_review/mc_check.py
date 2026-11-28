#!/usr/bin/env python3
"""mc_check.py -- Monte Carlo runs of the SPEC procedures (sim.c) against exact values.

Part 1 (wide bases, small N): the simulator runs the procedure as worded in SPEC 2.4 with
bases uniform on [2, N-2]; the exact acceptance probability under that law is derived from
the exhaustive tallies (CRT calculator; identical to the enumeration bf.c where both ran):
    S test, m rounds:            ((L - 2)/(N - 3))^m
    anchored, Jacobi 0 -> stop:  norb * (S/(M + Z))^m ,  Z = N - 1 - phi  (non-units)
    anchored, Jacobi 0 -> redraw: norb * (S/M)^m
Part 2 (the real base law of SPEC 2.3: 64-bit primes, minimum of three words) on eligible
worst-case inputs above 2^64: the observed per-round pass rates are compared with the uniform
values and with the transfer bounds at delta = 4e-4.

usage: mc_check.py part1 [scale]     mc_check.py part2 [trials [S7|Phi4|Phi8]]
"""
import os
import subprocess
import sys
from fractions import Fraction
from math import sqrt

import calc

HERE = os.path.dirname(os.path.abspath(__file__))


def run_sim(args):
    o = subprocess.run([os.path.join(HERE, "sim")] + [str(a) for a in args], capture_output=True, text=True).stdout.strip()
    kv = dict(t.split("=", 1) for t in o.split() if "=" in t)
    return kv, o


def z(got, n, p):
    sd = sqrt(n * p * (1 - p))
    return (got - n * p) / sd if sd > 0 else 0.0


def part1(scale):
    cases = [
        # N, extra simulator options, trials
        (29341, [], 20_000_000), (29341, ["--jac0", "redraw"], 20_000_000),
        (410041, [], 20_000_000), (410041, ["--jac0", "redraw"], 20_000_000),
        (1024651, [], 20_000_000),
        (8911, ["--noscreen"], 20_000_000),
        (2701, ["--noscreen"], 4_000_000), (18721, ["--noscreen"], 4_000_000), (31417, ["--noscreen"], 8_000_000),
        (85, [], 10_000_000), (1649, [], 10_000_000), (325, ["--noscreen"], 10_000_000), (4913, [], 4_000_000),
        (451, ["--srounds", "3"], 4_000_000), (1387, ["--srounds", "3"], 4_000_000),
        (29341, ["--k", "2", "--m", "2"], 4_000_000), (410041, ["--k", "3", "--m", "2"], 4_000_000),
        (410041, ["--k", "2", "--m", "4"], 20_000_000),
        (49601, ["--k", "6", "--m", "2"], 4_000_000), (49601, ["--k", "3", "--m", "3"], 4_000_000),
    ]
    worst = 0.0
    for N, opts, trials in cases:
        trials = int(trials * scale)
        fac = calc.factor(N)
        rec = calc.crt_record(N, fac)
        assert calc.line_of(rec) == calc.line_of(calc.formula_record(N, fac), kcap=12)
        phi, M, L = rec["phi"], rec["M"], rec["L"]
        Z = N - 1 - phi
        kv, raw = run_sim(["--bases", "wide", "--trial", "0", "--trials", trials, "--seed", 7 + N % 1000] + opts + [N])
        if "accepted" not in kv:
            print("N=%d %s: %s" % (N, " ".join(opts), raw))
            continue
        k, m = int(kv["k"]), int(kv["rounds"])
        if k == 0:
            p1 = Fraction(L - 2, N - 3)
            pacc = p1 ** m
            plater = p1
        else:
            lv = rec["levels"][k]
            assert lv["smin"] == lv["smax"]
            den = M if "redraw" in opts else M + Z
            p1 = Fraction(rec["nE1"], den)
            plater = Fraction(lv["smax"], den)
            pacc = lv["norb"] * plater ** m
        acc = int(kv["accepted"])
        r0, p0 = int(kv["reach0"]), int(kv["pass0"])
        zs = [z(acc, trials, float(pacc)), z(p0, r0, float(p1))]
        txt = "accepted %d, exact expectation %.1f (z=%+.2f); round 1: %d/%d, exact %.6f (z=%+.2f)" % (
            acc, trials * float(pacc), zs[0], p0, r0, float(p1), zs[1])
        if m >= 2 and int(kv["reach1"]) > 0:
            r1, q1 = int(kv["reach1"]), int(kv["pass1"])
            zs.append(z(q1, r1, float(plater)))
            txt += "; round 2: %d/%d, exact %.6f (z=%+.2f)" % (q1, r1, float(plater), zs[-1])
        worst = max(worst, max(abs(v) for v in zs))
        print("N=%d %s branch=%s k=%d rounds=%d trials=%d exact acceptance %s = %.4e\n     %s" % (
            N, " ".join(opts) or "(as specified)", kv["branch"], k, m, trials, pacc, float(pacc), txt))
        sys.stdout.flush()
    print("largest |z| over all statistics: %.2f" % worst)


def part2(trials, only=None):
    delta = 4e-4
    f = lambda x: x + 2 * (1 - x) * delta / (1 - delta)
    cases = [("S7", 18482222789491348291), ("S7", 18544244232165345091),
             ("Phi4", 18473200051539750301), ("Phi4", 18545653312514070157),
             ("Phi8", 18572076182116041841), ("Phi8", 20174599212058811521)]
    for b, N in cases:
        if only and b != only:
            continue
        kv, raw = run_sim(["--trials", trials, "--seed", N % 100000, N])
        if "accepted" not in kv:
            print(raw)
            continue
        assert kv["branch"] == b and kv["bases"] == "short" and kv["T"] == "2^64" and kv["trialdiv"] == "997"
        acc = int(kv["accepted"])
        m = int(kv["rounds"])
        unif = 2.0 ** -14
        if b == "S7":
            bound = (0.25 + 0.75 * delta) ** 7
            r1, lat = 0.25, 0.25
            b1, bl = 0.25 + 0.75 * delta, 0.25 + 0.75 * delta
        else:
            C = 1 / 16 if b == "Phi4" else 1 / 64
            bound = f(0.25) * f(C) ** (m - 1)
            r1, lat = 0.25, C
            b1, bl = f(0.25), f(C)
        r0, p0 = int(kv["reach0"]), int(kv["pass0"])
        rl = sum(int(kv["reach%d" % j]) for j in range(1, m))
        pl = sum(int(kv["pass%d" % j]) for j in range(1, m))
        se0 = sqrt(r1 * (1 - r1) / r0)
        sel = sqrt(lat * (1 - lat) / rl) if rl else 0
        print("%s N=%d  (64-bit prime bases, SPEC 2.2-2.4 unmodified) trials=%d draws=%s factor exits=%s" % (b, N, trials, kv["draws"], kv["factor_exits"]))
        print("     accepted %d  -> %.3e +- %.1e   (uniform 4^-7 = %.4e, transfer bound at delta=4e-4: %.4e; z against uniform %+.2f)"
              % (acc, acc / trials, sqrt(max(acc, 1)) / trials, unif, bound, z(acc, trials, unif)))
        print("     round 1 pass rate %.6f +- %.6f  (uniform %.6f, bound %.6f)" % (p0 / r0, se0, r1, b1))
        if rl:
            print("     later rounds pass rate %.6f +- %.6f over %d rounds  (uniform %.6f, bound %.6f)" % (pl / rl, sel, rl, lat, bl))
        sys.stdout.flush()


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "part1":
        part1(float(sys.argv[2]) if len(sys.argv) > 2 else 1.0)
    elif len(sys.argv) > 1 and sys.argv[1] == "part2":
        part2(int(sys.argv[2]) if len(sys.argv) > 2 else 10_000_000, sys.argv[3] if len(sys.argv) > 3 else None)
    else:
        print(__doc__)
