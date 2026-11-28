#!/usr/bin/env python3
"""c3_analyse.py -- evaluate every three-prime Carmichael number listed by c3enum.

For each N = p q r: re-check Korselt and primality in Python, apply the SPEC
pre-screens, compute the exact acceptance probability of the applicable
procedure with the closed formulas (T3) and, for a sample, with the CRT
calculator (T2: every residue modulo each prime factor enumerated by localbf).

usage: c3_analyse.py listfile [--t2 COUNT] [--t2max RMAX]
"""
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction

import calc


def main():
    fn = sys.argv[1]
    n_t2 = int(sys.argv[sys.argv.index("--t2") + 1]) if "--t2" in sys.argv else 0
    rmax = int(sys.argv[sys.argv.index("--t2max") + 1]) if "--t2max" in sys.argv else 3_000_000
    rows = [tuple(map(int, ln.split())) for ln in open(fn)]
    print("three-prime Carmichael numbers read: %d (smallest prime from %d to %d)" % (
        len(rows), min(r[0] for r in rows), max(r[0] for r in rows)))
    assert len(set(rows)) == len(rows)
    below = Counter()
    by = defaultdict(Counter)
    attain = defaultdict(list)
    other_vals = defaultdict(Counter)
    recs = []
    for p, q, r in rows:
        assert p < q < r
        N = p * q * r
        assert (N - 1) % (p - 1) == 0 and (N - 1) % (q - 1) == 0 and (N - 1) % (r - 1) == 0
        assert calc.is_prime(p) and calc.is_prime(q) and calc.is_prime(r)
        for e in range(3, 31):
            if N < 10 ** e:
                below[e] += 1
        fac = {p: 1, q: 1, r: 1}
        st = calc.structure(N, fac)
        branch = "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")
        if branch == "S7":
            val = Fraction(st["L"], st["phi"]) ** 7
        elif branch == "Phi4":
            val = calc.formula_acc(st, 2, 4)
        else:
            val = calc.formula_acc(st, 3, 3)
        tri = calc.is_square(8 * N + 1)
        s16 = N % 8 == 1 and calc.is_square(16 * N + 9)
        recs.append((N, p, q, r, branch, val, tri, s16, st))
        for name, lo, hi in (("all p", 0, 10 ** 9), ("p in [1009,19997]", 1009, 19997), ("p > 997", 998, 10 ** 9)):
            if lo <= p <= hi:
                c = by[(name, branch)]
                c["total"] += 1
                if tri or s16:
                    c["rejected by 8N+1 or 16N+9"] += 1
                else:
                    c["pass polygonal screens"] += 1
                    if val == Fraction(1, 2 ** 14):
                        c["pass and acceptance = 2^-14"] += 1
                        if name == "p > 997":
                            attain[branch].append((N, p, q, r, st["s"]))
                    elif val == 0:
                        c["pass and acceptance = 0"] += 1
                    else:
                        c["pass and OTHER value"] += 1
                        other_vals[branch][val] += 1
    print("\ncount of three-prime Carmichael numbers below 10^e (complete for 10^e <= (largest p)^3):")
    print("  " + ", ".join("10^%d: %d" % (e, below[e]) for e in range(3, 19)))
    print("\nby branch (acceptance = exact value for uniform bases, closed formula):")
    for key in sorted(by):
        print("  %-18s %-5s %s" % (key[0], key[1], dict(by[key])))
    print("  values other than 2^-14 and 0 among screened survivors:", {k: dict(v) for k, v in other_vals.items()} or "none")
    # every S7-branch member must have density exactly 1/4; anchored: 2^-14 iff all valuations equal
    for N, p, q, r, branch, val, tri, s16, st in recs:
        if branch == "S7":
            assert Fraction(st["L"], st["phi"]) == Fraction(1, 4) and st["idxH"] == 4
        else:
            eq = all(t == st["s"] for t in st["ts"])
            assert (val == Fraction(1, 2 ** 14)) == eq and (val == 0) == (not eq)
    print("\nchecked: S7 branch -> liar density exactly 1/4 for every member; anchored branches -> 2^-14 iff "
          "v2(p-1) = v2(q-1) = v2(r-1) = v2(N-1), else 0")
    print("\nsmallest members with p > 997 that pass all SPEC pre-screens and attain 2^-14 (4^-7):")
    for b in ("S7", "Phi4", "Phi8"):
        lst = sorted(attain[b])
        print("  %-5s count %d; smallest: %s" % (b, len(lst), ["%d = %d*%d*%d (s=%d)" % x for x in lst[:3]]))
        big = [x for x in lst if x[0] > 2 ** 64]
        print("        smallest above 2^64 in this list (list complete only for p <= %d): %s" % (
            max(r[0] for r in rows), ["%d = %d*%d*%d (s=%d)" % x for x in big[:2]]))
    # audit's quoted examples
    print("\naudit's examples present in the list and attaining:")
    quoted = {18482222789491348291: "S7", 18545653312514070157: "Phi4", 20174599212058811521: "Phi8",
              13946829751: "S7", 23224518901: "Phi4", 149992092361: "Phi8"}
    idx = {x[0]: x for x in recs}
    for Nq, b in quoted.items():
        if Nq in idx:
            N, p, q, r, branch, val, tri, s16, st = idx[Nq]
            print("  %d = %d*%d*%d branch %s (audit: %s) value %s screens tri=%s s16=%s prescreen=%s" % (
                N, p, q, r, branch, b, val, tri, s16, calc.prescreen(N)))
        else:
            print("  %d NOT in list" % Nq)
    if n_t2:
        random.seed(20261127)
        pool = [x for x in recs if x[3] <= rmax]
        sample = random.sample(pool, min(n_t2, len(pool)))
        bad = 0
        for N, p, q, r, branch, val, tri, s16, st in sample:
            fac = {p: 1, q: 1, r: 1}
            a = calc.line_of(calc.crt_record(N, fac, kmax=4))
            b = calc.line_of(calc.formula_record(N, fac), kcap=4)
            if a != b:
                bad += 1
                print("  T2 != T3 at", N, fac)
        print("\nCRT calculator (T2) on %d random members with largest prime <= %d: %d disagreements with the closed formulas" % (
            len(sample), rmax, bad))


if __name__ == "__main__":
    main()
