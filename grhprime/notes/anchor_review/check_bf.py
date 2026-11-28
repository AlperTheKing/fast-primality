#!/usr/bin/env python3
"""check_bf.py -- compare the exhaustive enumeration (bf.c output) with the closed
formulas (T3) for every line, with the CRT calculator (T2) below a limit, and
extract the maxima of the three SPEC procedures under the pre-screens.

usage: check_bf.py [--t2 LIMIT] [--top K] file [file ...]
Lines may come in any order (the parallel runs are interleaved by stride).
"""
import sys
from fractions import Fraction
from collections import defaultdict

import calc


def lpf_table(n):
    lp = list(range(n + 1))
    i = 2
    while i * i <= n:
        if lp[i] == i:
            for j in range(i * i, n + 1, i):
                if lp[j] == j:
                    lp[j] = i
        i += 1
    return lp


def fac_from(lp, n):
    fac = {}
    while n > 1:
        p = lp[n]
        fac[p] = fac.get(p, 0) + 1
        n //= p
    return fac


def main():
    args = sys.argv[1:]
    t2lim, top = 0, 6
    files = []
    i = 0
    while i < len(args):
        if args[i] == "--t2":
            t2lim = int(args[i + 1]); i += 2
        elif args[i] == "--top":
            top = int(args[i + 1]); i += 2
        else:
            files.append(args[i]); i += 1
    lines = []
    for f in files:
        with open(f) as fh:
            lines += fh.read().splitlines()
    recs = [calc.parse_line(ln) for ln in lines]
    order = sorted(range(len(recs)), key=lambda j: recs[j]["N"])
    nmax = recs[order[-1]]["N"]
    lp = lpf_table(nmax + 1)
    Ns = [recs[j]["N"] for j in order]
    assert len(set(Ns)) == len(Ns), "duplicate N"
    n_lines = len(recs)
    n_prime = n_t3bad = n_t2 = n_t2bad = 0
    inv = defaultdict(int)
    # per procedure and screen set: values
    stats = defaultdict(lambda: defaultdict(list))     # (proc, screens) -> value -> [N...]
    elig = defaultdict(int)
    bad_before = []                                    # acceptance > 1e-4 before the polygonal screens
    dens_all = defaultdict(list)                       # strong-liar density over all odd composites
    lev_checked = 0
    for j in order:
        rec = recs[j]
        N = rec["N"]
        fac = fac_from(lp, N)
        isprime = (len(fac) == 1 and fac[N if N in fac else 0] == 1) if N in fac else False
        t3 = calc.line_of(calc.formula_record(N, fac))
        if t3 != lines[j].strip():
            n_t3bad += 1
            if n_t3bad <= 10:
                print("T3 MISMATCH at N=%d\n  bf: %s\n  T3: %s" % (N, lines[j], t3))
        if N < t2lim:
            n_t2 += 1
            cr = calc.crt_record(N, fac)
            cr["emis"] = rec["emis"]          # the CRT calculator does not compute this field
            if calc.line_of(cr) != lines[j].strip():
                n_t2bad += 1
                if n_t2bad <= 10:
                    print("T2 MISMATCH at N=%d\n  bf: %s\n  T2: %s" % (N, lines[j], calc.line_of(cr)))
        # invariants read off the enumeration alone
        if rec["nE1p"]:
            inv["a^((N-1)/2) = -1 with Jacobi +1"] += 1
        if rec["emis"]:
            inv["strong liar with a^((N-1)/2) != Jacobi"] += 1
        for k, lv in rec["levels"].items():
            lev_checked += 1
            if lv["bad"]:
                inv["orbit of wrong length"] += 1
            if lv["smin"] != lv["smax"]:
                inv["anchors with different later-round counts"] += 1
            if k == 2 and lv["lit"] != lv["sum4"]:
                inv["literal Phi4 sum != orbit sum"] += 1
            if k == 3 and lv["lit"] != lv["sum3"]:
                inv["literal Phi8 sum != orbit sum"] += 1
        if isprime:
            n_prime += 1
            # a prime must be accepted with probability 1 by everything
            if rec["L"] != N - 1:
                inv["prime with a strong witness"] += 1
            for k, lv in rec["levels"].items():
                for m in (2, 3, 4):
                    if calc.acc_phi(rec, k, m) != 1:
                        inv["prime rejected by an anchored test"] += 1
            continue
        dens = Fraction(rec["L"], rec["phi"])
        if N != 9 and dens > Fraction(1, 4):
            inv["strong-liar density above 1/4"] += 1
        dens_all[dens].append(N) if dens >= Fraction(1, 12) else None
        sq = calc.is_square(N)
        tri = calc.is_square(8 * N + 1)
        s16 = calc.is_square(16 * N + 9)
        spf = min(fac)
        if N % 4 == 3:
            proc, val = "S7", dens ** 7
        elif N % 8 == 5:
            proc, val = "Phi4", calc.acc_spec(rec, "Phi4")
        else:
            proc, val = "Phi8", calc.acc_spec(rec, "Phi8")
        if not sq:
            sets = [("square",)]
            if not tri:
                sets.append(("square", "8N+1"))
                if proc != "Phi8" or not s16:
                    sets.append(("square", "8N+1", "16N+9 (Phi8 only)"))
                    if spf > 97:
                        sets.append(("all, trial division to 97",))
                    if spf > 997:
                        sets.append(("all, trial division to 997",))
            for st in sets:
                elig[(proc, st)] += 1
                if val > 0:
                    stats[(proc, st)][val].append(N)
            if val > Fraction(1, 10000) and proc != "S7":
                bad_before.append((N, proc, val, fac, tri, s16))
    print("lines read: %d (N from %d to %d); primes among them: %d" % (n_lines, Ns[0], Ns[-1], n_prime))
    print("anchor levels (N,k) in the enumeration: %d" % lev_checked)
    print("lines differing from the closed formulas (T3): %d" % n_t3bad)
    print("lines compared with the CRT calculator (T2, N < %d): %d, differing: %d" % (t2lim, n_t2, n_t2bad))
    print("violations of invariants read off the enumeration alone: %s" % (dict(inv) if inv else "none"))
    print()
    print("strong-liar density L/phi over ALL odd composites in range (Theorem 2.1(c)), largest values:")
    for v in sorted(dens_all, reverse=True)[:5]:
        print("   %s : %d composites, first %s" % (v, len(dens_all[v]), dens_all[v][:6]))
    print()
    print("maximal exact acceptance probability by procedure and screens "
          "(uniform bases: units for S7, units with Jacobi symbol -1 for Phi4/Phi8)")
    for key in sorted(stats):
        proc, st = key
        vals = sorted(stats[key], reverse=True)
        print("%-5s screens=%s eligible=%d" % (proc, "+".join(st), elig[key]))
        for v in vals[:top]:
            ns = stats[key][v]
            per = ""
            if proc == "S7":
                # recover the per-round density
                for den in range(2, 2000):
                    if Fraction(1, den) ** 7 == v:
                        per = " (per round 1/%d)" % den
            print("     %-28s %.6e%s  count %d  first %s" % (v if v.denominator < 10 ** 12 else "1/%.4e" % (1 / v), float(v), per, len(ns), ns[:5]))
    for key in sorted(elig):
        if key not in stats:
            print("%-5s screens=%s eligible=%d  (no composite with positive acceptance)" % (key[0], "+".join(key[1]), elig[key]))
    print()
    print("anchored-branch composites with acceptance above 1e-4 before the polygonal screens: %d" % len(bad_before))
    fam = defaultdict(int)
    notcaught = 0
    for N, proc, val, fac, tri, s16 in bad_before:
        ps = sorted(fac)
        kind = "other"
        if len(ps) == 2 and all(e == 1 for e in fac.values()):
            p, q = ps
            if q == 2 * p - 1:
                kind = "p(2p-1)"
            elif q == 4 * p - 3:
                kind = "p(4p-3)"
        fam[(proc, kind, str(val))] += 1
        caught = tri or (proc == "Phi8" and s16)
        if not caught:
            notcaught += 1
            print("   NOT CAUGHT:", N, proc, val, fac)
    for k in sorted(fam):
        print("   %s  %s  acceptance %s : %d composites" % (k[0], k[1], k[2], fam[k]))
    print("   of these, not rejected by the 8N+1 / 16N+9 screens: %d" % notcaught)


if __name__ == "__main__":
    main()
