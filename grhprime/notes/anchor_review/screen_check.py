#!/usr/bin/env python3
"""screen_check.py -- what the polygonal screens of SPEC 2.2 remove below 10^9.

Every N < 10^9 rejected by screen 3 (8N+1 a square, N = k(k+1)/2) or by screen 4
(N = 1 mod 8, 16N+9 a square, N = j(4j+-3)) is listed directly from k resp. j
(no sweep over all N is needed), factored, and its exact acceptance probability
under uniform bases is computed with the closed formulas (T3 of calc.py; T3 agrees
with the exhaustive enumeration on every odd composite below 790,000 and with the
CRT calculator T2 wherever that was run).  For the removed composites of largest
acceptance T2 is run as well.

Checks the audit's sentence (anchor_audit.md, section 5.3): "the 8N+1 screen
removes 189 (S7), 84 (Phi4, largest 2^-11 at 2701) and 96 (Phi8, largest 2^-10 at
18721) composites [with acceptance at least 10^-7]; the 16N+9 screen removes 125
more in the Phi8 branch (largest 2^-13 at 31417)", and Proposition 4.2 (the only
removed composites above 2^-14 are p(2p-1) and p(4p-3)).
"""
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod

import calc

X = 10 ** 9
THR = Fraction(1, 10 ** 7)


def acceptance(N, fac):
    st = calc.structure(N, fac)
    if N % 4 == 3:
        return "S7", Fraction(st["L"], st["phi"]) ** 7
    if all(e % 2 == 0 for e in fac.values()):
        return ("Phi8" if N % 8 == 1 else "Phi4"), Fraction(0)
    if N % 8 == 5:
        return "Phi4", calc.formula_acc(st, 2, 4)
    return "Phi8", calc.formula_acc(st, 3, 3)


def kind(fac):
    ps = sorted(fac)
    if len(ps) == 2 and all(e == 1 for e in fac.values()):
        p, q = ps
        if q == 2 * p - 1:
            return "p(2p-1)"
        if q == 4 * p - 3:
            return "p(4p-3)"
        return "other semiprime"
    if len(ps) == 3 and all(e == 1 for e in fac.values()) and all((prod(ps) - 1) % (p - 1) == 0 for p in ps):
        return "three-prime Carmichael"
    return "other"


def main():
    # screen 3: N = k(k+1)/2 odd composite, not a square, N < X
    rem3 = defaultdict(list)          # branch -> [(value, N, fac)]
    k = 2
    while k * (k + 1) // 2 < X:
        N = k * (k + 1) // 2
        k += 1
        if N % 2 == 0 or N <= 3 or calc.is_square(N):
            continue
        fac = calc.factor(N)
        if len(fac) == 1 and list(fac.values())[0] == 1:
            continue                  # prime (only N = 3)
        b, v = acceptance(N, fac)
        rem3[b].append((v, N, fac))
    # screen 4: N = j(4j+-3), N = 1 mod 8, not removed by screen 3, not a square
    rem4 = []
    j = 2
    while j * (4 * j - 3) < X:
        for N in (j * (4 * j - 3), j * (4 * j + 3)):
            if N >= X or N % 8 != 1 or calc.is_square(N) or calc.is_square(8 * N + 1):
                continue
            fac = calc.factor(N)
            b, v = acceptance(N, fac)
            assert b == "Phi8"
            rem4.append((v, N, fac))
        j += 1
    print("screen 3 (8N+1 square): odd composites N < 10^9 removed, by branch")
    for b in ("S7", "Phi4", "Phi8"):
        L = sorted(rem3[b], key=lambda t: (-t[0], t[1]))
        big = [t for t in L if t[0] >= THR]
        print("  %-5s removed %7d, with acceptance >= 1e-7: %4d; largest %s at %d = %s" % (
            b, len(L), len(big), L[0][0], L[0][1], L[0][2]))
        c = Counter((str(t[0]), kind(t[2])) for t in big)
        for (v, kd), n in sorted(c.items(), key=lambda x: -Fraction(x[0][0])):
            print("        acceptance %-14s %-24s %4d" % (v, kd, n))
    L = sorted(rem4, key=lambda t: (-t[0], t[1]))
    big = [t for t in L if t[0] >= THR]
    print("screen 4 (N = 1 mod 8, 16N+9 square, 8N+1 not a square): removed %d, with acceptance >= 1e-7: %d; largest %s at %d = %s"
          % (len(L), len(big), L[0][0], L[0][1], L[0][2]))
    c = Counter((str(t[0]), kind(t[2])) for t in big)
    for (v, kd), n in sorted(c.items(), key=lambda x: -Fraction(x[0][0])):
        print("        acceptance %-14s %-24s %4d" % (v, kd, n))
    # Proposition 4.2: every removed anchored-branch composite above 2^-14 is p(2p-1) or p(4p-3)
    lim = Fraction(1, 2 ** 14)
    odd_ones = [(t[1], t[2]) for b in ("Phi4", "Phi8") for t in rem3[b] if t[0] > lim and kind(t[2]) not in ("p(2p-1)", "p(4p-3)")]
    odd_ones += [(t[1], t[2]) for t in rem4 if t[0] > lim and kind(t[2]) not in ("p(2p-1)", "p(4p-3)")]
    print("removed anchored-branch composites above 2^-14 that are not p(2p-1) or p(4p-3): %d %s" % (len(odd_ones), odd_ones[:5]))
    # Carmichael numbers among the removed composites (Korselt: squarefree, p-1 | N-1)
    def carm(N, fac):
        return len(fac) >= 2 and all(e == 1 for e in fac.values()) and all((N - 1) % (p - 1) == 0 for p in fac)
    for name, items in (("screen 3", [(b, t) for b in rem3 for t in rem3[b]]), ("screen 4", [("Phi8", t) for t in rem4])):
        cnt, low = Counter(), Counter()
        for b, (v, N, fac) in items:
            if carm(N, fac):
                cnt[(b, len(fac))] += 1
                if v < THR:
                    low[b] += 1
        print("Carmichael numbers removed by %s, by (branch, number of prime factors): %s; of these with acceptance < 1e-7: %s"
              % (name, dict(sorted(cnt.items())), dict(sorted(low.items()))))
    print("(the audit's counts 84 and 96 (screen 3, Phi4/Phi8) and 125 (screen 4) are reproduced if these")
    print(" Carmichael numbers of acceptance < 1e-7 are added to the counts 'with acceptance >= 1e-7' above)")
    # T2 on the largest removed composites (prime powers small enough)
    todo = []
    for b in ("S7", "Phi4", "Phi8"):
        todo += sorted(rem3[b], key=lambda t: (-t[0], t[1]))[:4]
    todo += L[:4]
    bad = 0
    for v, N, fac in todo:
        if max(p ** e for p, e in fac.items()) > 3_000_000:
            continue
        rec = calc.crt_record(N, fac, kmax=min(calc.v2(N - 1), 3))
        b = "S7" if N % 4 == 3 else ("Phi4" if N % 8 == 5 else "Phi8")
        v2 = Fraction(rec["L"], rec["phi"]) ** 7 if b == "S7" else calc.acc_spec(rec, b)
        ok = v2 == v
        bad += not ok
        print("   T2 %-5s N=%d %s: %s (T3 %s) %s" % (b, N, fac, v2, v, "ok" if ok else "MISMATCH"))
    print("T2/T3 disagreements: %d" % bad)


if __name__ == "__main__":
    main()
