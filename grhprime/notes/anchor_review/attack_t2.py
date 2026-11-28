#!/usr/bin/env python3
"""attack_t2.py -- constructive attack evaluated ONLY with the CRT calculator T2.

attack.py searched structured families with the closed formulas (T3) and re-ran T2
on its top entries.  Here the roles are reversed: candidates are built from
structure alone (no formula is used to select or to evaluate them), and every
value is computed by T2 (every residue modulo each prime power enumerated by
localbf.c, global counts by the Chinese remainder theorem).  T3 is printed next to
it as a check.  All prime powers are below 3*10^6 except in family F4.

Families
  F1  three-prime Carmichael numbers p q r with v2(p_i - 1) = v2(N - 1)
      (the extremal class of the audit), 10^9 < N, from the complete list of
      c3enum.c (smallest prime <= 99991), largest prime <= 3*10^6;
  F2  "near-Carmichael" products of 2..5 primes p with p - 1 | L for several
      highly composite L (an Erdos-type construction): kept when
      lcm(p_i - 1) divides c (N - 1) for some c in {1, 2, 3, 4, 6}, or when every
      v2(p_i - 1) >= v2(N - 1) (the first anchored round can pass) and
      lcm(odd parts) divides 3 * odd part of N - 1;
  F3  products with a repeated factor built from the same primes:
      p^2 q, p^3, p^2 q r, p^3 q (only those passing the square screen);
  F4  semiprimes q - 1 = (c/a)(p - 1), ac <= 12, p > 10^6 (N > 10^12), one per branch.
usage: attack_t2.py [--quick]
"""
import sys
import time
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

import calc

QUICK = "--quick" in sys.argv
C3_LIST = __import__("pathlib").Path(__file__).resolve().parent / "results" / "c3_1e5.txt.gz"
LOCAL_MAX = 3_000_000
LIMIT = Fraction(1, 2 ** 14)


def lcm(a, b):
    return a // gcd(a, b) * b


def branch_of(N):
    return "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")


def t2_value(N, fac):
    """exact acceptance of the SPEC procedure of N's branch, bases uniform on the units
    (S7) / on the units of Jacobi symbol -1 (Phi4, Phi8), from T2 only"""
    b = branch_of(N)
    s = calc.v2(N - 1)
    k = 0 if b == "S7" else (2 if b == "Phi4" else 3)
    rec = calc.crt_record(N, fac, kmax=max(k, 2) if s >= 2 else 1)
    if b == "S7":
        per = Fraction(rec["L"], rec["phi"])
        return b, per ** 7, per, rec
    v = calc.acc_spec(rec, b) if rec["M"] else Fraction(0)
    return b, v, (Fraction(rec["nE1"], rec["M"]) if rec["M"] else 0), rec


def t3_value(N, fac):
    st = calc.structure(N, fac)
    b = branch_of(N)
    if b == "S7":
        return Fraction(st["L"], st["phi"]) ** 7
    if all(e % 2 == 0 for e in fac.values()):
        return Fraction(0)
    return calc.formula_acc(st, *((3, 3) if b == "Phi8" else (2, 4)))


class Board:
    def __init__(self):
        self.best = defaultdict(list)      # (family, branch, screen) -> [(value, N, fac)]
        self.n = defaultdict(int)
        self.disagree = []
        self.over = []
        self.nmax = 0

    def add(self, fam, N, fac):
        if N < 10 ** 6:
            return
        if max(p ** e for p, e in fac.items()) > LOCAL_MAX and fam != "F4":
            return
        if calc.is_square(N):
            return
        b, v, per, rec = t2_value(N, fac)
        v3 = t3_value(N, fac)
        if v != v3:
            self.disagree.append((fam, N, fac, v, v3))
        self.nmax = max(self.nmax, N)
        pre = calc.prescreen(N)
        poly = calc.is_square(8 * N + 1) or (N % 8 == 1 and calc.is_square(16 * N + 9))
        keys = [(fam, b, "no polygonal screen")]
        if not poly:
            keys.append((fam, b, "after polygonal screens"))
            if v > LIMIT:
                self.over.append((fam, N, fac, v))
        if pre[0] == "branch":
            keys.append((fam, b, "eligible (all of SPEC 2.2)"))
        for key in keys:
            self.n[key] += 1
            L = self.best[key]
            L.append((v, N, fac))
            L.sort(key=lambda t: (-t[0], t[1]))
            del L[4:]

    def show(self, fam):
        for key in sorted(k for k in self.n if k[0] == fam):
            print("  %-3s %-5s %-28s evaluated %5d" % (key[0], key[1], key[2], self.n[key]))
            for v, N, fac in self.best[key][:3]:
                fs = "*".join("%d%s" % (p, "^%d" % e if e > 1 else "") for p, e in sorted(fac.items()))
                print("        %-16s = %.4e   N = %d = %s" % (v if v.denominator < 10 ** 15 else "1/%.3e" % (1 / v), float(v), N, fs))
        sys.stdout.flush()


board = Board()
t0 = time.time()

# ------------------------------------------------------------------ F1
print("F1. three-prime Carmichael numbers with v2(p_i - 1) = v2(N - 1), N > 10^9, largest prime <= 3e6,")
print("    at most %d per branch and decade of N" % (2 if QUICK else 6))
rows = [tuple(map(int, ln.split())) for ln in __import__("gzip").open(C3_LIST, "rt")]
cnt = defaultdict(int)
for p, q, r in sorted(rows, key=lambda t: t[0] * t[1] * t[2]):
    N = p * q * r
    if N < 10 ** 9 or r > LOCAL_MAX:
        continue
    s = calc.v2(N - 1)
    if not all(calc.v2(x - 1) == s for x in (p, q, r)):
        continue
    b = branch_of(N)
    dec = len(str(N))
    if cnt[(b, dec)] >= (2 if QUICK else 6):
        continue
    cnt[(b, dec)] += 1
    board.add("F1", N, {p: 1, q: 1, r: 1})
print("    decades of N covered (digits): %s" % sorted(set(d for (_, d) in cnt)))
board.show("F1")
print("   [%.0f s]" % (time.time() - t0))

# ------------------------------------------------------------------ F2, F3
Ls = [2 ** 2 * 3 ** 2 * 5 * 7 * 11 * 13, 2 ** 3 * 3 ** 2 * 5 * 7 * 11 * 13, 2 ** 5 * 3 ** 2 * 5 * 7 * 11,
      2 ** 6 * 3 * 5 * 7 * 13, 2 * 3 ** 3 * 5 * 7 * 11 * 13 * 17, 2 ** 4 * 3 ** 3 * 5 ** 2 * 7]
import random
rng = random.Random(20261127)
CAP = 40 if QUICK else 150
print("\nF2. near-Carmichael products of primes p with p - 1 | L, L in %s;" % Ls)
print("    all candidates are listed, then at most %d per L are evaluated (half of them with N >= 10^9 when available)" % CAP)
seen = set()
for L in Ls:
    divs = [d for d in range(1, L + 1) if L % d == 0]
    P = [d + 1 for d in divs if d >= 2 and calc.is_prime(d + 1) and L % (d + 1) != 0 and d + 1 <= LOCAL_MAX]
    P = P[:40] if QUICK else P[:60]
    cands = []
    for r in (2, 3, 4, 5):
        pool = P if r <= 4 else P[:30]
        if QUICK and r == 5:
            continue
        for c in combinations(pool, r):
            N = prod(c)
            if N in seen or N < 10 ** 6:
                continue
            Nm1 = N - 1
            l = 1
            for x in c:
                l = lcm(l, x - 1)
            keep = any((cc * Nm1) % l == 0 for cc in (1, 2, 3, 4, 6))
            if not keep:
                s = calc.v2(Nm1)
                if all(calc.v2(x - 1) >= s for x in c):
                    dodd = Nm1 >> s
                    lo = 1
                    for x in c:
                        lo = lcm(lo, (x - 1) >> calc.v2(x - 1))
                    keep = (3 * dodd) % lo == 0
            if keep:
                seen.add(N)
                cands.append(c)
    big = [c for c in cands if prod(c) >= 10 ** 9]
    small = [c for c in cands if prod(c) < 10 ** 9]
    pick = rng.sample(big, min(len(big), CAP // 2))
    pick += rng.sample(small, min(len(small), CAP - len(pick)))
    print("    L = %d: %d primes, %d candidates (%d with N >= 10^9), %d evaluated" % (L, len(P), len(cands), len(big), len(pick)))
    sys.stdout.flush()
    for c in pick:
        board.add("F2", prod(c), {x: 1 for x in c})
board.show("F2")
print("   [%.0f s]" % (time.time() - t0))

print("\nF3. repeated factors p^2 q, p^3, p^2 q r, p^3 q from the same primes (p^e <= 3e6)")
f3 = []
for L in Ls[:4]:
    divs = [d for d in range(1, L + 1) if L % d == 0]
    P = [d + 1 for d in divs if d >= 2 and calc.is_prime(d + 1) and L % (d + 1) != 0]
    small = [p for p in P if p * p <= LOCAL_MAX][:30]
    for p in small:
        if p ** 3 <= LOCAL_MAX:
            f3.append({p: 3})
        for q in P[:40]:
            if q == p:
                continue
            f3.append({p: 2, q: 1})
            if p ** 3 <= LOCAL_MAX:
                f3.append({p: 3, q: 1})
        for q, r in combinations(P[:16], 2):
            if p in (q, r):
                continue
            f3.append({p: 2, q: 1, r: 1})
f3 = [dict(t) for t in sorted(set(tuple(sorted(fc.items())) for fc in f3))]
f3 = [fc for fc in f3 if prod(p ** e for p, e in fc.items()) >= 10 ** 6]
rest = [fc for fc in f3 if len(fc) > 1]
pick = [fc for fc in f3 if len(fc) == 1] + rng.sample(rest, min(len(rest), 60 if QUICK else 240))
print("    %d candidates, %d evaluated (all prime powers, a random sample of the rest)" % (len(f3), len(pick)))
for fc in pick:
    board.add("F3", prod(p ** e for p, e in fc.items()), fc)
board.show("F3")
print("   [%.0f s]" % (time.time() - t0))

# ------------------------------------------------------------------ F4
print("\nF4. semiprimes with (q-1)/(p-1) = c/a, ac <= 12, p > 10^6 (localbf in generator mode above 3e6)")
for a, c in [(1, 2), (1, 4), (1, 6), (3, 2), (1, 8), (1, 10), (5, 2), (1, 12), (3, 4)]:
    found = {}
    w = 10 ** 6 // a + 1
    tries = 0
    while len(found) < 3 and tries < 300000:
        p, q = 1 + a * w, 1 + c * w
        w += 1
        tries += 1
        if calc.is_prime(p) and calc.is_prime(q):
            found.setdefault(branch_of(p * q), (p, q))
    for b, (p, q) in sorted(found.items()):
        board.add("F4", p * q, {p: 1, q: 1})
board.show("F4")
print("   [%.0f s]" % (time.time() - t0))

print("\nlargest N evaluated: %d (%.2e)" % (board.nmax, board.nmax))
print("T2 values differing from the closed formula T3: %d %s" % (len(board.disagree), board.disagree[:5]))
print("composites passing the polygonal screens with T2 value above 2^-14: %d %s" % (len(board.over), board.over[:5]))
print("largest T2 value per branch over all families:")
for b in ("S7", "Phi4", "Phi8"):
    for scr in ("after polygonal screens", "eligible (all of SPEC 2.2)"):
        best = None
        for key, L in board.best.items():
            if key[1] == b and key[2] == scr and L and (best is None or L[0][0] > best[0]):
                best = (L[0][0], key[0], L[0][1], L[0][2])
        if best:
            print("   %-5s %-28s %-12s = %.6e  (%s, N = %d = %s)" % (b, scr, best[0], float(best[0]), best[1], best[2], best[3]))
