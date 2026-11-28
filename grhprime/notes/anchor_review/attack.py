#!/usr/bin/env python3
"""attack.py -- referee's constructive search for composites with large acceptance.

Part A  closed-formula (T3) sweeps over structured families, far beyond the range
        of the exhaustive enumeration:
   A1  semiprimes pq with (q-1)/(p-1) = c/a for all coprime a < c with ac <= 400
       (the excluded families (1,2), (1,4) and all their neighbours), first examples
       with p > 997, with N > 10^12 and with N > 2^64 in every branch;
   A2  all products of three distinct primes below a bound;
   A3  all products of four distinct primes below a bound; five below a smaller bound;
   A4  prime powers and products with a repeated factor;
   A5  random products of 1..6 primes (with multiplicity) up to 10^40, biased towards
       primes = 1 mod 2^j so that the anchored first round can pass.
Part B  the same quantities recomputed with the CRT calculator (T2: every residue
        modulo each prime power enumerated) for the top entries of every family and
        for a random sample; any disagreement with T3 is printed.

Everything is exact.  "eligible" = passes SPEC 2.2 (trial division up to 997
included) -- reported next to the value "after the polygonal screens only".

usage: attack.py [--quick]
"""
import random
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

import calc

QUICK = "--quick" in sys.argv
random.seed(27112026)


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\0\0"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]


def branch_of(N):
    return "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")


def value(N, fac):
    """(branch, exact acceptance of the SPEC procedure with uniform bases, per-round datum, structure)"""
    st = calc.structure(N, fac)
    b = branch_of(N)
    if b == "S7":
        dens = Fraction(st["L"], st["phi"])
        return b, dens ** 7, dens, st
    if all(e % 2 == 0 for e in fac.values()):
        return b, Fraction(0), None, st
    k, m = (3, 3) if b == "Phi8" else (2, 4)
    return b, calc.formula_acc(st, k, m), st["D"], st


def polygonal(N):
    """rejected by the square / 8N+1 / 16N+9 screens?"""
    return calc.is_square(N) or calc.is_square(8 * N + 1) or (N % 8 == 1 and calc.is_square(16 * N + 9))


class Board:
    """keeps the largest values per (family, branch), before and after the polygonal screens"""

    def __init__(self, keep=5):
        self.keep = keep
        self.top = defaultdict(dict)       # key -> value -> [count, example]
        self.n = defaultdict(int)

    def add(self, fam, N, fac):
        b, val, per, st = value(N, fac)
        rej = polygonal(N)
        for key in ((fam, b, "no polygonal screen"),) + (() if rej else ((fam, b, "after polygonal screens"),)):
            self.n[key] += 1
            if val == 0:
                continue
            d = self.top[key]
            if val in d:
                d[val][0] += 1
            elif len(d) < 64 or val > min(d):
                d[val] = [1, (N, dict(fac), per)]
                if len(d) > 64:
                    del d[min(d)]
        return b, val, rej

    def show(self, fam):
        for key in sorted(k for k in self.n if k[0] == fam):
            print("  %-26s %-5s %-24s  N examined: %d" % (key[0], key[1], key[2], self.n[key]))
            d = self.top.get(key, {})
            for v in sorted(d, reverse=True)[:self.keep]:
                cnt, (N, fac, per) = d[v]
                fs = "*".join("%d%s" % (p, "^%d" % e if e > 1 else "") for p, e in sorted(fac.items()))
                tag = "per round %s" % per if key[1] == "S7" else "D = %s" % per
                print("       %-22s = %.4e  x%-6d first: %d = %s (%s)" % (
                    v if v.denominator < 10 ** 15 else "1/%.3e" % (1 / v), float(v), cnt, N, fs, tag))


LIMIT = Fraction(1, 2 ** 14)
board = Board()
t2_queue = []        # (N, fac) to be recomputed with T2
violations = []


def consider(fam, N, fac, t2=False):
    b, val, rej = board.add(fam, N, fac)
    if not rej and val > LIMIT:
        violations.append((fam, N, fac, b, val))
    if t2:
        t2_queue.append((N, dict(fac)))
    return b, val, rej


# ---------------------------------------------------------------- A1 semiprimes
print("A1. semiprimes pq with (q-1)/(p-1) = c/a, gcd(a,c) = 1, a < c, ac <= 400")
rows = []
pairs = [(a, c) for a in range(1, 21) for c in range(a + 1, 401) if a * c <= 400 and gcd(a, c) == 1]
for a, c in pairs:
    found = {}
    w = 2 if (a * c) % 2 else 1
    step = 2 if (a * c) % 2 else 1
    tries = 0
    while tries < (4000 if QUICK else 40000):
        p, q = 1 + a * w, 1 + c * w
        w += step
        tries += 1
        if p <= 997 or not (calc.is_prime(p) and calc.is_prime(q)):
            continue
        N = p * q
        b = branch_of(N)
        if b in found:
            continue
        found[b] = (p, q)
        if len(found) == 3:
            break
    for b, (p, q) in sorted(found.items()):
        N = p * q
        bb, val, rej = consider("A1 semiprime", N, {p: 1, q: 1}, t2=(a * c <= 40 and q < 3_000_000))
        same_v = calc.v2(p - 1) == calc.v2(q - 1)
        # predicted value
        if b == "S7":
            pred = Fraction(1, 2 * a * c) ** 7
        else:
            m = 3 if b == "Phi8" else 4
            pred = Fraction(0) if same_v else Fraction(1, 2 ** 7 * (a * c) ** m)
        assert val == pred, (a, c, p, q, val, pred)
        rows.append((a * c, a, c, b, p, q, val, rej))
print("  pairs (a,c): %d; examples: %d; every value equals the prediction "
      "(S7: (1/(2ac))^7; anchored: 2^-7/(ac)^m if v2(p-1) != v2(q-1), else 0)" % (len(pairs), len(rows)))
print("  all examples with ac <= 12 (smallest p > 997 in each branch):")
for D, a, c, b, p, q, val, rej in sorted(rows):
    if D <= 12:
        print("     ac=%-3d (a,c)=(%d,%d) %-5s N=%d=%d*%d  acceptance %s = %.4e  %s" % (
            D, a, c, b, p * q, p, q, val, float(val), "REJECTED by a polygonal screen" if rej else "passes the screens"))
# the same families above 10^12 and above 2^64
big = 0
for a, c in [(1, 2), (1, 4), (1, 6), (2, 3), (1, 8), (1, 10), (2, 5), (1, 12), (3, 4), (1, 3), (1, 5), (3, 5)]:
    for lo in (10 ** 6, 2 ** 32 + 1):
        found = {}
        w = (lo // a) | 1
        if (a * c) % 2:
            w += 1
        step = 2 if (a * c) % 2 else 1
        tries = 0
        while len(found) < 3 and tries < 400000:
            p, q = 1 + a * w, 1 + c * w
            w += step
            tries += 1
            if calc.is_prime(p) and calc.is_prime(q):
                found.setdefault(branch_of(p * q), (p, q))
        for b, (p, q) in found.items():
            N = p * q
            bb, val, rej = consider("A1 semiprime", N, {p: 1, q: 1})
            same_v = calc.v2(p - 1) == calc.v2(q - 1)
            if b == "S7":
                pred = Fraction(1, 2 * a * c) ** 7
            else:
                m = 3 if b == "Phi8" else 4
                pred = Fraction(0) if same_v else Fraction(1, 2 ** 7 * (a * c) ** m)
            assert val == pred
            big += 1
print("  further %d examples with p > 10^6 (N > 10^12) and p > 2^32 (N > 2^64): all equal to the prediction" % big)
board.show("A1 semiprime")

# ---------------------------------------------------------------- A2 three primes
PB3 = 400 if QUICK else 1300
P = [p for p in primes_upto(PB3) if p > 2]
print("\nA2. all products of three distinct odd primes below %d (%d triples)" % (PB3, len(P) * (len(P) - 1) * (len(P) - 2) // 6))
carm_eq = 0
for p, q, r in combinations(P, 3):
    N = p * q * r
    fac = {p: 1, q: 1, r: 1}
    b, val, rej = consider("A2 three primes", N, fac)
    is_carm = (N - 1) % (p - 1) == 0 and (N - 1) % (q - 1) == 0 and (N - 1) % (r - 1) == 0
    s = calc.v2(N - 1)
    eqv = all(calc.v2(x - 1) == s for x in (p, q, r))
    top = (val == LIMIT)
    assert top == (is_carm and eqv), (N, val)
    if top:
        carm_eq += 1
    else:
        # the next value: 4^-7 is followed by at most (1/12)^7 (S7), 2^-18 (Phi4), 2^-17 (Phi8)
        nxt = {"S7": Fraction(1, 12) ** 7, "Phi4": Fraction(1, 2 ** 18), "Phi8": Fraction(1, 2 ** 17)}[b]
        assert val <= nxt, (N, val)
print("  value 2^-14 (4^-7) occurs exactly for the %d Carmichael numbers with v2(p_i - 1) = v2(N-1) for all i;" % carm_eq)
print("  every other triple has value <= (1/12)^7 (S7), 2^-18 (Phi4), 2^-17 (Phi8)")
board.show("A2 three primes")

# ---------------------------------------------------------------- A3 four and five primes
PB4 = 100 if QUICK else 230
P4 = [p for p in primes_upto(PB4) if p > 2]
print("\nA3. all products of four distinct odd primes below %d (%d)" % (PB4, len(list(combinations(range(len(P4)), 4))) if len(P4) < 60 else -1))
for c4 in combinations(P4, 4):
    consider("A3 four primes", prod(c4), {p: 1 for p in c4})
board.show("A3 four primes")
PB5 = 60 if QUICK else 110
P5 = [p for p in primes_upto(PB5) if p > 2]
print("    and of five distinct odd primes below %d" % PB5)
for c5 in combinations(P5, 5):
    consider("A3 five primes", prod(c5), {p: 1 for p in c5})
board.show("A3 five primes")
# products of four primes = 1 mod 16 (first anchored round can pass more easily), larger primes
P16 = [p for p in primes_upto(4000 if not QUICK else 1500) if p % 16 == 1]
for c4 in combinations(P16[:40], 4):
    consider("A3 four primes = 1 mod 16", prod(c4), {p: 1 for p in c4})
board.show("A3 four primes = 1 mod 16")

# ---------------------------------------------------------------- A4 repeated factors
print("\nA4. prime powers and products with a repeated factor")
PP = [p for p in primes_upto(3000) if p > 2]
for p in PP:
    for e in (2, 3, 4, 5, 6, 7):
        consider("A4 prime power", p ** e, {p: e})
board.show("A4 prime power")
PQ = [p for p in primes_upto(400 if QUICK else 700) if p > 2]
for p in PQ:
    for q in PQ:
        if p == q:
            continue
        for e, f in ((2, 1), (3, 1), (2, 3), (4, 1), (3, 2) if p < q else (5, 1)):
            consider("A4 p^e q^f", p ** e * q ** f, {p: e, q: f})
board.show("A4 p^e q^f")
PR = [p for p in primes_upto(120 if QUICK else 200) if p > 2]
for p in PR:
    for q, r in combinations(PR, 2):
        if p in (q, r):
            continue
        consider("A4 p^2 q r", p * p * q * r, {p: 2, q: 1, r: 1})
        consider("A4 p^3 q r", p ** 3 * q * r, {p: 3, q: 1, r: 1})
board.show("A4 p^2 q r")
board.show("A4 p^3 q r")

# ---------------------------------------------------------------- A5 random structured
print("\nA5. random products (1..6 prime factors with multiplicity, up to about 10^40)")
pools = {j: [p for p in primes_upto(200000) if p % (1 << j) == 1 and p > 997] for j in (1, 2, 3, 4, 6)}
bigp = []
x = 2 ** 40 + 1
while len(bigp) < 60:
    if calc.is_prime(x):
        bigp.append(x)
    x += 2 * random.randrange(1, 5000)
nrand = 20000 if QUICK else 250000
for it in range(nrand):
    j = random.choice((1, 1, 2, 2, 3, 3, 4, 6))
    r = random.choice((1, 2, 2, 3, 3, 3, 4, 5, 6))
    pool = pools[j] if random.random() < 0.85 else bigp
    ps = random.sample(pool, min(r, len(pool)))
    fac = {}
    for p in ps:
        fac[p] = random.choice((1, 1, 1, 1, 2, 3))
    N = prod(p ** e for p, e in fac.items())
    if len(fac) == 1 and list(fac.values())[0] == 1:
        continue
    consider("A5 random", N, fac)
board.show("A5 random")

print("\nAFTER THE POLYGONAL SCREENS: composites with acceptance above 2^-14 found in any family: %d" % len(violations))
for v in violations[:20]:
    print("   ", v)
print("largest value after the polygonal screens, by branch, over all families:")
for b in ("S7", "Phi4", "Phi8"):
    best = None
    for key, d in board.top.items():
        if key[1] == b and key[2] == "after polygonal screens" and d:
            v = max(d)
            if best is None or v > best[0]:
                best = (v, key[0], d[v])
    print("   %-5s %s = %.6e   (%s, first example %d = %s)" % (b, best[0], float(best[0]), best[1], best[2][1][0], best[2][1][1]))

# ---------------------------------------------------------------- Part B: T2 on top entries and a sample
print("\nPart B. CRT calculator (T2) against the closed formulas (T3)")
todo = {}
for key, d in board.top.items():
    for v in sorted(d, reverse=True)[:6]:
        N, fac, per = d[v][1]
        if max(p ** e for p, e in fac.items()) <= 4_000_000:
            todo[N] = fac
for N, fac in t2_queue:
    todo[N] = fac
# random sample across structures with small prime powers
smallp = [p for p in primes_upto(3000) if p > 2]
for it in range(300 if QUICK else 2500):
    r = random.choice((1, 2, 2, 3, 3, 3, 4, 5))
    j = random.choice((1, 2, 3, 4))
    pool = [p for p in smallp if p % (1 << j) == 1]
    ps = random.sample(pool, r)
    fac = {p: random.choice((1, 1, 1, 2, 3)) for p in ps}
    if any(p ** e > 2_000_000 for p, e in fac.items()):
        continue
    N = prod(p ** e for p, e in fac.items())
    if len(fac) == 1 and list(fac.values())[0] == 1:
        continue
    todo[N] = fac
bad = 0
done = 0
for N, fac in todo.items():
    s = calc.v2(N - 1)
    r = len(fac)
    kmax = 3 if r >= 4 else min(s, 6 if r <= 2 else 4)
    a = calc.line_of(calc.crt_record(N, fac, kmax=kmax))
    b = calc.line_of(calc.formula_record(N, fac), kcap=kmax)
    done += 1
    if a != b:
        bad += 1
        print("   T2 != T3 at N=%d %s\n      T2 %s\n      T3 %s" % (N, fac, a, b))
print("   composites recomputed with T2: %d; disagreements with T3: %d" % (done, bad))
