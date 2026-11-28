#!/usr/bin/env python3
"""verify_examples.py -- re-check concrete numbers quoted in notes/anchor_audit.md with the
referee's own code (primality by the deterministic strong test of calc.py, exact values from
the closed formulas T3; CRT calculator T2 where the prime factors are small enough).

usage: verify_examples.py c3_list_file
"""
import sys
from fractions import Fraction

import calc

OK = True


def check(cond, msg):
    global OK
    if not cond:
        OK = False
    print(("   ok   " if cond else "   FAIL ") + msg)


def val(N, fac):
    st = calc.structure(N, fac)
    b = "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")
    if b == "S7":
        return b, Fraction(st["L"], st["phi"]) ** 7, st
    return b, calc.formula_acc(st, 3 if b == "Phi8" else 2, 3 if b == "Phi8" else 4), st


TOP = Fraction(1, 2 ** 14)

print("1. audit section 5.4: eligible composites attaining 4^-7")
rows = [("S7", 13946829751, (1531, 2551, 3571), 1), ("S7", 16157879263, (1667, 2143, 4523), 1),
        ("S7", 18482222789491348291, (18671, 728131, 1359493391), 1),
        ("Phi4", 23224518901, (1901, 3301, 3701), 2), ("Phi4", 72725349421, (1693, 5077, 8461), 2),
        ("Phi4", 18545653312514070157, (7573, 2127733, 1150951573), 2),
        ("Phi8", 149992092361, (1657, 4969, 18217), 3), ("Phi8", 220448273401, (1433, 4297, 35801), 3),
        ("Phi8", 20174599212058811521, (18049, 703873, 1588025473), 7)]
for b, N, ps, s in rows:
    fac = {p: 1 for p in ps}
    bb, v, st = val(N, fac)
    check(ps[0] * ps[1] * ps[2] == N and all(calc.is_prime(p) for p in ps) and bb == b and st["s"] == s
          and v == TOP and calc.prescreen(N) == ("branch", b),
          "%s %d = %d*%d*%d s=%d value %s prescreen %s" % (b, N, ps[0], ps[1], ps[2], st["s"], v, calc.prescreen(N)))
check(18482222789491348291 > 2 ** 64 and 18545653312514070157 > 2 ** 64 and 20174599212058811521 > 2 ** 64,
      "the three large examples exceed 2^64 = %d" % 2 ** 64)

print("2. audit section 5.4: family (x+1)(3x+1)(5x+1)")
fam = [("S7", 42, 60, 1482, 48874811311, 1), ("S7", 42, 60, 1106922, 20344307803442527951, 1),
       ("Phi4", 12, 120, 1692, 72725349421, 2), ("Phi4", 12, 120, 1104612, 20217205827290597941, 2),
       ("Phi8", 72, 240, 8232, 8369282635561, 3), ("Phi8", 72, 240, 1117032, 20906854617133152361, 3),
       ("Phi8", 432, 480, 25872, 259780773344401, 4), ("Phi8", 432, 480, 1137552, 22080333032238059281, 4),
       ("Phi8", 192, 1920, 13632, 38003083824961, 6), ("Phi8", 192, 1920, 1142592, 22375120289306368321, 6)]


def member(x):
    ps = (x + 1, 3 * x + 1, 5 * x + 1)
    if not all(calc.is_prime(p) for p in ps):
        return None
    N = ps[0] * ps[1] * ps[2]
    return N, ps


for i, (b, res, mod, x, N, s) in enumerate(fam):
    mem = member(x)
    good = mem is not None and mem[0] == N and x % mod == res
    if good:
        fac = {p: 1 for p in mem[1]}
        bb, v, st = val(N, fac)
        good = bb == b and v == TOP and st["s"] == s and calc.prescreen(N) == ("branch", b)
    # minimality: first eligible member (even rows) / first member above 2^64 (odd rows) in the residue class
    first = None
    y = res
    while first is None:
        mm = member(y)
        if mm is not None:
            Ny = mm[0]
            if i % 2 == 0:
                if calc.prescreen(Ny)[0] == "branch":
                    first = y
            elif Ny > 2 ** 64:
                first = y
        y += mod
    check(good and first == x, "%s x=%d (= %d mod %d) N=%d s=%d: member, value 4^-7, eligible; %s is x=%d" % (
        b, x, res, mod, N, s, "first eligible member" if i % 2 == 0 else "first member above 2^64", first))

print("3. audit section 5.4: semiprime families (first example with both primes > 997, and one above 2^64)")
semi = [("q=2p-1", "S7", 1171, 2341, Fraction(1, 4) ** 7, True, 4294967311, 8589934621),
        ("q=2p-1", "Phi4", 1069, 2137, Fraction(1, 2 ** 11), True, 4294969117, 8589938233),
        ("q=2p-1", "Phi8", 1297, 2593, Fraction(1, 2 ** 10), True, 4294969177, 8589938353),
        ("q=4p-3", "S7", 1019, 4073, Fraction(1, 8) ** 7, False, 4294968283, 17179873129),
        ("q=4p-3", "Phi4", 1013, 4049, Fraction(1, 2 ** 15), False, 4294968101, 17179872401),
        ("q=4p-3", "Phi8", 1033, 4129, Fraction(1, 2 ** 13), True, 4294967569, 17179870273),
        ("q=6p-5", "S7", 1039, 6229, Fraction(1, 12) ** 7, False, 4294967867, 25769807197),
        ("q=6p-5", "Phi4", 1013, 6073, Fraction(1, 165888), False, 4294967477, 25769804857),
        ("q=6p-5", "Phi8", 1097, 6577, Fraction(1, 27648), False, 4294967513, 25769805073),
        ("3q=2p+1", "S7", 1531, 1021, Fraction(1, 12) ** 7, False, 4294967563, 2863311709),
        ("3q=2p+1", "Phi4", 1549, 1033, Fraction(1, 165888), False, 4294970749, 2863313833),
        ("3q=2p+1", "Phi8", 1801, 1201, Fraction(1, 27648), False, 4294968409, 2863312273),
        ("q=8p-7", "S7", 1087, 8689, Fraction(1, 16) ** 7, False, 4294968187, 34359745489),
        ("q=8p-7", "Phi4", 1021, 8161, Fraction(1, 2 ** 19), False, 4294967701, 34359741601),
        ("q=8p-7", "Phi8", 1201, 9601, Fraction(1, 2 ** 16), False, 4294968697, 34359749569),
        ("q=3p-2", "Phi4", 1063, 3187, Fraction(0), False, 4294968127, 12884904379),
        ("q=3p-2", "Phi8", 1013, 3037, Fraction(0), False, 4294967497, 12884902489)]
rel = {"q=2p-1": lambda p, q: q == 2 * p - 1, "q=4p-3": lambda p, q: q == 4 * p - 3,
       "q=6p-5": lambda p, q: q == 6 * p - 5, "3q=2p+1": lambda p, q: 3 * q == 2 * p + 1,
       "q=8p-7": lambda p, q: q == 8 * p - 7, "q=3p-2": lambda p, q: q == 3 * p - 2}
for name, b, p, q, v, rejected, P, Q in semi:
    good = True
    for (pp, qq) in ((p, q), (P, Q)):
        N = pp * qq
        bb, vv, st = val(N, {pp: 1, qq: 1})
        scr = calc.prescreen(N)
        good = good and rel[name](pp, qq) and calc.is_prime(pp) and calc.is_prime(qq) and bb == b and vv == v \
            and ((scr[0] == "composite") == rejected)
    good = good and P * Q > 2 ** 64 and min(p, q) > 997
    check(good, "%s %s: %d*%d and %d*%d value %s, rejected by a SPEC screen: %s" % (name, b, p, q, P, Q, v, rejected))

print("4. audit section 5.4: prime powers and repeated factors")
pp = [(27, {3: 3}, "S7", Fraction(1, 9) ** 7), (125, {5: 3}, "Phi4", Fraction(1, 25) ** 4),
      (4913, {17: 3}, "Phi8", Fraction(1, 289) ** 3), (325, {5: 2, 13: 1}, "Phi4", Fraction(1, 80000)),
      (1009 ** 3, {1009: 3}, "Phi8", Fraction(1, 1009 ** 6)), (1013 ** 3, {1013: 3}, "Phi4", Fraction(1, 1013 ** 8)),
      (1019 ** 3, {1019: 3}, "S7", Fraction(1, 1019 ** 14)),
      (1009 ** 2 * 1129, {1009: 2, 1129: 1}, "Phi8", Fraction(1, 3983532) * Fraction(1, 4 * 3983532) ** 2),
      (1013 ** 2 * 1021, {1013: 2, 1021: 1}, "Phi4", Fraction(1, 43569130) * Fraction(1, 2 * 43569130) ** 3),
      (1019 ** 2 * 1031, {1019: 2, 1031: 1}, "S7", Fraction(1, 106846226) ** 7)]
for N, fac, b, v in pp:
    bb, vv, st = val(N, fac)
    check(bb == b and vv == v, "%d %s value %.3e (audit: %.3e)" % (N, bb, float(vv), float(v)))

print("5. audit section 7.1: the 162-bit Carmichael number N_1")
ps = (14309780967673979, 14479966667983283, 14650152368292587)
N1 = ps[0] * ps[1] * ps[2]
small = [q for q in range(3, 1000, 2) if calc.trial_prime(q)]
bb, vv, st = val(N1, {p: 1 for p in ps})
check(N1 == 3035587040062730345446023790720233628588045268459 and all(calc.is_prime(p) for p in ps)
      and all(p % 4 == 3 for p in ps) and all((N1 - 1) % (p - 1) == 0 for p in ps)
      and Fraction(st["L"], st["phi"]) == Fraction(1, 4) and not calc.is_square(8 * N1 + 1)
      and not any(((p - 1) // 2) % q == 0 for p in ps for q in small) and N1.bit_length() == 162,
      "N_1 = product of the three primes (each < 3.2e23, so the strong test to twelve bases is a proof), "
      "Carmichael, all 3 mod 4, density 1/4, 8N+1 not a square, no odd prime < 1000 divides any (p-1)/2, 162 bits")
qs = [q for q in small if (N1 - 1) % q == 0]
check(qs == [7], "odd primes below 1000 dividing N_1 - 1: %s (audit: only 7)" % qs)

print("6. audit sections 5.3 and 7.1: three-prime Carmichael numbers below 10^9 (from the referee's enumeration)")
c3 = [tuple(map(int, ln.split())) for ln in open(sys.argv[1])]
below = [(p * q * r, p, q, r) for p, q, r in c3 if p * q * r < 10 ** 9]
check(len(below) == 172, "three-prime Carmichael numbers below 10^9: %d (audit rows: 15 + 30 + 127 = 172)" % len(below))
want = {"S7": (15, 4, [1024651, 1152271, 5481451, 10267951, 64377991, 139952671, 178482151, 395044651, 612816751, 652969351, 743404663]),
        "Phi4": (30, 1, [29341, 15247621, 36765901, 133800661, 299736181, 579606301, 702683101, 739444021, 775368901]),
        "Phi8": (127, 14, [410041, 188516329, 532758241, 620169409, 625482001])}
for b in ("S7", "Phi4", "Phi8"):
    mine = [x for x in below if ("Phi8" if x[0] % 8 == 1 else "Phi4" if x[0] % 8 == 5 else "S7") == b]
    rej = [x for x in mine if calc.is_square(8 * x[0] + 1) or (b == "Phi8" and calc.is_square(16 * x[0] + 9))]
    att = sorted(x[0] for x in mine if x not in rej and val(x[0], {x[1]: 1, x[2]: 1, x[3]: 1})[1] == TOP)
    check((len(mine), len(rej)) == want[b][:2] and att == want[b][2],
          "%s: %d numbers, %d rejected by a polygonal screen, attaining 4^-7 after the screens: %s" % (b, len(mine), len(rej), att))
all3 = sorted(x[0] for x in below if all(p % 4 == 3 for p in x[1:]))
check(len(all3) == 15 and all3[:3] == [8911, 1024651, 1152271] and sum(calc.is_square(8 * n + 1) for n in all3) == 4,
      "three-prime Carmichael numbers below 10^9 with all prime factors 3 mod 4: %d, of which triangular: %d; first: %s"
      % (len(all3), sum(calc.is_square(8 * n + 1) for n in all3), all3[:3]))
check(calc.is_square(8 * 8911 + 1) and 8 * 8911 + 1 == 267 ** 2, "8*8911+1 = 267^2 (8911 is rejected by screen 3)")

print("7. audit section 6: numerical values of the bounds")
def f(x, d):
    return x + 2 * (1 - x) * d / (1 - d)
tab = [("S7 (1/4+delta)^7", lambda d: (0.25 + d) ** 7, [6.1035e-5, 6.1722e-5, 6.2428e-5, 7.0110e-5]),
       ("S7 (1/4+3delta/4)^7", lambda d: (0.25 + 0.75 * d) ** 7, [6.1035e-5, 6.1550e-5, 6.2077e-5, 6.7740e-5]),
       ("Phi4 f(1/4)f(1/16)^3", lambda d: f(1 / 4, d) * f(1 / 16, d) ** 3, [6.1035e-5, 6.3412e-5, 6.5898e-5, 9.5814e-5]),
       ("Phi8 f(1/4)f(1/64)^2", lambda d: f(1 / 4, d) * f(1 / 64, d) ** 2, [6.1035e-5, 6.7507e-5, 7.4449e-5, 1.6770e-4]),
       ("Phi8 f(1/12)f(1/48)^2", lambda d: f(1 / 12, d) * f(1 / 48, d) ** 2, [3.6169e-5, 3.9284e-5, 4.2613e-5, 8.7077e-5]),
       ("Phi8 f(1/25)^3", lambda d: f(1 / 25, d) ** 3, [6.4000e-5, 6.7759e-5, 7.1736e-5, 1.2238e-4]),
       ("Phi8 f(1/10)f(1/40)^2", lambda d: f(1 / 10, d) * f(1 / 40, d) ** 2, [6.2500e-5, 6.6941e-5, 7.1649e-5, 1.3205e-4])]
for name, fn, vals in tab:
    got = [fn(d) for d in (0.0, 4e-4, 0.000807, 0.005)]
    check(all(abs(g - v) <= 6e-5 * v for g, v in zip(got, vals)),
          "%s at delta = 0, 4e-4, 0.000807, 0.005: %s" % (name, ", ".join("%.4e" % g for g in got)))
print("ALL CHECKS PASSED" if OK else "SOME CHECKS FAILED")
