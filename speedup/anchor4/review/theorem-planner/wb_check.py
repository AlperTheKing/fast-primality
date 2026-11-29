#!/usr/bin/env python3
"""Reviewer's white-box check of a4.c's planning functions against exact arithmetic.

usage: wb_check.py [N]      (needs ./wb built from wb.c)
  1. certified_exponent on N random and adversarial tuples (bits, D, R, d, r) against the
     exact floor of the Theorem's e.
  2. best_plan against a brute-force search with the exact exponent (soundness: the returned
     plan must certify k; optimality: its cost must be the minimum within the limits).
  3. sqft3_rounds / reported fallback exponent for every k in 1..4096 against
     16 / 331776^t in exact integers.
  4. tested_level and anchor_bound.
"""
import os, random, subprocess, sys
from fractions import Fraction
from math import floor

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
WB = os.path.join(HERE, "wb")
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
rnd = random.Random(4242)

ROWS = [(2, 2, 1, Fraction(2, 3)), (3, 1, 0, Fraction(4, 3)), (3, 2, 0, Fraction(2, 3)), (3, 3, 1, Fraction(2, 5)),
        (4, 2, 1, Fraction(10, 9)), (4, 3, 1, Fraction(2, 3)), (4, 4, 1, Fraction(2, 15))]

def exponent(bits, D, R, d, r):
    best = None
    for Om, om, tau, alpha in ROWS:
        delta = max(0, floor(alpha * (bits - 1)) - tau)
        val = R * delta + (D ** (R * (om - 1)) * d ** (r * (Om - 1))).bit_length() - 1
        best = val if best is None else min(best, val)
    return min(best, (D ** (4 * R) * d ** (4 * r)).bit_length() - 1)

def ask(lines):
    p = subprocess.run([WB], input="\n".join(lines) + "\n", capture_output=True, text=True, env=dict(os.environ, A4_WB="1"))
    out = p.stdout.strip().split("\n")
    assert len(out) == len(lines), (len(out), len(lines), p.stderr[:200])
    return out

def rand_order(maxbits):
    kind = rnd.randrange(6)
    if kind == 0:
        return 2 ** rnd.randint(1, 16)
    if kind == 1:
        return 2
    if kind == 2:
        return rnd.randint(2, 1 << rnd.randint(2, maxbits))
    if kind == 3:                                   # just below / at / above a power of two
        e = rnd.randint(2, maxbits)
        return max(2, (1 << e) + rnd.choice((-1, 0, 1)))
    if kind == 4:
        x = 2
        for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
            if rnd.random() < 0.4:
                x *= q ** rnd.randint(1, 3)
        return x
    return rnd.randint(2, 1 << 20) * rnd.randint(1, 1 << 20)

bad = 0
# ---- 1. certified_exponent
cases = []
for _ in range(N):
    bits = rnd.choice([rnd.randint(2, 64), rnd.randint(64, 2048), rnd.randint(2048, 20000)])
    D = rand_order(rnd.choice((24, 64, 200)))
    d = rand_order(rnd.choice((24, 64, 200)))
    if rnd.random() < 0.3:
        d = D
    R = rnd.randint(1, 12)
    r = rnd.randint(0, 40)
    cases.append((bits, D, R, d, r))
out = ask(["ce %d %d %d %d %d" % c for c in cases])
mism = 0
for c, o in zip(cases, out):
    e = exponent(*c)
    if int(o) != e:
        mism += 1
        bad += 1
        if mism <= 10:
            print("CE MISMATCH", c, "a4:", o, "exact:", e)
print("certified_exponent: %d tuples, mismatches %d" % (len(cases), mism))

# approx_exponent never exceeds the exact real value by more than rounding noise?
out = ask(["ae %d %d %d %d %d" % c for c in cases])
maxdiff = 0.0
for c, o in zip(cases, out):
    e = exponent(*c)
    diff = float(o) - e          # approx (real) minus floor(exact): should lie in [0, 1) up to noise
    if diff < -1e-6 or diff > 1 + 1e-6:
        bad += 1
        print("AE off", c, o, e)
    maxdiff = max(maxdiff, diff)
print("approx_exponent - floor(exact): max %.6f (expected in [0,1))" % maxdiff)

# ---- 2. best_plan
MAXR, MAXr = 12, 40
cases = []
for _ in range(N // 4):
    bits = rnd.choice([rnd.randint(8, 64), rnd.randint(64, 2048), rnd.randint(2048, 9000)])
    D = rand_order(rnd.choice((8, 24, 64)))
    d = rand_order(rnd.choice((8, 24, 64)))
    if rnd.random() < 0.5:
        d = D
    k = rnd.choice((1, 40, 64, 65, 100, 127, 128, 129, 192, 256, 512))
    cost = rnd.choice((2.65, 3.0))
    cases.append((bits, D, d, k, cost))
# exact powers of two on the boundary (float search asks for k + 1e-6)
for e2 in range(1, 17):
    for k in (64, 128, 256):
        cases.append((2048, 2 ** e2, 2, k, 3.0))
        cases.append((2048, 2 ** e2, 2 ** e2, k, 2.65))
out = ask(["bp %d %d %d %d %.2f" % c for c in cases])
unsound = subopt = noplan = 0
worst = 0.0
for c, o in zip(cases, out):
    bits, D, d, k, cost = c
    cst, R, r = o.split()
    cst, R, r = float(cst), int(R), int(r)
    best = None
    for RR in range(1, MAXR + 1):
        for rr in range(0, MAXr + 1):
            if exponent(bits, D, RR, d, rr) >= k:
                cc = cost * RR + rr
                if best is None or cc < best[0] - 1e-12:
                    best = (cc, RR, rr)
                break
    if R >= 0:
        if exponent(bits, D, R, d, r) < k:
            unsound += 1
            bad += 1
            print("BP UNSOUND", c, o)
        if best is not None and cst > best[0] + 1e-9:
            subopt += 1
            worst = max(worst, cst - best[0])
            if subopt <= 8:
                print("BP suboptimal", c, "a4:", o, "exact optimum:", best)
    else:
        if best is not None:
            noplan += 1
            if noplan <= 8:
                print("BP no plan although one exists", c, best)
print("best_plan: %d cases, unsound %d, suboptimal %d (worst extra cost %.2f), missed plans %d" % (len(cases), unsound, subopt, worst, noplan))

# ---- 3. SQFT3 rounds and exponent, every admissible k
out = ask(["sq %d" % k for k in range(1, 4097)])
sq_bad = 0
for k, o in zip(range(1, 4097), out):
    t, e = map(int, o.split())
    exact = (331776 ** t).bit_length() - 1 - 4            # largest E with 16/331776^t <= 2^-E
    assert 2 ** (exact + 4) <= 331776 ** t < 2 ** (exact + 5)
    tmin = 1
    while 331776 ** tmin < 2 ** (k + 4):
        tmin += 1
    if e != exact or e < k or t != tmin:
        sq_bad += 1
        bad += 1
        if sq_bad <= 10:
            print("SQ MISMATCH k=%d a4: t=%d e=%d exact: tmin=%d e=%d" % (k, t, e, tmin, exact))
print("sqft3 rounds/exponent for k=1..4096: mismatches %d" % sq_bad)

# ---- 4. tested_level, anchor_bound
cases = []
for q in (2, 3, 5, 7, 11, 13, 31, 37, 47, 53, 127, 1021, 1031, 4093, 65537, 1048573):
    for v in (1, 2, 3, 5, 10, 15, 16, 17, 20, 21, 40, 100):
        cases.append((q, v))
out = ask(["tl %d %d" % c for c in cases])
tl_bad = 0
for (q, v), o in zip(cases, out):
    kap, Q = map(int, o.split())
    cap = 1 << 16 if q == 2 else 1 << 20
    exp_k = 1
    while exp_k < v and q ** (exp_k + 1) <= cap:
        exp_k += 1
    if kap != exp_k or Q != q ** kap or kap < 1 or kap > v:
        tl_bad += 1
        bad += 1
        print("TL MISMATCH", q, v, o)
print("tested_level: %d cases, mismatches %d" % (len(cases), tl_bad))
out = ask(["ab %d" % b for b in (2, 64, 313, 314, 512, 1024, 2048, 4096, 7094, 7095, 8192, 20000)])
print("anchor_bound:", list(zip((2, 64, 313, 314, 512, 1024, 2048, 4096, 7094, 7095, 8192, 20000), out)))
print("TOTAL BAD:", bad)
