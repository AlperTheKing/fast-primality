#!/usr/bin/env python3
"""Check of the "hybrid" bound used for the 2^-128 validator (lead's independent check, 27 Nov 2026).

Claims checked with the exact acceptance probabilities of SQFT3 (../../grhprime/notes/frobenius/sqft3_ref.py, specification section 6.2)
and the exact count of strong liars (the classical formula for odd composite N with distinct primes p_i,
N - 1 = 2^s d, nu = min v_2(p_i - 1): liars = (1 + (2^(w nu) - 1)/(2^w - 1)) prod gcd(d, p_i - 1)):
  (A) P_t(N, c) <= 2^(w-1) * 24^(-4t) for every composite N whose prime factors are >= 211 and every admissible c;
  (B) (liars/(N-1)) <= 2^(1-w);
  (C) hence P_t * liars/(N-1) <= 24^(-4t): t = 7 ring rounds and one independent strong round give 24^-28 < 2^-128.
The families are small and structured (the worst cases named in the specification); this is a numerical check of a
derivation, not a proof.
"""
import sys, itertools, math
from fractions import Fraction
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "grhprime" / "notes" / "frobenius"))
sys.dont_write_bytecode = True
import sqft3_ref as R

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\0\0"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def v2(m):
    return (m & -m).bit_length() - 1

def mr_liar_fraction(n, ps):
    d = n - 1; d >>= v2(d)
    w = len(ps); nu = min(v2(p - 1) for p in ps)
    prod = 1
    for p in ps: prod *= math.gcd(d, p - 1)
    liars = Fraction(2 ** (w * nu) - 1, 2 ** w - 1) + 1
    return liars * prod / (n - 1)

def admissible_cs(n, limit=60):
    cs = []
    for c in [-1, 2] + list(range(3, limit)):
        if math.gcd(n, 6 * c) != 1 and c not in (-1, 2): continue
        if math.gcd(n, abs(c)) != 1: continue
        if R.qr_symbol(c % n, n) == -1: cs.append(c)
    return cs

B24 = Fraction(1, 24 ** 4)
stats = dict(n=0, worstA=Fraction(0), worstC=Fraction(0), worstB=Fraction(0), argA=None, argC=None)

def check(fac):
    n = 1
    for p, e in fac.items(): n *= p ** e
    ps = list(fac)
    w = len(ps)
    mr = mr_liar_fraction(n, ps)
    rb = mr / Fraction(2) ** (1 - w)
    if rb > stats["worstB"]: stats["worstB"] = rb
    assert rb <= 1, ("MR bound fails", n, fac)
    for c in admissible_cs(n):
        try:
            d = R.exact_round(n, c, fac)
        except ValueError:
            continue
        if d["classes"] == 0: continue
        for t in (1, 2, 3, 7, 8):
            pt = R.exact_t_rounds(d, t)
            ra = pt / (Fraction(2) ** (w - 1) * B24 ** t)
            rc = pt * mr / B24 ** t
            if t == 7:
                if ra > stats["worstA"]: stats["worstA"], stats["argA"] = ra, (n, c, dict(fac))
                if rc > stats["worstC"]: stats["worstC"], stats["argC"] = rc, (n, c, dict(fac))
            assert ra <= 1, ("claim A fails", n, c, fac, t, float(ra))
            assert rc <= 1, ("claim C fails", n, c, fac, t, float(rc))
        stats["n"] += 1

P = [p for p in primes_upto(4000) if p >= 211]
# 1. all products of two distinct primes in [211, 4000)
for p, q in itertools.combinations(P, 2): check({p: 1, q: 1})
n1 = stats["n"]
# 2. the named worst case: p inert, q split, q - 1 | p^2 - 1, for larger p
big = [p for p in primes_upto(60000) if p >= 211]
bigset = set(big)
for p in big[:1500]:
    m = p * p - 1
    for dv in range(210, 60000, 2):
        if m % dv == 0 and (dv + 1) in bigset and dv + 1 != p: check({p: 1, dv + 1: 1})
n2 = stats["n"] - n1
# 3. three primes: all triples from the first 60 primes >= 211, and (k+1)(5k+1)(9k+1), (6k+1)(12k+1)(18k+1) shapes
for tr in itertools.combinations(P[:60], 3): check({p: 1 for p in tr})
for mults in ((1, 5, 9), (6, 12, 18), (1, 2, 3), (2, 4, 14), (1, 3, 5)):
    for k in range(30, 40000):
        tr = [m * k + 1 for m in mults]
        if all(x in bigset for x in tr): check({p: 1 for p in tr})
n3 = stats["n"] - n1 - n2
# 4. four and five primes, prime powers, repeated factors
for tr in itertools.combinations(P[:22], 4): check({p: 1 for p in tr})
for tr in itertools.combinations(P[:14], 5): check({p: 1 for p in tr})
for p in P[:200]:
    check({p: 3}); check({p: 5})
    for q in P[:40]:
        if q != p: check({p: 2, q: 1}); check({p: 3, q: 1})
n4 = stats["n"] - n1 - n2 - n3
print("pairs", n1, "structured pairs", n2, "triples", n3, "others", n4, "(counts are (N, c) cases with a possible accept)")
print("max of P_7 / (2^(w-1) 24^-28):", float(stats["worstA"]), "at", stats["argA"])
print("max of MR liar fraction / 2^(1-w):", float(stats["worstB"]))
print("max of P_7 * MR / 24^-28:", float(stats["worstC"]), "at", stats["argC"])
print("24^-28 = 2^%.3f" % (-28 * math.log2(24)))
