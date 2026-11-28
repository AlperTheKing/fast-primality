#!/usr/bin/env python3
"""limit_check.py - checks for section 5 of anchor_audit.md.

(a) The numbers quoted in limit.md for delta = 0.000807, and their analogues
    for delta = 4e-4 (the bias claimed in SPEC.md).
(b) Exhaustive check, for all primes p = 1 (mod 4) below 400 and all exponents
    1 <= t <= 2(p-1), of the full-width statement behind the exponent bound:
    the image of the quadratic non-residues under x -> x^t has exactly
    H = h / gcd(2, h) elements, h = (p-1)/gcd(t, p-1); hence a test with at most
    m admissible values needs H <= m, which forces h <= 2m and
    t >= gcd(t, p-1) >= (p-1)/(2m).  Also lists cases with h <= 2m but H > m
    (the counting inequality (p-1)/2 <= m g alone is necessary, not sufficient).
(c) Rounds needed by k-level anchoring: for each k the worst case of
    P = 2^((1-r)(1+k(m-1))) / D^m over the classes r = 1, 2, >= 3, and the least
    D0 such that excluding all squarefree semiprimes with D < D0 gives P <= 1e-4.
(d) N = 8911 and odd prime divisors q of N-1: for which q does the power
    a^((N-1)/(2q)) carry information beyond a^((N-1)/2).
"""
from fractions import Fraction
from math import gcd

# ---------------------------------------------------------------- (a) ----
print("(a) constants")
for delta in (Fraction(807, 10 ** 6), Fraction(4, 10 ** 4)):
    lhs = (1 - delta) / 2
    rhs = 2 * (Fraction(1, 5) + delta)
    eta = 2 * delta / (1 - delta)
    m1 = max(m for m in range(1, 5000) if delta < Fraction(1, (2 * m + 1) ** 2))
    m2 = max(m for m in range(1, 5000) if m * eta < 1)
    print(f"  delta = {float(delta)}: (1-delta)/2 = {float(lhs):.7f}; m = 2, h = 5: m(1/h + delta) = {float(rhs):.6f}; "
          f"delta < 1/(2m+1)^2 holds for m <= {m1}; eta = 2 delta/(1-delta) = {float(eta):.7f}, m eta < 1 for m <= {m2}")
    # sharp form of the m = 2 inequality: smallest h excluded
    for m in (2, 4, 6):
        bad = [h for h in range(1, 200) if lhs > m * (Fraction(1, h) + delta)]
        print(f"     m = {m}: (1-delta)/2 <= m(1/h + delta) fails exactly for h >= {min(bad)}")

# ---------------------------------------------------------------- (b) ----
print("(b) exhaustive check of the image size of the non-residues")
def is_prime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))

nchecked = 0
insufficient = []
for p in range(5, 400, 4):
    if not is_prime(p):
        continue
    nonres = [a for a in range(1, p) if pow(a, (p - 1) // 2, p) == p - 1]
    for t in range(1, 2 * (p - 1) + 1):
        g = gcd(t, p - 1)
        h = (p - 1) // g
        H = h // gcd(2, h)
        img = {pow(a, t, p) for a in nonres}
        assert len(img) == H, (p, t)
        # the lower bound: with m = |img| admissible values, t >= (p-1)/(2m)
        m = len(img)
        assert h <= 2 * m and t * 2 * m >= p - 1
        nchecked += 1
        if h % 2 == 1 and h > 1 and len(insufficient) < 3 and t < p - 1:
            # here (p-1)/2 <= m' g already for m' = (h+1)/2 < H values, yet H = h values are needed
            insufficient.append((p, t, h, H))
print(f"  {nchecked} pairs (p, t) checked: image size = h/gcd(2,h) always; t >= (p-1)/(2m) always")
for p, t, h, H in insufficient:
    mm = (h + 1) // 2
    print(f"  example: p = {p}, t = {t}: h = {h}; the count (p-1)/2 <= m g allows m = {mm}, "
          f"but the non-residues take H = {H} values")

# ---------------------------------------------------------------- (c) ----
print("(c) k-level anchoring: least number of rounds m with worst-case bound <= 1e-4,")
print("    for uniform bases (delta = 0) and for a base law with character bias delta = 4e-4")
print("    (bound = max over classes of f(A) f(C_k)^(m-1), f(x) = x + 2(1-x) delta/(1-delta))")
target = Fraction(1, 10 ** 4)
print("  | k | delta | m | r>=3 class | least D0 (r=2 squarefree must have D >= D0) | r=2 class at D0 | overall bound |")
for k in range(2, 13):
    for delta in (Fraction(0), Fraction(4, 10 ** 4)):
        eta = 2 * delta / (1 - delta)
        f = lambda x: x + (1 - x) * eta
        pmin = 2 ** k + 1                         # every prime factor is 1 mod 2^s, s >= k
        done = False
        for m in (2, 3, 4, 5):
            r3 = f(Fraction(1, 4)) * f(Fraction(1, 4 ** k)) ** (m - 1)
            if r3 > target:
                continue
            D0 = 2                                # r = 2 squarefree: A = 1/(2D), C = 1/(2^k D), D even
            while D0 < 2000 and f(Fraction(1, 2 * D0)) * f(Fraction(1, 2 ** k * D0)) ** (m - 1) > target:
                D0 += 2
            if D0 >= 2000:
                continue
            r2 = f(Fraction(1, 2 * D0)) * f(Fraction(1, 2 ** k * D0)) ** (m - 1)
            r2ns = f(Fraction(1, 2 * pmin)) * f(Fraction(1, 2 ** k * pmin)) ** (m - 1)   # D >= p
            r1 = f(Fraction(1, pmin ** 2)) ** m                                          # D >= p^2
            bound = max(r3, r2, r2ns, r1)
            print(f"  | {k} | {float(delta):g} | {m} | {float(r3):.3e} | {D0} | {float(r2):.3e} | {float(bound):.3e} |")
            done = True
            break
        if not done:
            print(f"  | {k} | {float(delta):g} | no m <= 5 works |")
print("  floor of the transfer bound for two rounds at delta = 4e-4: f(1/4) * 2 delta/(1-delta) = "
      f"{float((Fraction(1, 4) + Fraction(3, 4) * 2 * Fraction(4, 10 ** 4) / (1 - Fraction(4, 10 ** 4))) * 2 * Fraction(4, 10 ** 4) / (1 - Fraction(4, 10 ** 4))):.4e}")

print("  families to exclude for a given D (N = (1+aw)(1+cw), D = a c, a odd, c even, gcd(a, c) = 1):")
for D in range(2, 18, 2):
    j = (D & -D).bit_length() - 1
    odd = D >> j
    fam = []
    for a in range(1, odd + 1):
        if odd % a == 0 and gcd(a, odd // a) == 1:
            b = odd // a
            c = (1 << j) * b
            fam.append(f"(a,c)=({a},{c}): {4 * a * c}N+{(c - a) ** 2} square")
    print(f"    D = {D}: " + "; ".join(fam))

# ---------------------------------------------------------------- (d) ----
print("(d) N = 8911 = 7*19*67, N-1 = 2 * 3^4 * 5 * 11")
N, ps = 8911, (7, 19, 67)
units = [a for a in range(1, N) if gcd(a, N) == 1]
H = [a for a in units if pow(a, (N - 1) // 2, N) in (1, N - 1)]
print(f"  strong liars = H = {{a : a^((N-1)/2) = +-1}}: {len(H)} of {len(units)} units")
for q in (3, 5, 11):
    same = all(pow(a, (N - 1) // (2 * q), N) == pow(a, (N - 1) // 2, N) for a in units)
    vals = len({pow(a, (N - 1) // (2 * q), N) for a in H})
    print(f"  q = {q}: a^((N-1)/(2q)) = a^((N-1)/2) for every unit: {same}; "
          f"distinct values of a^((N-1)/(2q)) on H: {vals}")
