#!/usr/bin/env python3
"""theorems_constants.py: the numbers of notes/THEOREMS.md, in exact arithmetic.

Run:  python3 -B theorems_constants.py        (one thread, about half a minute)

Rules of the computation
- All arithmetic is in exact rationals (fractions.Fraction).
- The irrational inputs are enclosed in rational intervals:
    ln 2 = sum_{k>=1} 1/(k 2^k),          tail after n terms < 1/((n+1) 2^n);
    ln 3 = 2 atanh(1/2) = 2 sum_{j>=0} 2^-(2j+1)/(2j+1),  tail after n terms < (8/3) 2^-(2n+1)/(2n+1);
    4^(-1/3) from integer cube roots.
- Every bound is evaluated at an upper end of its inputs (all bounds are increasing in
  delta and in the class pair (A, C)), so the printed value is a rigorous upper bound.
  Upper bounds are rounded UP, thresholds DOWN, to the number of significant digits shown.
- The bias constants used are the confirmed linear forms of notes/sampler_bound_A.md
  (Corollary A) and notes/sampler_bound_B.md (Corollary B2); nothing else is taken from
  the analytic notes, except in part [2b], which re-checks the last arithmetic step of
  Corollary B2 from the closed forms of note B, Lemmas 7.1 and 7.2.
- Counting facts (class tables, formulas) are those of notes/anchor_audit.md as
  confirmed by notes/anchor_review.md; part [6] re-checks the extremal examples.
"""

from fractions import Fraction as F
from math import gcd, isqrt
from collections import Counter
import time

T0 = time.time()
T = 2 ** 64
TWO32 = 2 ** 32
SIG = 12  # significant digits of the printed bounds


# ---------------------------------------------------------------- utilities
def ceil_sig(x, n=SIG):
    """Decimal string of x > 0 rounded UP to n significant digits."""
    x = F(x)
    assert x > 0
    e = len(str(x.numerator)) - len(str(x.denominator))
    while F(10) ** e > x:
        e -= 1
    while F(10) ** (e + 1) <= x:
        e += 1
    scaled = x / F(10) ** (e - n + 1)          # in [10^(n-1), 10^n)
    m = -((-scaled.numerator) // scaled.denominator)
    if m == 10 ** n:
        m //= 10
        e += 1
    s = str(m)
    return f"{s[0]}.{s[1:]}e{e:+03d}"


def floor_sig(x, n=6):
    """Decimal string of x > 0 rounded DOWN to n significant digits."""
    x = F(x)
    assert x > 0
    e = len(str(x.numerator)) - len(str(x.denominator))
    while F(10) ** e > x:
        e -= 1
    while F(10) ** (e + 1) <= x:
        e += 1
    scaled = x / F(10) ** (e - n + 1)
    m = scaled.numerator // scaled.denominator
    s = str(m)
    return f"{s[0]}.{s[1:]}e{e:+03d}"


def ln2_enclosure(n=230):
    s = sum(F(1, k * 2 ** k) for k in range(1, n + 1))
    return s, s + F(1, (n + 1) * 2 ** n)


def ln3_enclosure(n=120):
    s = 2 * sum(F(1, (2 * j + 1) * 2 ** (2 * j + 1)) for j in range(n))
    return s, s + F(8, 3) * F(1, (2 * n + 1) * 2 ** (2 * n + 1))


def inv_cbrt4_enclosure(digits=40):
    """Enclosure of 4^(-1/3)."""
    scale = 10 ** digits
    m = integer_cbrt(4 * scale ** 3)           # floor(4^(1/3) 10^digits)
    assert m ** 3 <= 4 * scale ** 3 < (m + 1) ** 3
    return F(scale, m + 1), F(scale, m)


def integer_cbrt(n):
    """floor(n^(1/3)) for n >= 1: integer Newton iteration started above the root."""
    x = 1 << ((n.bit_length() + 2) // 3 + 1)   # x^3 > n
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x ** 3 > n:          # at most a few steps
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    return x


LN2_LO, LN2_HI = ln2_enclosure()
LN3_LO, LN3_HI = ln3_enclosure()
assert LN2_HI - LN2_LO < F(1, 10 ** 60) and LN3_HI - LN3_LO < F(1, 10 ** 60)

print("theorems_constants.py")
print("[1] enclosures: ln2 in [%s, %s], ln3 in [%s, %s]" % (
    floor_sig(LN2_LO, 20), ceil_sig(LN2_HI, 20), floor_sig(LN3_LO, 20), ceil_sig(LN3_HI, 20)))

# ---------------------------------------------------------------- [2] Lemma 1
A_SLOPE, A_CONST = F(1465, 1000), F(81, 10)      # Corollary A, every q >= 3
B_SLOPE, B_CONST = F(13023, 10000), F(109, 10)   # Corollary B2, ln q <= 2^25 ln 2
B_MAX_BITS = 2 ** 25


def delta_A(bits):
    """Upper bound of (1.465 ln N + 8.1)/2^32 for every N < 2^bits."""
    return (A_SLOPE * bits * LN2_HI + A_CONST) / TWO32


def delta_B(bits):
    """Upper bound of (1.3023 ln N + 10.9)/2^32 for every N < 2^bits (bits <= 2^25)."""
    assert bits <= B_MAX_BITS
    return (B_SLOPE * bits * LN2_HI + B_CONST) / TWO32


DELTA_FINAL = F(31, 10 ** 6)        # one constant for 2^64 < N < 2^131072, from A alone and from B alone
DELTA_B_DOMAIN = F(27551, 10 ** 9)  # the constant of Corollary B3
DELTA_SPEC = F(4, 10 ** 4)          # SPEC 2.5 target, used by the round-1 program
assert delta_A(131072) <= DELTA_FINAL
assert delta_B(131072) <= DELTA_B_DOMAIN <= DELTA_FINAL

BITS = [1024, 2048, 4096, 8192, 16384, 131071, 131072]
print("\n[2] Lemma 1 at T = 2^64: per-N linear forms evaluated at ln N = b ln 2 (bound for every N < 2^b)")
print("    b        delta_B = (1.3023 lnN + 10.9)/2^32    delta_A = (1.465 lnN + 8.1)/2^32")
for b in BITS:
    print("    %-7d  %-36s  %s" % (b, ceil_sig(delta_B(b)), ceil_sig(delta_A(b))))
print("    domain constants: delta_B(2^131072) <= %s <= 2.7551e-5;  delta_A(2^131072) <= %s <= 3.1e-5"
      % (ceil_sig(delta_B(131072), 6), ceil_sig(delta_A(131072), 6)))


def max_bits_for(slope, const, target, maxbits=None):
    """Largest integer b with (slope*b*ln2 + const)/2^32 <= target, rigorously."""
    lnq = (target * TWO32 - const) / slope          # exact
    b = int(lnq / LN2_HI)                           # floor, safe side
    assert (slope * b * LN2_HI + const) / TWO32 <= target
    if (slope * (b + 1) * LN2_LO + const) / TWO32 <= target:
        b2 = int(lnq / LN2_LO)
        raise SystemExit("ln2 enclosure too wide: %d %d" % (b, b2))
    if maxbits is not None:
        assert b <= maxbits
    return b, lnq


for name, sl, cs, mb in (("B", B_SLOPE, B_CONST, B_MAX_BITS), ("A", A_SLOPE, A_CONST, None)):
    b, lnq = max_bits_for(sl, cs, DELTA_SPEC, mb)
    print("    largest N with delta_%s <= 4e-4: every N < 2^%d (ln N <= %s); fails beyond b = %d"
          % (name, b, floor_sig(lnq, 9), b + 1))

# ---------------------------------------------------------------- [2b] re-check of Corollary B2
lam_lo, lam_hi = 64 * LN2_LO, 64 * LN2_HI
c43_lo, c43_hi = inv_cbrt4_enclosure()
t16 = F(1, 2 ** 16)                 # T^(-1/4)
t32 = F(1, 2 ** 32)                 # T^(-1/2)
t6_lo, t6_hi = F(1, 2 ** 10) * c43_lo, F(1, 2 ** 10) * c43_hi   # T^(-1/6) = 2^(-32/3)
# J*/(T^(5/2)/lambda) = 1 + 46/(15 lam) + 6304/(225 lam^2) + (15/(8 ln2)) lam T^(-1/4) + 13.2233 lam T^(-1/2)
Jst_hi = (1 + F(46, 15) / lam_lo + F(6304, 225) / lam_lo ** 2
          + F(15, 8) / LN2_LO * lam_hi * t16 + F(132233, 10000) * lam_hi * t32)
# PP*/(T^(5/2)/lambda) = 1.25506 + lam T^(-1/6)/3 + lam T^(-1/4) ln(lam/(3 ln2)),  lam/(3 ln 2) = 64/3
ln643_hi = 6 * LN2_HI - LN3_LO
PPst_hi = F(125506, 100000) + lam_hi * t6_hi / 3 + lam_hi * t16 * ln643_hi
shrink = 1 - F(16, 10 ** 11)        # Den >= (T^3/lambda)(1 - 1.6e-10) for ln q <= 2^25 ln 2
c1, c2, c3, V0 = F(60652, 10000), F(301528, 10000), F(59748, 10000), F(65810, 10000)
a0 = (F(6, 5) * Jst_hi + lam_hi * t32 * (c1 / 5 + 2 * c2 / 3 + 3 / LN3_LO)) / shrink
tsq = c1 * F(10800173, 10 ** 7) + c2 * F(10921916, 10 ** 7) + c3 + 3 * V0 + 3 + F(3, 4)
c0 = (6 * F(10800173, 10 ** 7) * Jst_hi + 3 * PPst_hi + lam_hi * t32 * tsq) / shrink
# check of the denominator claim of the proof of Corollary B2
den_loss = 3 * (1 + F(2 ** 25) * LN2_HI / LN3_LO) * lam_hi / T + F(4) / T
assert den_loss < F(16, 10 ** 11)
assert a0 <= F(13023, 10000) and c0 <= F(109, 10)
print("\n[2b] re-check of the last step of Corollary B2 (closed forms J*, PP* of note B, Lemmas 7.1, 7.2):")
print("    J*/(T^2.5/lam) <= %s, PP*/(T^2.5/lam) <= %s, a0 <= %s (<= 1.3023), c0 <= %s (<= 10.9)"
      % (ceil_sig(Jst_hi, 10), ceil_sig(PPst_hi, 10), ceil_sig(a0, 12), ceil_sig(c0, 12)))
print("    denominator loss 3(1 + 2^25 ln2/ln3) lam/T + 4/T <= %s < 1.6e-10" % ceil_sig(den_loss, 4))

# ---------------------------------------------------------------- [3] the bounds


def f(x, d):
    """Transfer function of Theorem 4(b): bound for nu(E | J = -1), E of uniform mass x."""
    return x + 2 * (1 - x) * d / (1 - d)


def s7(d):
    return (F(1, 4) + F(3, 4) * d) ** 7


def s7_spec(d):
    return (F(1, 4) + d) ** 7


PHI4_ROWS = [("r=1 (N=p^e)", F(1, 25), F(1, 25)),
             ("r=2 squarefree (D>=4)", F(1, 8), F(1, 16)),
             ("r=2 repeated factor (D>=5)", F(1, 10), F(1, 20)),
             ("r=3", F(1, 4), F(1, 16)),
             ("r>=4", F(1, 8), F(1, 64))]
PHI8_ROWS = [("r=1 (N=p^e)", F(1, 289), F(1, 289)),
             ("r=2 squarefree (D>=6)", F(1, 12), F(1, 48)),
             ("r=2 repeated factor (D>=17)", F(1, 34), F(1, 136)),
             ("r=3", F(1, 4), F(1, 64)),
             ("r>=4", F(1, 8), F(1, 512))]
PHI8_SPEC_ROWS = [("SPEC (1/25,1/25)", F(1, 25), F(1, 25)),
                  ("SPEC (1/10,1/40)", F(1, 10), F(1, 40)),
                  ("SPEC (1/4,1/64)", F(1, 4), F(1, 64))]


def product_bound(rows, m, d):
    best = None
    for name, A, C in rows:
        v = f(A, d) * f(C, d) ** (m - 1)
        if best is None or v > best[0]:
            best = (v, name)
    return best


def refined(A, C, m, d):
    """Max of sum_O y_O^m over 0 <= y_O <= f(C), sum y_O <= f(A) (convexity)."""
    fa, fc = f(A, d), f(C, d)
    q = fa // fc
    return q * fc ** m + (fa - q * fc) ** m


def refined_bound(rows, m, d):
    return max((refined(A, C, m, d), name) for name, A, C in rows)


UNI = F(1, 4 ** 7)
assert s7(0) == UNI and product_bound(PHI4_ROWS, 4, 0)[0] == UNI and product_bound(PHI8_ROWS, 3, 0)[0] == UNI
assert product_bound(PHI8_SPEC_ROWS, 3, 0)[0] == F(1, 25 ** 3)


def all_bounds(d):
    p4, n4 = product_bound(PHI4_ROWS, 4, d)
    p8, n8 = product_bound(PHI8_ROWS, 3, d)
    r4, _ = refined_bound(PHI4_ROWS, 4, d)
    r8, _ = refined_bound(PHI8_ROWS, 3, d)
    assert n4 == "r=3" and n8 == "r=3", (n4, n8)
    return dict(S7=s7(d), Phi4=p4, Phi8=p8, Phi4_ref=r4, Phi8_ref=r8,
                S7_spec=s7_spec(d), Phi8_spec=product_bound(PHI8_SPEC_ROWS, 3, d)[0])


print("\n[3] short-base bounds (normative: S7, Phi4, Phi8 = product bounds of Theorem 5; *_ref = optional refinement)")
cols = [("delta = 0 (uniform)", F(0)), ("delta = 2.7551e-5 (B3)", DELTA_B_DOMAIN),
        ("delta = 3.1e-5 (FINAL)", DELTA_FINAL), ("delta = 4e-4 (SPEC)", DELTA_SPEC)]
for label, d in cols:
    v = all_bounds(d)
    print("    %s" % label)
    print("      S7   (1/4+3d/4)^7       %s   [SPEC form (1/4+d)^7: %s]" % (ceil_sig(v["S7"]), ceil_sig(v["S7_spec"])))
    print("      Phi4 f(1/4)f(1/16)^3    %s   [refinement: %s]" % (ceil_sig(v["Phi4"]), ceil_sig(v["Phi4_ref"])))
    print("      Phi8 f(1/4)f(1/64)^2    %s   [refinement: %s; SPEC pairs: %s]"
          % (ceil_sig(v["Phi8"]), ceil_sig(v["Phi8_ref"]), ceil_sig(v["Phi8_spec"])))

print("\n    per-N delta (bound for every N < 2^b in the branch; rows of the product bound; relative excess over 4^-7)")
for which, dfun in (("delta_B", delta_B), ("delta_A", delta_A)):
    print("    with %s:" % which)
    print("      b        S7                   Phi4                 Phi8                 excess S7/Phi4/Phi8")
    for b in BITS:
        d = dfun(b)
        v = all_bounds(d)
        ex = ["%.6f%%" % float((v[k] / UNI - 1) * 100) for k in ("S7", "Phi4", "Phi8")]
        print("      %-7d  %s  %s  %s  %s" % (b, ceil_sig(v["S7"]), ceil_sig(v["Phi4"]), ceil_sig(v["Phi8"]), "/".join(ex)))
    d = dfun(16384)
    v = all_bounds(d)
    print("      at b = 16384 the largest excess is %s (%s 0.1%%)"
          % ("%.6f%%" % float((v["Phi8"] / UNI - 1) * 100), "below" if v["Phi8"] < UNI * F(1001, 1000) else "NOT below"))

print("\n    per-N refinement (optional), Phi4 / Phi8, with delta_B and delta_A:")
for b in BITS:
    vB, vA = all_bounds(delta_B(b)), all_bounds(delta_A(b))
    print("      %-7d  B: %s / %s   A: %s / %s" % (b, ceil_sig(vB["Phi4_ref"]), ceil_sig(vB["Phi8_ref"]),
                                                  ceil_sig(vA["Phi4_ref"]), ceil_sig(vA["Phi8_ref"])))

# check against the round-1 implementation constants (12 decimal places there)
v = all_bounds(DELTA_SPEC)
print("\n    round-1 constants (delta = 4e-4, SPEC formulas): S7 %s, Phi4 %s, Phi8 %s"
      % (ceil_sig(v["S7_spec"], 8), ceil_sig(v["Phi4"], 8), ceil_sig(v["Phi8_spec"], 8)))
print("    (impl/REPORT.md: 0.000061722041, 0.000063411680, 0.000067759165)")

# ---------------------------------------------------------------- [4] robustness thresholds


def largest_delta(fun, target, hi=F(1, 3), steps=64):
    lo = F(0)
    assert fun(lo) <= target
    for _ in range(steps):
        mid = (lo + hi) / 2
        if fun(mid) <= target:
            lo = mid
        else:
            hi = mid
    return lo


print("\n[4] largest delta keeping each bound <= target (rounded down)")
for target, tl in ((F(1, 10 ** 4), "1e-4"), (F(7, 10 ** 5), "7e-5")):
    th = [largest_delta(s7, target), largest_delta(lambda d: product_bound(PHI4_ROWS, 4, d)[0], target),
          largest_delta(lambda d: product_bound(PHI8_ROWS, 3, d)[0], target)]
    print("    <= %s: S7 %s, Phi4 %s, Phi8 %s;  factor over delta_FINAL: %s"
          % (tl, floor_sig(th[0], 5), floor_sig(th[1], 5), floor_sig(th[2], 5),
             ", ".join("%.0f" % float(x / DELTA_FINAL) for x in th)))

# ---------------------------------------------------------------- [5] limits
print("\n[5] limits")
# 5.1 N = 3 mod 4, liar subgroup of index 4: lower bound for m rounds under the base law
# pi0 = mu0(p | N) <= omega * w(3)/Z,  w(3) < 3T^2,  Z >= (T-2)(T^2-T-816)/lam - w(2) (note B, 2.3)
Zlow = F((T - 2) * (T * T - T - 816)) / lam_hi - 3 * T * T
pi0_3 = 3 * 3 * T * T / Zlow          # three prime factors below T at most
for d, dl in ((DELTA_FINAL, "3.1e-5"), (DELTA_SPEC, "4e-4")):
    low6 = ((1 - pi0_3) * (F(1, 4) - F(3, 4) * d)) ** 6
    up7 = s7(d)
    print("    S7 extremal input, delta = %s: 6 rounds accept with probability >= %s (> 1e-4: %s); "
          "7 rounds <= %s; pi0 <= %s" % (dl, floor_sig(low6, 6), low6 > F(1, 10 ** 4), ceil_sig(up7, 6), ceil_sig(pi0_3, 3)))
print("    uniform: 4^-6 = %s > 1e-4 >= 4^-7 = %s" % (ceil_sig(F(1, 4 ** 6), 6), ceil_sig(UNI, 6)))


# 5.2 level-k anchoring, m rounds, product bound; classes of anchor_audit 7.2
def level_classes(k):
    p = 2 ** k + 1  # every prime factor is 1 mod 2^s, s >= k, hence >= 2^k + 1
    return [("r=3", F(1, 4), F(1, 4 ** k)),
            ("r>=4", F(1, 8), F(1, 2 ** (3 * k))),
            ("r=1", F(1, p * p), F(1, p * p)),
            ("r=2 repeated", F(1, 2 * p), F(1, 2 ** k * p))]


def level_result(k, m, d, target=F(1, 10 ** 4), Dmax=400):
    vals = [(f(A, d) * f(C, d) ** (m - 1), n) for n, A, C in level_classes(k)]
    fixed = max(vals)
    if fixed[0] > target:
        return None
    D = 2
    while f(F(1, 2 * D), d) * f(F(1, 2 ** k * D), d) ** (m - 1) > target:
        D += 2
        if D > Dmax:
            return None
    sq = f(F(1, 2 * D), d) * f(F(1, 2 ** k * D), d) ** (m - 1)
    return list(range(2, D, 2)), max(fixed[0], sq)


def screens_for(Ds):
    out = []
    for D in Ds:
        for a in range(1, D + 1, 2):
            if D % a == 0:
                c = D // a
                if c % 2 == 0 and gcd(a, c) == 1:
                    out.append("%dN+%d" % (4 * a * c, (c - a) ** 2))
    return out


print("    level-k anchoring (N = 1 mod 2^k), least rounds m for a proven 1e-4 and the even D that must be screened:")
print("    k   | uniform: m, D screened, bound      | delta = 3.1e-5: m, D, bound          | delta = 4e-4: m, D, bound")
for k in range(2, 13):
    row = []
    for d in (F(0), DELTA_FINAL, DELTA_SPEC):
        for m in range(1, 6):
            res = level_result(k, m, d)
            if res is not None:
                Ds, bd = res
                row.append("%d, %-12s %s" % (m, "{" + ",".join(map(str, Ds)) + "}" if Ds else "none", ceil_sig(bd, 4)))
                break
        else:
            row.append("> 5")
    print("    %-3d | %-34s | %-36s | %s" % (k, row[0], row[1], row[2]))

print("    two rounds at delta = 3.1e-5: square screens needed per k:")
for k in range(6, 12):
    res = level_result(k, 2, DELTA_FINAL)
    if res:
        print("      k = %-2d  D in %-14s screens: %s; bound %s" % (
            k, "{" + ",".join(map(str, res[0])) + "}", ", ".join(screens_for(res[0])) or "none", ceil_sig(res[1], 6)))

eta = lambda d: 2 * d / (1 - d)
for d, dl in ((DELTA_SPEC, "4e-4"), (DELTA_FINAL, "3.1e-5")):
    floor2 = f(F(1, 4), d) * eta(d)
    print("    two-round floor f(1/4)*2d/(1-d) at delta = %s: %s (%s 1e-4)"
          % (dl, ceil_sig(floor2, 5), "above" if floor2 > F(1, 10 ** 4) else "below"))


def two_round_threshold(k):
    def fn(d):
        return max(f(A, d) * f(C, d) for _, A, C in level_classes(k))
    return largest_delta(fn, F(1, 10 ** 4))


print("    largest delta for which two rounds are certifiable at level k (r=2 squarefree classes screened as needed):")
print("      " + ", ".join("k=%d: %s" % (k, floor_sig(two_round_threshold(k), 4)) for k in range(6, 13)))
lim = largest_delta(lambda d: f(F(1, 4), d) * eta(d), F(1, 10 ** 4))
print("      limit k -> infinity: %s" % floor_sig(lim, 4))

# ---------------------------------------------------------------- [6] extremal examples


def trial_factor(n):
    fac = []
    while n % 2 == 0:
        fac.append(2)
        n //= 2
    p = 3
    while p * p <= n:
        while n % p == 0:
            fac.append(p)
            n //= p
        p += 2
    if n > 1:
        fac.append(n)          # certified prime: no divisor up to its square root
    return fac


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def v2(x):
    return (x & -x).bit_length() - 1


def analyse(N):
    c = Counter(trial_factor(N))
    ps = sorted(c)
    r = len(ps)
    s = v2(N - 1)
    dd = (N - 1) >> s
    rows = []
    for p in ps:
        t = v2(p - 1)
        u = (p - 1) >> t
        rows.append((p, c[p], t, u, gcd(dd, u)))
    phi = 1
    for p, e, *_ in rows:
        phi *= p ** (e - 1) * (p - 1)
    out = dict(fac=ps, r=r, s=s, phi=phi,
               carm=(r >= 2 and all(e == 1 for _, e, *_ in rows) and all((N - 1) % (p - 1) == 0 for p in ps)),
               square=is_square(N), tri=is_square(8 * N + 1),
               s169=(N % 8 == 1 and is_square(16 * N + 9)), small=min(ps) <= 997)
    if N % 4 == 3:
        idx = 2 ** (r - 1)
        for p, e, t, u, g in rows:
            idx *= 2 ** (t - 1) * p ** (e - 1) * (u // g)
        L = phi // idx
        out.update(branch="S7", acc=F(1, idx ** 7), wide=F(L - 2, N - 3) ** 7)
    else:
        m = 4 if N % 8 == 5 else 3
        if all(t >= s for _, _, t, _, _ in rows):
            D = 1
            for p, e, t, u, g in rows:
                D *= p ** (e - 1) * 2 ** (t - s) * (u // g)
            acc = F(1, 2 ** (7 * (r - 1)) * D ** m)
        else:
            acc = F(0)
        rho = F(phi, 2) / (F(phi, 2) + N - 1 - phi)
        out.update(branch="Phi4" if m == 4 else "Phi8", acc=acc, wide=rho ** m * acc)
    return out


EXAMPLES = [  # eligible extremal inputs above 2^64 confirmed by CRT enumeration (anchor_review.md 3.4, 3.5)
    18482222789491348291, 18544244232165345091, 18615464349840115759,      # S7
    18473200051539750301, 18489870545298309541, 18545653312514070157,      # Phi4
    18572076182116041841, 20174599212058811521, 20906854617133152361,      # Phi8
    13946829751, 23224518901, 149992092361,                                # smallest eligible (no factor <= 997)
    1024651, 29341, 410041]                                                # smallest after the polygonal screens
print("\n[6] extremal examples (closed formulas of Theorems 2, 3 on certified factorisations)")
for N in EXAMPLES:
    a = analyse(N)
    elig = not (a["square"] or a["tri"] or a["s169"])
    print("    %-21d %-5s %s  Carmichael=%s s=%d screens passed=%s factor<=997=%s  acc=%s  wide deficit=%s"
          % (N, a["branch"], "*".join(map(str, a["fac"])), a["carm"], a["s"], elig, a["small"],
             "4^-7" if a["acc"] == UNI else str(a["acc"]),
             "%.2e" % float(1 - a["wide"] / a["acc"]) if a["acc"] else "-"))
    assert a["acc"] == UNI and a["carm"] and elig and a["r"] == 3
    if N > T:
        assert not a["small"] and N > T
print("    8911: 8*8911+1 = %d^2 -> triangular, removed by screen 3: %s" % (isqrt(8 * 8911 + 1), is_square(8 * 8911 + 1)))


def jacobi(a, n):
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def brute_s7(N):
    L, phi = 0, 0
    e = (N - 1) // 2
    for b in range(1, N):
        if gcd(b, N) != 1:
            continue
        phi += 1
        x = pow(b, e, N)
        if x == 1 or x == N - 1:
            L += 1
    return F(L, phi) ** 7


def brute_phi(N, k, m):
    M = (N - 1) >> k
    cls, neg = Counter(), 0
    for b in range(1, N):
        if gcd(b, N) != 1 or jacobi(b, N) != -1:
            continue
        neg += 1
        z = pow(b, M, N)
        if pow(z, 2 ** (k - 1), N) != N - 1:
            continue
        cls[min(pow(z, i, N) for i in range(1, 2 ** k, 2))] += 1
    sizes = set(cls.values())
    assert len(sizes) == 1           # all anchor classes have the same size
    return sum(F(cnt, neg) ** m for cnt in cls.values()), len(cls)


print("    brute force over every unit (independent of the closed formulas):")
v = brute_s7(1024651)
print("      1024651  S7   (L/phi)^7 = %s  %s" % (v, v == UNI))
v, n = brute_phi(29341, 2, 4)
print("      29341    Phi4 sum_O nu(O)^4 = %s over %d anchor classes  %s" % (v, n, v == UNI))
v, n = brute_phi(410041, 3, 3)
print("      410041   Phi8 sum_O nu(O)^3 = %s over %d anchor classes  %s" % (v, n, v == UNI))

print("\nall assertions passed; %.1f s" % (time.time() - T0))
