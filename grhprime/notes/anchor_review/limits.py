#!/usr/bin/env python3
"""limits.py -- referee's computations for the "limits" statements of the audit.

  limits.py s7 FILE...   N = 3 (mod 4) in the exhaustive enumeration (bf.c output):
                         which composites have strong-liar density 1/4, 1/8, 1/12;
                         what the 8N+1 screen removes; m-round acceptance.
  limits.py levels       anchoring at level k (z = a^((N-1)/2^k)) for k up to 11:
                         constructed composites, exact acceptance from the CRT
                         calculator (T2) against 2^((1-r)(1+k(m-1)))/D^m.
  limits.py table        least number of rounds per level for the target 1e-4,
                         uniform bases and delta = 4e-4, recomputed from the classes.
  limits.py expo         the exponent statement of limit.md, by brute force over
                         small primes p = 1 (mod 4).
"""
import sys
from collections import defaultdict
from fractions import Fraction
from math import gcd

import calc


# ----------------------------------------------------------------------------
def cmd_s7(files):
    lines = []
    for f in files:
        with open(f) as fh:
            lines += fh.read().splitlines()
    recs = [calc.parse_line(ln) for ln in lines]
    recs = [r for r in recs if r["N"] % 4 == 3]
    recs.sort(key=lambda r: r["N"])
    print("N = 3 (mod 4): %d lines, N from %d to %d" % (len(recs), recs[0]["N"], recs[-1]["N"]))
    kinds = defaultdict(lambda: defaultdict(list))
    notH = 0
    for r in recs:
        N = r["N"]
        fac = calc.factor(N)
        if len(fac) == 1 and fac.get(N, 0) == 1:
            continue                                  # prime
        dens = Fraction(r["L"], r["phi"])
        # liars = {a : a^((N-1)/2) = +-1} because s = 1; check L * index = phi with the index formula
        st = calc.structure(N, fac)
        if r["L"] * st["idxH"] != r["phi"]:
            notH += 1
        if dens < Fraction(1, 12):
            continue
        ps = sorted(fac)
        if len(ps) == 2 and all(e == 1 for e in fac.values()):
            p, q = ps
            g = gcd(p - 1, q - 1)
            a, c = sorted(((p - 1) // g, (q - 1) // g))
            kind = "pq with (q-1)/(p-1) = %d/%d" % (c, a)
        elif len(ps) == 3 and all(e == 1 for e in fac.values()):
            carm = all((N - 1) % (p - 1) == 0 for p in ps)
            kind = "three primes, Carmichael" if carm else "three primes, not Carmichael"
        else:
            kind = "other: " + "*".join("%d^%d" % (p, e) for p, e in sorted(fac.items()))
        tri = calc.is_square(8 * N + 1)
        kinds[dens][(kind, "8N+1 square" if tri else "8N+1 not a square")].append(N)
    print("enumerated liar count L differs from phi/[G:H] (index formula): %d composites" % notH)
    for dens in sorted(kinds, reverse=True):
        print("density %s:" % dens)
        for key in sorted(kinds[dens]):
            ns = kinds[dens][key]
            print("    %-36s %-20s %5d composites, first %s" % (key[0], key[1], len(ns), ns[:4]))
    print("m rounds on a composite of density 1/4 accept with probability 4^-m:")
    for m in range(1, 9):
        v = Fraction(1, 4 ** m)
        print("    m=%d  %.4e  %s" % (m, float(v), "<= 1e-4" if v <= Fraction(1, 10000) else "> 1e-4"))


# ----------------------------------------------------------------------------
def find_semiprime(k, a, c, extra=0):
    """primes p = 1 + a w, q = 1 + c w with v2(p-1) = k < v2(q-1) (a odd, c even)"""
    g = 1
    while True:
        w = (1 << k) * g
        p, q = 1 + a * w, 1 + c * w
        if calc.is_prime(p) and calc.is_prime(q):
            if extra == 0:
                return p, q
            extra -= 1
        g += 2


def cmd_levels():
    print("level-k anchoring on constructed composites: exact acceptance from the CRT calculator (T2)")
    print("squarefree semiprimes with v2(p-1) = k = v2(N-1) and D = ac:")
    bad = 0
    for k in range(3, 12):
        for a, c in ((1, 2), (1, 4), (1, 6), (3, 2), (1, 8), (1, 10), (5, 2)):
            p, q = find_semiprime(k, a, c)
            if q > 60_000_000:
                continue
            N = p * q
            fac = {p: 1, q: 1}
            s = calc.v2(N - 1)
            assert s == k
            st = calc.structure(N, fac)
            assert st["D"] == a * c
            rec = calc.crt_record(N, fac, kmax=k)
            row = []
            for m in (2, 3, 4):
                t2 = calc.acc_phi(rec, k, m)
                t3 = calc.formula_acc(st, k, m)
                if t2 != t3:
                    bad += 1
                row.append("m=%d: %.3e%s" % (m, float(t2), "" if t2 <= Fraction(1, 10000) else " (>1e-4)"))
            # also every lower level of the same N
            for kk in range(2, k):
                for m in (2, 3, 4):
                    if calc.acc_phi(rec, kk, m) != calc.formula_acc(st, kk, m):
                        bad += 1
            print("   k=%-2d D=%-2d N=%d=%d*%d  %s" % (k, a * c, N, p, q, "  ".join(row)))
    print("three-prime Carmichael numbers with v2(p_i - 1) = v2(N-1) = s (from the family (x+1)(3x+1)(5x+1), x = 2^s * odd, 3 | x, x = 2 mod 5):")
    for s in range(1, 10):
        x = (1 << s) * 3
        step = (1 << (s + 1)) * 3
        while True:
            if x % 5 == 2 and all(calc.is_prime(v) for v in (x + 1, 3 * x + 1, 5 * x + 1)):
                break
            x += step
        ps = (x + 1, 3 * x + 1, 5 * x + 1)
        N = ps[0] * ps[1] * ps[2]
        fac = {p: 1 for p in ps}
        assert all((N - 1) % (p - 1) == 0 for p in ps) and calc.v2(N - 1) == s
        st = calc.structure(N, fac)
        if max(ps) > 50_000_000:
            print("   s=%d x=%d N=%d: largest prime too large for the local enumeration, skipped" % (s, x, N))
            continue
        rec = calc.crt_record(N, fac, kmax=min(s, 7))
        row = []
        dens = Fraction(rec["L"], rec["phi"])
        for k in range(2, min(s, 7) + 1):
            for m in (2, 3, 4):
                t2, t3 = calc.acc_phi(rec, k, m), calc.formula_acc(st, k, m)
                if t2 != t3:
                    bad += 1
            row.append("k=%d: m=2 %.2e, m=3 %.2e" % (k, float(calc.acc_phi(rec, k, 2)), float(calc.acc_phi(rec, k, 3))))
        print("   s=%d x=%d N=%d=%d*%d*%d strong-liar density %s; %s" % (s, x, N, ps[0], ps[1], ps[2], dens, "; ".join(row)))
    print("disagreements between T2 and the formula 2^((1-r)(1+k(m-1)))/D^m: %d" % bad)


# ----------------------------------------------------------------------------
def cmd_table():
    target = Fraction(1, 10000)

    def f(x, delta):
        return x + 2 * (1 - x) * delta / (1 - delta)

    def classes(k, dmin):
        """(label, A, C) upper pairs for the classes of composites N = 1 mod 2^k that can pass round one.
        dmin = smallest even D not removed by a square screen."""
        p0 = (1 << k) + 1                       # every prime factor is at least 2^k + 1
        return [("r>=3 (D>=1)", Fraction(1, 4), Fraction(1, 4 ** k)),
                ("r=2 squarefree, D>=%d" % dmin, Fraction(1, 2 * dmin), Fraction(1, 2 ** k * dmin)),
                ("r=2 not squarefree", Fraction(1, 2 * p0), Fraction(1, 2 ** k * p0)),
                ("r=1", Fraction(1, p0 * p0), Fraction(1, p0 * p0)),
                ("r>=4", Fraction(1, 8), Fraction(1, 8 ** k))]

    print("least number m of rounds at level k for a worst-case bound <= 1e-4, and the even values of D")
    print("that must be removed by square tests (uniform bases; then delta = 4e-4 via f(A) f(C)^(m-1))")
    for delta in (Fraction(0), Fraction(4, 10000)):
        print("delta = %s" % (float(delta)))
        for k in range(2, 13):
            best = None
            for m in range(1, 8):
                for dmin in range(2, 42, 2):
                    bound = max(f(A, delta) * f(C, delta) ** (m - 1) for _, A, C in classes(k, dmin))
                    if bound <= target:
                        best = (m, dmin, bound)
                        break
                if best:
                    break
            if best is None:
                print("   k=%-2d no m <= 7 works" % k)
                continue
            m, dmin, bound = best
            scr = ",".join(str(x) for x in range(2, dmin, 2)) or "none"
            # is the same m possible with no screen at all?  and what does m-1 give at best?
            lower = max(f(A, delta) * f(C, delta) ** (m - 2) for _, A, C in classes(k, 10 ** 9)[:1]) if m >= 2 else None
            print("   k=%-2d rounds=%d  D to screen: %-10s bound %.4e   (m-1 rounds: at least %.3e from the three-prime class alone)"
                  % (k, m, scr, float(bound), float(lower)))
    d = Fraction(4, 10000)
    print("two rounds with short bases: f(1/4) * 2 delta/(1-delta) = %.4e at delta = 4e-4 (floor of the transfer bound for any k)"
          % float(f(Fraction(1, 4), d) * 2 * d / (1 - d)))
    # delta needed for two rounds
    for k in (6, 8, 12, 20, 40):
        lo, hi = Fraction(0), Fraction(1, 100)
        for _ in range(60):
            mid = (lo + hi) / 2
            if f(Fraction(1, 4), mid) * f(Fraction(1, 4 ** k), mid) <= target:
                lo = mid
            else:
                hi = mid
        print("   two rounds at level k=%d certified by the transfer bound (three-prime class) iff delta <= %.4e" % (k, float(lo)))


# ----------------------------------------------------------------------------
def cmd_expo():
    print("limit.md: for a prime p = 1 (mod 4) and an exponent t, the nonresidues a give |{a^t}| = H = h/gcd(2,h),")
    print("h = (p-1)/gcd(t,p-1); so 'at most m admissible values' forces h <= 2m, i.e. gcd(t,p-1) >= (p-1)/(2m).")
    viol_H = viol_m = checked = 0
    weak_examples = []
    for p in range(5, 600, 4):
        if not calc.trial_prime(p):
            continue
        nonres = [a for a in range(1, p) if pow(a, (p - 1) // 2, p) == p - 1]
        for t in range(1, 2 * (p - 1) + 1):
            g = gcd(t, p - 1)
            h = (p - 1) // g
            img = len(set(pow(a, t, p) for a in nonres))
            checked += 1
            if img != h // gcd(2, h):
                viol_H += 1
            for m in (1, 2, 4, 6):
                if img <= m and not (h <= 2 * m and g * 2 * m >= p - 1):
                    viol_m += 1
            # the first counting inequality of limit.md, (p-1)/2 <= m g, is necessary but not sufficient
            if len(weak_examples) < 3 and (p - 1) // 2 <= 2 * g and img > 2:
                weak_examples.append((p, t, h, img))
    print("   pairs (p, t) checked: %d (all primes p = 1 mod 4 below 600, 1 <= t <= 2(p-1))" % checked)
    print("   image size != h/gcd(2,h): %d;  image <= m but h > 2m (m in 1,2,4,6): %d" % (viol_H, viol_m))
    print("   (p-1)/2 <= 2g holds but more than two values occur, e.g. (p, t, h, values): %s" % weak_examples)
    d1 = 0.000807
    print("   constants: 2(1/5 + delta) = %.6f, (1-delta)/2 = %.7f at delta = 0.000807" % (2 * (0.2 + d1), (1 - d1) / 2))
    for delta in (0.000807, 0.0004):
        m1 = max(m for m in range(1, 200) if delta < 1 / (2 * m + 1) ** 2)
        eta = 2 * delta / (1 - delta)
        m2 = max(m for m in range(1, 5000) if m * eta < 1)
        print("   delta = %g: delta < 1/(2m+1)^2 for m <= %d;  m*eta < 1 for m <= %d (eta = %.7f)" % (delta, m1, m2, eta))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "s7":
        cmd_s7(sys.argv[2:])
    elif cmd == "levels":
        cmd_levels()
    elif cmd == "table":
        cmd_table()
    elif cmd == "expo":
        cmd_expo()
    else:
        print(__doc__)
