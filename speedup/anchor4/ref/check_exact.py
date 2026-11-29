#!/usr/bin/env python3
"""Exhaustive checks of the acceptance counts used by A4 on small moduli.

Every group element is enumerated.  For each modulus the script compares
  scalar round:  #accepted  ==  d^(1-w) * |L_F|            (exact)
  ring round, scalar anchors:  #accepted <= |H| * (d/gcd(2,d))^(1-w)
  ring round, joint anchors:   #accepted == |H| * (d_minus*d_plus)^(1-w)
and prints the exact numbers.  Exit status 1 on any violation.
"""
import sys
from fractions import Fraction
from math import gcd, prod

import anchor4_ref as A


def factor(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def all_primes_side(m):
    return [(q, e) for q, e in factor(m)]


bad = 0


def check(cond, msg):
    global bad
    if not cond:
        bad += 1
        print("   VIOLATION:", msg)


def scalar_case(n, verbose=True):
    """Deterministic base, every prime of n-1 selected, all levels tested."""
    fac = factor(n)
    w = len(fac)
    if w == 1 and fac[0][1] == 1:
        return None
    if A.is_square(n):
        return None
    try:
        a = A.choose_base(n, 200)
        st = A.scalar_anchor(n, a, all_primes_side(n - 1))
    except A.Composite:
        return ("rejected", 0)
    except LookupError:
        return None
    d = 1
    for an in st.scalar:
        an.k = an.v
        d *= an.q ** an.k
    LF = sum(1 for b in range(1, n) if pow(b, n - 1, n) == 1)
    acc = sum(1 for b in range(1, n) if A.scalar_round(st, b))
    exact = Fraction(LF, d ** (w - 1))
    check(acc == exact, f"n={n} scalar acc={acc} formula={exact}")
    Om = sum(e for _, e in fac)
    check(Fraction(acc, n - 1) <= Fraction(1, d ** (Om - 1)), f"n={n} scalar bound d^(1-Omega)")
    return ("ok", n, fac, a, d, LF, acc)


def scalar_partial_levels(n):
    """Same, but test only level 1 at every anchor (membership modulo a subgroup)."""
    fac = factor(n)
    w = len(fac)
    try:
        a = A.choose_base(n, 200)
        st = A.scalar_anchor(n, a, all_primes_side(n - 1))
    except (A.Composite, LookupError):
        return
    d = 1
    for an in st.scalar:
        an.k = 1
        d *= an.q
    LF = sum(1 for b in range(1, n) if pow(b, n - 1, n) == 1)
    acc = sum(1 for b in range(1, n) if A.scalar_round(st, b))
    check(acc == Fraction(LF, d ** (w - 1)), f"n={n} partial-level scalar acc={acc} LF={LF} d={d}")


def ring_case(n):
    fac = factor(n)
    w = len(fac)
    try:
        a = A.choose_base(n, 200)
        st = A.scalar_anchor(n, a, all_primes_side(n - 1))
    except (A.Composite, LookupError) as exc:
        print(f"n={n} {fac}: deterministic rejection ({exc})")
        return
    st.c = A.choose_disc(n, a)
    d = 1
    for an in st.scalar:
        an.k = an.v
        d *= an.q ** an.k
    R = A.Ring(n, st.c)
    H = acc = units = 0
    for x in range(n):
        for y in range(n):
            if x == 0 and y == 0:
                continue
            z = (x, y)
            if gcd(R.norm(z), n) != 1:
                continue
            units += 1
            if R.pow(z, n) != R.conj(z):
                continue
            H += 1
            if A.ring_round(st, z):
                acc += 1
    dd = d // gcd(2, d)
    bound = Fraction(H, dd ** (w - 1))
    full = Fraction(H, d ** (w - 1))
    print(f"n={n} {fac} a={a} c={st.c} d={d}: units={units} |H|={H} accepted={acc} "
          f"|H|/d^(w-1)={full} |H|/(d/2)^(w-1)={bound}")
    check(acc <= bound, f"n={n} ring bound")


def joint_case(n, c, z0):
    fac = factor(n)
    w = len(fac)
    minus = [(q, e) for q, e in factor(n - 1) if not (q == 2 and n % 4 == 3)]
    plus = [(q, e) for q, e in factor(n + 1) if not (q == 2 and n % 4 == 1)]
    try:
        st = A.joint_anchor(n, c, z0, minus, plus)
    except A.Composite as exc:
        return f"rejected ({exc})"
    d = 1
    for an in st.scalar + st.torus:
        an.k = an.v
        d *= an.q ** an.k
    R = A.Ring(n, c)
    H = acc = 0
    for x in range(n):
        for y in range(n):
            if x == 0 and y == 0:
                continue
            z = (x, y)
            if gcd(R.norm(z), n) != 1:
                continue
            if R.pow(z, n) != R.conj(z):
                continue
            H += 1
            if A.joint_ring_round(st, z):
                acc += 1
    exact = Fraction(H, d ** (w - 1))
    print(f"n={n} {fac} c={c} z0={z0} d-={prod(a.q**a.k for a in st.scalar)} "
          f"d+={prod(a.q**a.k for a in st.torus)}: |H|={H} accepted={acc} formula={exact}")
    check(acc == exact, f"n={n} joint ring exact")
    return "ok"


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "scalar"
    if mode == "scalar":
        lim = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
        seen = rej = 0
        best = {}
        for n in range(9, lim, 2):
            r = scalar_case(n)
            if r is None:
                continue
            if r[0] == "rejected":
                rej += 1
                continue
            seen += 1
            _, n_, fac, a, d, LF, acc = r
            if acc and d > 2:
                key = (len(fac), d)
                if key not in best or acc * best[key][0] > best[key][1] * n_:
                    best[key] = (n_, acc, fac, LF)
            scalar_partial_levels(n)
        print(f"scalar: {seen} composites reached the random rounds, {rej} rejected by the fixed base; violations={bad}")
        for key in sorted(best):
            n_, acc, fac, LF = best[key]
            print(f"   w={key[0]} d={key[1]}: worst n={n_} {fac} |L_F|={LF} accepted={acc} of {n_-1}")
    elif mode == "ring":
        for n in [int(x) for x in sys.argv[2:]]:
            ring_case(n)
        print("violations", bad)
    elif mode == "joint":
        import itertools
        for n in [int(x) for x in sys.argv[2:]]:
            done = 0
            for c in range(2, n):
                if A.jacobi(c, n) != -1 or gcd(c, n) != 1:
                    continue
                for t in range(1, 12):
                    z0 = (t, 1)
                    if A.jacobi((t * t - c) % n, n) != -1:
                        continue
                    res = joint_case(n, c, z0)
                    if res == "ok":
                        done += 1
                    break
                if done >= 3:
                    break
            if not done:
                print(f"n={n}: no fixed element passed (all rejected)")
        print("violations", bad)
    sys.exit(1 if bad else 0)
