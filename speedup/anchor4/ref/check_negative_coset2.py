#!/usr/bin/env python3
"""Ring round as implemented: z uniform among units with Jacobi(Norm(z)/n) = -1.

Acceptance: z^n = conj(z); odd-prime projections in the anchored groups; the 2-part
projection on the side divisible by four is an ODD power of its anchor (on the other
side: Norm(z)^((n-1)/2) = -1).
Claim:  Pr[accept]  =  #accepted / #negative-coset units  <=  (|H|/|R^*|) * D^(1-w),
D = odd parts of both tested orders times the full 2-part of the side divisible by 4.
"""
import sys
from fractions import Fraction
from math import gcd
import anchor4_ref as A
from check_exact import factor
from check_ring_all import kernel

viol = 0
tight = 0
cases = 0


def primitive_member(n, t, h, order):
    """t = h^j with j odd (order is a power of two)."""
    x = h
    hh = h * h % n
    for _ in range(order // 2):
        if x == t:
            return True
        x = x * hh % n
    return False


def ring_primitive_member(R, t, h, order):
    x = h
    hh = R.mul(h, h)
    for _ in range(order // 2):
        if x == t:
            return True
        x = R.mul(x, hh)
    return False


def accept(st, R, z, nz):
    n = st.n
    Y = pow(nz, st.m, n)
    if pow(Y, st.F, n) != 1:
        return False
    for an in st.scalar:
        t = pow(Y, st.F // an.q ** an.k, n)
        h = pow(an.g, an.q ** (an.v - an.k), n)
        if an.q == 2:
            if not primitive_member(n, t, h, 2 ** an.k):
                return False
        elif not A.in_cyclic(n, t, h, an.q ** an.k):
            return False
    if st.torus:
        zc = R.conj(z)
        u = R.mul(R.mul(zc, zc), (pow(nz, -1, n), 0))
        wt = R.pow(u, (n + 1) // st.Fp)
        for an in st.torus:
            t = R.pow(wt, st.Fp // an.q ** an.k)
            h = R.pow(an.g, an.q ** (an.v - an.k))
            if an.q == 2:
                if not ring_primitive_member(R, t, h, 2 ** an.k):
                    return False
            elif not A.ring_in_cyclic(R, t, h, an.q ** an.k):
                return False
    return True


for n in [int(x) for x in sys.argv[1:]]:
    fac = factor(n)
    w = len(fac)
    minus = factor(n - 1)
    plus = [(q, e) for q, e in factor(n + 1) if not (q == 2 and n % 4 == 1)]
    discs = [c for c in range(2, n) if gcd(c, n) == 1 and A.jacobi(c, n) == -1][:2]
    if n % 4 == 3:
        discs = [n - 1] + discs[:1]
    for c in discs:
        R, H = kernel(n, c)
        units = neg = 0
        for x in range(n):
            for y in range(n):
                nz = (x * x - c * y * y) % n
                if gcd(nz, n) == 1:
                    units += 1
                    if A.jacobi(nz, n) == -1:
                        neg += 1
        Hneg = [(z, nz) for z, nz in H if A.jacobi(nz, n) == -1]
        print(f"n={n} {fac} c={c}: |R*|={units} negative={neg} |H|={len(H)} |H neg|={len(Hneg)}")
        # scalar anchor sets: Jacobi-negative bases (2-part full), plus the empty set
        scalar_sets = {}
        for a in range(2, n - 1):
            if A.jacobi(a, n) != -1:
                continue
            try:
                st = A.scalar_anchor(n, a, minus, euler=True)
            except A.Composite:
                continue
            sig = tuple(sorted((x.q, x.v) for x in st.scalar))
            scalar_sets.setdefault(sig, st.scalar)
        torus_sets = {(): []}
        if plus:
            for x in range(n):
                for y in range(n):
                    if (x * x - c * y * y) % n != 1:
                        continue
                    u0 = (x, y)
                    try:
                        an = A.torus_anchor(n, c, u0, plus, euler=(n % 4 == 3))
                    except A.Composite:
                        continue
                    sig = tuple(sorted((a.q, a.v) for a in an))
                    if an:
                        torus_sets.setdefault(sig, an)
        for ssig, sanc in scalar_sets.items():
            for tsig, tanc in torus_sets.items():
                for level in ("full", "one"):
                    st = A.State(n=n, c=c)
                    st.F = A.prod(q ** v for q, v in minus)
                    st.m = (n - 1) // st.F
                    st.Fp = A.prod(q ** v for q, v in plus) if plus else 1
                    st.scalar, st.torus = sanc, tanc
                    for an in sanc + tanc:
                        an.k = an.v if level == "full" else 1
                    D = 1
                    for an in sanc:
                        if an.q != 2 or n % 4 == 1 or not tanc:
                            D *= an.q ** an.k
                    for an in tanc:
                        if an.q != 2 or n % 4 == 3:
                            D *= an.q ** an.k
                    acc = sum(1 for z, nz in Hneg if accept(st, R, z, nz))
                    cases += 1
                    # Pr = acc/neg <= (|H|/units) / D^(w-1)
                    lhs = Fraction(acc, neg)
                    rhs = Fraction(len(H), units) / D ** (w - 1)
                    tag = "tight" if lhs == rhs else "ok" if lhs < rhs else "VIOLATION"
                    if lhs > rhs:
                        viol += 1
                    if lhs == rhs:
                        tight += 1
                    print(f"   scalar {ssig} torus {tsig} {level}: D={D} accepted={acc} Pr={float(lhs):.3e} bound={float(rhs):.3e} [{tag}]")
        sys.stdout.flush()
print(f"cases {cases} tight {tight} violations {viol}")
sys.exit(1 if viol else 0)
