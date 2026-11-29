#!/usr/bin/env python3
"""Two-sided ring round with INDEPENDENT fixed anchors: exhaustive counts.

Scalar anchors come from an arbitrary scalar base, torus anchors from an arbitrary
norm-one element.  Claim:  #accepted <= |H| * credit^(1-w), credit as in
anchor4_ref.ring_credit (odd parts of both sides, half of the 2-part of the side
divisible by four).
"""
import sys
from fractions import Fraction
from math import gcd
import anchor4_ref as A
from check_exact import factor
from check_ring_all import kernel

viol = 0
for n in [int(x) for x in sys.argv[1:]]:
    fac = factor(n)
    w = len(fac)
    minus = factor(n - 1)
    plus = factor(n + 1)
    discs = [c for c in range(2, n) if gcd(c, n) == 1 and A.jacobi(c, n) == -1][:2]
    if n % 4 == 3:
        discs = [n - 1] + discs[:1]
    for c in discs:
        R, H = kernel(n, c)
        print(f"n={n} {fac} c={c} |H|={len(H)}")
        # torus anchor sets from every norm-one element
        torus_sets = {}
        norm_one = [z for z, nz in H if nz == 1]
        allT = [(x, y) for x in range(n) for y in range(n) if (x * x - c * y * y) % n == 1]
        for u0 in allT:
            try:
                an = A.torus_anchor(n, c, u0, plus, euler=False)
            except A.Composite:
                continue
            sig = tuple(sorted((a.q, a.v) for a in an))
            if an and sig not in torus_sets:
                torus_sets[sig] = an
        scalar_sets = {(): []}
        for a in range(2, n - 1):
            try:
                st = A.scalar_anchor(n, a, minus, euler=False)
            except A.Composite:
                continue
            sig = tuple(sorted((x.q, x.v) for x in st.scalar))
            if st.scalar and sig not in scalar_sets:
                scalar_sets[sig] = st.scalar
        print(f"   scalar anchor sets: {list(scalar_sets)}  torus anchor sets: {list(torus_sets)}")
        for ssig, sanc in scalar_sets.items():
            for tsig, tanc in torus_sets.items():
                st = A.State(n=n, c=c)
                st.F = A.prod(q ** v for q, v in minus)
                st.m = (n - 1) // st.F
                st.Fp = A.prod(q ** v for q, v in plus)
                st.scalar, st.torus = sanc, tanc
                for an in sanc + tanc:
                    an.k = an.v
                credit = A.ring_credit(n, st)
                full = 1
                for an in sanc + tanc:
                    full *= an.q ** an.k
                acc = sum(1 for z, nz in H if A.two_sided_ring_round(st, z))
                bound = Fraction(len(H), credit ** (w - 1))
                best = Fraction(len(H), full ** (w - 1))
                tag = "tight" if acc == bound else "ok" if acc < bound else "VIOLATION"
                if acc > bound:
                    viol += 1
                print(f"   scalar {ssig} torus {tsig}: credit={credit} (all tested={full}) accepted={acc} bound={bound} [{tag}] |H|/full^(w-1)={best}")
        sys.stdout.flush()
print("violations", viol)
sys.exit(1 if viol else 0)
