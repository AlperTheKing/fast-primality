#!/usr/bin/env python3
"""Ring round: exhaustive counts over the whole ring, many anchor sets.

For each modulus n and discriminant c with (c/n) = -1 the Frobenius kernel
H = {z unit : z^n = conj(z)} is enumerated once.  Then

  scalar anchors (from every base a that survives the fixed-base step):
      accepted(z) :  z in H  and  Norm(z)^((n-1)/q^k) in <g_q^(q^(v-k))>
      claim       :  #accepted <= |H| * (d / gcd(2,d))^(1-w)

  joint anchors (from fixed elements z0 of H, both sides):
      claim       :  #accepted == |H| * (d_minus * d_plus)^(1-w)
"""
import sys
from fractions import Fraction
from math import gcd, prod
import anchor4_ref as A
from check_exact import factor

viol = 0


def kernel(n, c):
    R = A.Ring(n, c)
    liars = {b for b in range(1, n) if pow(b, n - 1, n) == 1}
    H = []
    for x in range(n):
        for y in range(n):
            nz = (x * x - c * y * y) % n
            if nz not in liars:          # Norm(z)^(n-1) = 1 is necessary
                continue
            z = (x, y)
            if R.pow(z, n) == R.conj(z):
                H.append((z, nz))
    return R, H


def run(n, max_disc=2):
    global viol
    fac = factor(n)
    w = len(fac)
    Om = sum(e for _, e in fac)
    side = factor(n - 1)
    discs = [c for c in range(2, n) if gcd(c, n) == 1 and A.jacobi(c, n) == -1]
    pref = []
    if n % 4 == 3:
        pref.append(n - 1)
    for c in pref + discs:
        if len(pref) + 0 and c in pref[:-1]:
            continue
        if max_disc == 0:
            break
        max_disc -= 1
        R, H = kernel(n, c)
        units = sum(1 for x in range(n) for y in range(n) if gcd((x * x - c * y * y) % n, n) == 1)
        print(f"n={n} {fac} c={c}: |R*|={units} |H|={len(H)} F=|H|/|R*|={len(H)/units:.3e}")
        # ---- scalar anchors over all bases
        seen = {}
        for a in range(2, n - 1):
            try:
                st = A.scalar_anchor(n, a, side, euler=False)
            except A.Composite:
                continue
            if not st.scalar:
                continue
            sig = tuple(sorted((an.q, an.v) for an in st.scalar))
            for variant in ("full", "one"):
                key = (sig, variant)
                if key in seen:
                    continue
                d = 1
                for an in st.scalar:
                    an.k = an.v if variant == "full" else 1
                    d *= an.q ** an.k
                acc = sum(1 for z, nz in H if A.scalar_membership(st, pow(nz, st.m, n)))
                seen[key] = acc
                dd = d // gcd(2, d)
                bound = Fraction(len(H), dd ** (w - 1))
                full = Fraction(len(H), d ** (w - 1))
                tag = "= |H|/d^(w-1)" if acc == full else ("= |H|/(d/2)^(w-1)" if acc == bound else "strictly between" if full < acc < bound else "below both" if acc < full else "ABOVE BOUND")
                print(f"   scalar anchors {sig} {variant}: d={d} accepted={acc} {tag}")
                if acc > bound:
                    viol += 1
                    print("   VIOLATION")
        # ---- joint anchors from fixed elements of H
        minus = [(q, e) for q, e in factor(n - 1) if not (q == 2 and n % 4 == 3)]
        plus = [(q, e) for q, e in factor(n + 1) if not (q == 2 and n % 4 == 1)]
        seenj = set()
        for z0, nz0 in H:
            if len(seenj) >= 6:
                break
            if z0[1] == 0:
                continue
            try:
                st = A.joint_anchor(n, c, z0, minus, plus)
            except A.Composite:
                continue
            sig = (tuple(sorted((an.q, an.v) for an in st.scalar)), tuple(sorted((an.q, an.v) for an in st.torus)))
            if sig in seenj or not (st.scalar or st.torus):
                continue
            seenj.add(sig)
            d = 1
            for an in st.scalar + st.torus:
                an.k = an.v
                d *= an.q ** an.k
            acc = sum(1 for z, nz in H if A.joint_ring_round(st, z))
            exact = Fraction(len(H), d ** (w - 1))
            ok = acc == exact
            print(f"   joint anchors z0={z0} minus={sig[0]} plus={sig[1]}: d={d} accepted={acc} formula={exact} {'OK' if ok else 'MISMATCH'}")
            if not ok:
                viol += 1
        sys.stdout.flush()


if __name__ == "__main__":
    for n in [int(x) for x in sys.argv[1:]]:
        run(n)
    print("violations", viol)
    sys.exit(1 if viol else 0)
