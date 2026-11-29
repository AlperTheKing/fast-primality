#!/usr/bin/env python3
"""Scalar round: quantify over ALL bases a (hence over many anchor sets).

For every odd non-square composite n below the limit and every base a that
survives the fixed-base step, group by the retained anchor set and by the
tested levels (full / level one / random mixed), enumerate every b and
compare with  d^(1-w) |L_F|.
"""
import random, sys
from fractions import Fraction
import anchor4_ref as A
from check_exact import factor

lim = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
rnd = random.Random(1)
cases = viol = 0
worst = {}
for n in range(9, lim, 2):
    fac = factor(n)
    w = len(fac)
    if (w == 1 and fac[0][1] == 1) or A.is_square(n):
        continue
    Om = sum(e for _, e in fac)
    side = factor(n - 1)
    LF = None
    seen = set()
    for a in range(2, n - 1):
        try:
            st = A.scalar_anchor(n, a, side, euler=False)
        except A.Composite:
            continue
        if not st.scalar:
            continue
        sig = tuple(sorted((an.q, an.v) for an in st.scalar))
        for variant in ("full", "one", "mixed"):
            ks = []
            for an in st.scalar:
                an.k = an.v if variant == "full" else 1 if variant == "one" else rnd.randint(0, an.v)
                ks.append(an.k)
            key = (sig, tuple(ks))
            if key in seen:
                continue
            seen.add(key)
            d = 1
            for an in st.scalar:
                d *= an.q ** an.k
            if LF is None:
                LF = sum(1 for b in range(1, n) if pow(b, n - 1, n) == 1)
            acc = sum(1 for b in range(1, n) if A.scalar_round(st, b))
            cases += 1
            if acc != Fraction(LF, d ** (w - 1)):
                viol += 1
                print("VIOLATION exact", n, fac, a, sig, ks, acc, LF, d)
            if Fraction(acc, n - 1) > Fraction(1, d ** (Om - 1)):
                viol += 1
                print("VIOLATION bound", n, fac, a, sig, ks, acc, d)
            if d > 1:
                ratio = Fraction(acc * d ** (Om - 1), n - 1)
                if (w, Om) not in worst or ratio > worst[(w, Om)][0]:
                    worst[(w, Om)] = (ratio, n, fac, d, acc)
print(f"cases={cases} violations={viol}")
for key in sorted(worst):
    r, n, fac, d, acc = worst[key]
    print(f"  w={key[0]} Omega={key[1]}: max acc/(n-1) * d^(Omega-1) = {float(r):.4f} at n={n} {fac} d={d} acc={acc}")
sys.exit(1 if viol else 0)
