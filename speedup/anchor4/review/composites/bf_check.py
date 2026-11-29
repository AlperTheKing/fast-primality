#!/usr/bin/env python3
"""Compare exact_model.py (CRT count) with brute_force (all n^2 ring elements) on harness lines.
usage: bf_check.py < harness lines (only n <= LIMIT are checked)"""
import subprocess, sys, os
from fractions import Fraction
import exact_model as em
HERE = os.path.dirname(os.path.abspath(__file__))
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 16000
seen = set()
bad = 0
for line in sys.stdin:
    f = line.split()
    if len(f) < 15 or f[4] != "0":
        continue
    n = int(f[0])
    E, R, r, chain, t, a, c, dm, dp, D = (int(x) for x in f[5:15])
    key = (n, c, a if chain != 1 else -t, t if dp > 1 else 0, chain, dm, dp)
    if n > LIMIT or key in seen:
        continue
    seen.add(key)
    scal, tor = em.anchors_from_plan(n, c, a, t, chain, dm, dp)
    acc, den, info = em.ring_round_exact(n, c, scal, tor)
    sacc, sden, L = em.scalar_round_exact(n, scal)
    args = [os.path.join(HERE, "brute_force"), str(n), str(c)]
    for q, k, h in scal:
        args += ["S", str(q), str(k), str(h)]
    for q, k, h in tor:
        args += ["T", str(q), str(k), str(h[0]), str(h[1])]
    out = subprocess.run(args, capture_output=True, text=True).stdout.split()
    jp, jz, jm, Htot, Hminus, bacc, bsacc = (int(x) for x in out)
    ok = (bacc == acc and jz + jm == den and Htot == info["H"] and bsacc == sacc and jp == info["Rstar"] // 2
          and jp == jm)
    bad += not ok
    print(f"n={n} c={c} chain={chain} dm={dm} dp={dp}: brute ring_acc={bacc} denom={jz+jm} |H|={Htot} scalar_acc={bsacc}"
          f" | model ring_acc={acc} denom={den} |H|={info['H']} scalar_acc={sacc}  {'OK' if ok else 'MISMATCH'}")
    sys.stdout.flush()
print("mismatches:", bad)
