#!/usr/bin/env python3
"""Find program plans whose TORUS anchor of partial order leaves room for an extra power
(b' - j >= 1), so that the loop of lifted_torus runs with height > 0 on accepted elements.
Candidates: n < NMAX with c fixed by the residue of n (n = 3 mod 4: c = -1; n = 5 mod 8: c = 2),
2^s | p_i - 1, the torus Euler condition at 2 when n = 3 mod 4, and an odd q with q^2 | n+1 and
q^2 | p_i - chi_i for every i.  Each candidate is probed with -J -t T, T = 1..TMAX, all bases.
usage: find_torus_height.py NMAX TMAX      prints 'n:t:a' for every plan with '~' in ta and b'-j >= 1"""
import os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from math import isqrt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prog_ring_conformance import factor, vq, legendre, parse, anchors_of, BIN, BASE

def probe(task):
    n, t = task
    out = subprocess.run([BIN] + BASE + ["-J", "-t", str(t), "--probe", "--all-bases", "count", str(n)], capture_output=True, text=True)
    return n, t, [parse(l) for l in out.stdout.splitlines() if " verdict=" not in l]

def main():
    nmax, tmax = int(sys.argv[1]), int(sys.argv[2])
    cands = {}
    for n in range(9, nmax, 2):
        fac = factor(n)
        if (len(fac) == 1 and fac[0][1] == 1) or isqrt(n) ** 2 == n or n % 8 == 1:
            continue
        c = -1 if n % 4 == 3 else 2
        chi = [legendre(c, p) for p, _ in fac]
        s = vq(n - 1, 2)
        if any((p - 1) % 2 ** s for p, _ in fac):
            continue
        if n % 4 == 3 and any((p - x) % 2 ** vq(n + 1, 2) for (p, _), x in zip(fac, chi)):
            continue
        for q, v in factor(n + 1):
            if q > 2 and v >= 2 and all(vq(p - x, q) >= 2 for (p, _), x in zip(fac, chi)):
                cands[n] = (fac, chi, q, v)
    print("candidates:", sorted(cands), file=sys.stderr)
    found = {}
    with ProcessPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for n, t, recs in ex.map(probe, [(n, t) for n in sorted(cands) for t in range(1, tmax + 1)], chunksize=32):
            fac, chi, q0, v0 = cands[n]
            for rec in recs:
                for q, kap, gap in anchors_of(rec["ta"]):
                    if gap and q > 2:
                        b = min(min(vq(n + 1, q), vq(p - x, q)) for (p, _), x in zip(fac, chi))
                        if b - kap >= 1:
                            found.setdefault((n, rec["sa"], rec["ta"]), "%d:%d:%s" % (n, t, rec["a"]))
    for k in sorted(found):
        print(found[k], k[1], k[2])

if __name__ == "__main__":
    main()
