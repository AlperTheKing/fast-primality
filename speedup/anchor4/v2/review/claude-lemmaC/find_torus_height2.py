#!/usr/bin/env python3
"""Probe given moduli with -J -t T (T in [TLO, THI]) and every base; print 'n:t:a sa ta' for the
first plan of each (n, sa, ta) that has a torus anchor of partial order q^j with j below the
local Sylow exponent (room for an extra power).   usage: find_torus_height2.py TLO THI n [n ...]"""
import os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prog_ring_conformance import factor, vq, legendre, parse, anchors_of, BIN, BASE

def probe(task):
    n, t = task
    out = subprocess.run([BIN] + BASE + ["-J", "-t", str(t), "--probe", "--all-bases", "count", str(n)], capture_output=True, text=True)
    return n, t, [parse(l) for l in out.stdout.splitlines() if " verdict=" not in l]

def main():
    tlo, thi = int(sys.argv[1]), int(sys.argv[2])
    ns = [int(x) for x in sys.argv[3:]]
    found = {}
    with ProcessPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for n, t, recs in ex.map(probe, [(n, t) for n in ns for t in range(tlo, thi + 1)], chunksize=32):
            fac = factor(n)
            for rec in recs:
                chi = [legendre(int(rec["c"]), p) for p, _ in fac]
                for q, kap, gap in anchors_of(rec["ta"]):
                    if gap and q > 2:
                        b = min(min(vq(n + 1, q), vq(p - x, q)) for (p, _), x in zip(fac, chi))
                        if b - kap >= 1:
                            found.setdefault((n, rec["sa"], rec["ta"]), "%d:%d:%s" % (n, t, rec["a"]))
    for k in sorted(found):
        print(found[k], k[1], k[2])

if __name__ == "__main__":
    main()
