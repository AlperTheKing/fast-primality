#!/usr/bin/env python3
"""
Targeted moduli for Lemma 3: the ring round accepts some z AND there are odd anchors
(optionally on both sides).  Usage:
    search_target.py OMEGA PMAX MIN_ODD_SCALAR MIN_ODD_TORUS HOWMANY HCAP [nsf]
Selection by the arithmetic criteria only; the check is enum_lemma3.analyze (CRT mode),
i.e. brute force over H, over all anchors and over all subgroups.
"""
import sys, math, itertools, time
from enum_lemma3 import analyze, factor, jacobi, legendre, is_square
from search_rich import describe, crt_c, PR


def main():
    om, pmax, ms, mt, howmany, hcap = (int(x) for x in sys.argv[1:7])
    nsf = len(sys.argv) > 7 and sys.argv[7] == "nsf"
    t0 = time.time()
    pool = []
    exps_list = [tuple([1] * om)]
    if nsf:
        exps_list = [e for e in itertools.product((1, 2, 3), repeat=om) if 1 < max(e) and sum(e) <= om + 2]
    for ps in itertools.combinations([p for p in PR if p <= pmax], om):
        for exps in exps_list:
            fac = list(zip(ps, exps))
            n = math.prod(p ** e for p, e in fac)
            if is_square(n) or max(p ** e for p, e in fac) > 1200:
                continue
            for chi in itertools.product((1, -1), repeat=om):
                if math.prod(x ** e for x, e in zip(chi, exps)) != -1:
                    continue
                d = describe(n, fac, chi)
                if d is None or not d["nonzero"] or d["H"] > hcap:
                    continue
                to_odd = [t for t in d["to"] if t[0] != 2]
                if len(d["sc"]) >= ms and len(to_odd) >= mt:
                    pool.append((d["H"], n, fac, chi, d))
    pool.sort()
    print(f"## omega={om} pmax={pmax} odd scalar>={ms} odd torus>={mt} nsf={nsf}: {len(pool)} candidates", flush=True)
    tot = dict(run=0, configs=0, viol=0, nonzero_configs=0)
    for Hsz, n, fac, chi, d in pool[:howmany]:
        c = crt_c(fac, chi)
        r = analyze(n, c, crt=True, cap=1500, hcap=hcap)
        if r.get("skipped") or not r["eligible"]:
            print("  unexpected skip", n)
            continue
        tot["run"] += 1
        tot["configs"] += r["configs"]
        tot["viol"] += len(r["viol"])
        tot["nonzero_configs"] += r["attained"]
        print(f"n={n} c={c} fac={fac} chi={list(chi)} |H|={r['H']} F={float(r['F']):.3e} scal={r['scal']} tor={r['tor']} "
              f"configs={r['configs']}/{r['total_configs']} nonzero={r['attained']} worst={float(r['worst_ratio']):.4f} "
              f"viol={len(r['viol'])} t={time.time()-t0:.0f}s", flush=True)
        for v in r["viol"][:10]:
            print("  VIOLATION", v, flush=True)
    print("TOTAL", tot, f"time {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
