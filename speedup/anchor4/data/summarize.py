#!/usr/bin/env python3
"""Summarize `a4 bench` output files: mean / median / percentiles in Miller-Rabin units."""
import sys, statistics as st
for path in sys.argv[1:]:
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if len(f) != 16 or f[15] != 'probable-prime':
            continue
        rows.append(dict(bits=int(f[0]), a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]),
                         sq=float(f[5]), sq_over=float(f[6]), mr_over=float(f[7]), exp=int(f[8]),
                         ring=int(f[9]), scalar=int(f[10]), nt=int(f[12])))
    if not rows:
        continue
    u = sorted(r['units'] for r in rows)
    n = len(u)
    tot_a4 = sum(r['a4'] for r in rows); tot_mr = sum(r['mrk'] for r in rows); tot_sq = sum(r['sq'] for r in rows)
    sq_units = [r['sq'] / r['mr1'] for r in rows]
    print(f"{path}: n={n} bits={rows[0]['bits']}")
    print(f"   A4 in MR rounds: mean {st.mean(u):.2f}  median {u[n//2]:.2f}  p10 {u[n//10]:.2f}  p90 {u[(9*n)//10]:.2f}  max {u[-1]:.2f}")
    print(f"   SQFT3 in MR rounds: mean {st.mean(sq_units):.2f}")
    print(f"   total time ratio  MR/A4 = {tot_mr/tot_a4:.2f}   SQFT3/A4 = {tot_sq/tot_a4:.2f}")
    print(f"   A4 slower than SQFT3 on {sum(1 for r in rows if r['sq_over'] < 1)} inputs; two-sided on {sum(1 for r in rows if r['nt'])}; "
          f"plans (ring,scalar): { {k: sum(1 for r in rows if (r['ring'], r['scalar']) == k) for k in sorted(set((r['ring'], r['scalar']) for r in rows))} }")
