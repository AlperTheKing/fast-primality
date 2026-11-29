#!/usr/bin/env python3
"""Summary of the harness `parts` logs (parts_small.log, parts_4096.log, parts_8192.log)."""
import re, statistics as st, glob, os
HERE = os.path.dirname(os.path.abspath(__file__))
rows = {}
for path in sorted(glob.glob(os.path.join(HERE, 'parts_*.log'))):
    for line in open(path):
        if not line.startswith('parts '):
            continue
        d = {k: float(v) for k, v in re.findall(r'(\w+)=(-?[\d.]+)', line)}
        rows.setdefault(int(d['bits']), []).append(d)
m = lambda xs: st.mean(xs)
print('bits  n | MR/round us (8 rounds, 64 rounds)  set-up us (per round share)  kernel MR / mpz_powm | '
      'SQFT3 decide/sqft3_os (min..max) | qr_mpz/mpz_jacobi us  sample_z/a4-style us | trial us (MR units, % of A4) | '
      'A4 OS/seeded (min..max)  uniform residue OS/seeded us')
for bits in sorted(rows):
    r = rows[bits]
    dec = [x['sqft3_decide'] / x['sqft3_os'] for x in r]
    osd = [x['a4_os'] / x['a4_seeded'] for x in r]
    print(f"{bits:5d} {len(r):2d} | {m([x['mr8'] for x in r]):9.2f} {m([x['mr64'] for x in r]):9.2f}   "
          f"{m([x['mr_setup'] for x in r]):5.2f} ({m([x['mr_setup'] / 8 / x['mr8'] for x in r]) * 100:.3f}%)   "
          f"{m([x['mr8'] / x['powm'] for x in r]):.3f} | {m(dec):.3f} ({min(dec):.3f}..{max(dec):.3f}) | "
          f"{m([x['qr_mpz'] for x in r]):.2f}/{m([x['mpz_jacobi'] for x in r]):.2f}  "
          f"{m([x['sample_z'] for x in r]):.1f}/{m([x['a4_sample'] for x in r]):.1f} | "
          f"{m([x['trial'] for x in r]):.1f} ({m([x['trial'] / x['mr8'] for x in r]):.3f}, {m([x['trial'] / x['a4_os'] for x in r]) * 100:.2f}%) | "
          f"{m(osd):.3f} ({min(osd):.3f}..{max(osd):.3f})  {m([x['rand_os'] for x in r]):.3f}/{m([x['rand_seeded'] for x in r]):.3f}")
