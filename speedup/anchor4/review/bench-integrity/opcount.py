#!/usr/bin/env python3
"""Operation-count cross-check of the time-based ratio A4 / (one Miller-Rabin round).

For the first 20 inputs of each size:
  * A4 counters (mul, sqr, redc) come from the reviewer's own binary run with -v
    (review/bench-integrity/plans_<bits>_k128.txt);
  * one Miller-Rabin round is ESTIMATED from the bit length:
        sqr = bits,  mul = bits/(w+1) + 2^(w-1),  redc = sqr + mul,  w = window_width(bits);
    the actual counters of mr_rounds (harness `counts`) are shown next to the estimate;
  * the time-based ratio is a4_ms / mr1_ms of the same line of results/random_<bits>_k128.txt.

Count-based ratios:
  R_ops  = (mul + sqr) of A4 / (mul + sqr) of MR           (every product = one unit)
  R_w    = sum(count * unit time) of A4 / the same for MR  (unit times: harness `micro`,
           mpn_mul_n, mpn_sqr and the REDC loop at that size; file micro.log)
Reports every input whose time-based ratio differs from R_w by more than 15 %.
"""
import os, re, statistics as st, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def window_width(bits):
    return 4 if bits <= 128 else 5 if bits <= 400 else 6 if bits <= 1200 else 7 if bits <= 3500 else 8


def kv(line):
    return dict(re.findall(r'(\w+)=(\S+)', line))


micro = {}
mp = os.path.join(HERE, 'micro.log')
if os.path.exists(mp):
    for line in open(mp):
        d = kv(line)
        if 'bits' in d:
            b = int(d['bits'])
            micro.setdefault(b, []).append((float(d['mul_n']), float(d['sqr']), float(d['redc'])))
weights = {b: tuple(st.median(x[i] for x in v) for i in range(3)) for b, v in micro.items()}

actual = {}
cp = os.path.join(HERE, 'counts_k128.log')
if os.path.exists(cp):
    for line in open(cp):
        d = kv(line)
        actual[(int(d['bits']), int(d['idx']))] = d

NMAX = 20
print('bits  line  plan(ring,scalar,ns,nt,fb)  A4 mul/sqr/redc   MR est mul/sqr (actual)   time  R_ops  R_w   time/R_ops  time/R_w')
summary = []
for bits in (512, 1024, 2048, 4096, 8192):
    res = [l.split() for l in open(os.path.join(ROOT, 'results', f'random_{bits}_k128.txt')) if not l.startswith('#') and l.strip()]
    plans = [kv(l) for l in open(os.path.join(HERE, f'plans_{bits}_k128.txt'))]
    w = window_width(bits)
    mr_sqr = bits
    mr_mul = bits / (w + 1) + 2 ** (w - 1)
    mr_redc = mr_sqr + mr_mul
    tM, tS, tR = weights.get(bits, (1.0, 1.0, 1.0))
    mr_w = mr_mul * tM + mr_sqr * tS + mr_redc * tR
    d_ops, d_w = [], []
    flagged = 0
    for i in range(min(NMAX, len(res))):
        f, p = res[i], plans[i]
        a4_ms, mr1_ms = float(f[1]), float(f[2])
        t_ratio = a4_ms / mr1_ms
        mul, sqr, redc = int(p['mul']), int(p['sqr']), int(p['redc'])
        r_ops = (mul + sqr) / (mr_mul + mr_sqr)
        r_w = (mul * tM + sqr * tS + redc * tR) / mr_w
        a = actual.get((bits, i))
        act = f"({a['mr1_mul']}/{a['mr1_sqr']})" if a else ''
        dev_ops, dev_w = t_ratio / r_ops - 1, t_ratio / r_w - 1
        d_ops.append(dev_ops)
        d_w.append(dev_w)
        flag = '  <-- >15%' if abs(dev_w) > 0.15 else ''
        flagged += bool(flag)
        print(f'{bits:5d} {i + 1:4d}  ({p["ring"]},{p["scalar"]},{len(p["sa"].split(".")) if p["sa"] != "-" else 0},'
              f'{len(p["ta"].split(".")) if p["ta"] != "-" else 0},{p["fallback"]}) c={p["c"]:>3}  {mul:6d}/{sqr:6d}/{redc:6d}   '
              f'{mr_mul:6.0f}/{mr_sqr:5d} {act:>11}  {t_ratio:6.2f} {r_ops:6.2f} {r_w:6.2f}   {dev_ops * 100:+6.1f}%   {dev_w * 100:+6.1f}%{flag}')
    summary.append((bits, w, tM, tS, tR, st.mean(d_ops), min(d_ops), max(d_ops), st.mean(d_w), min(d_w), max(d_w), flagged, len(d_w)))
print()
print('bits  w  unit ns (mul_n, sqr, redc)       time/R_ops - 1: mean (min..max)      time/R_w - 1: mean (min..max)    inputs above 15% (weighted)')
for bits, w, tM, tS, tR, mo, lo_o, hi_o, mw, lo_w, hi_w, fl, n in summary:
    print(f'{bits:5d} {w}  {tM:8.1f} {tS:8.1f} {tR:8.1f}      {mo * 100:+6.1f}% ({lo_o * 100:+.1f}..{hi_o * 100:+.1f})        '
          f'{mw * 100:+6.1f}% ({lo_w * 100:+.1f}..{hi_w * 100:+.1f})      {fl}/{n}')
