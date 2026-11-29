#!/usr/bin/env python3
"""Check of the protocol of data/compare_t2.py (README: "T2 takes 3.6, 1.6, 1.07 and 1.07
times as long as A4").

compare_t2.py takes A4's warm in-process median from results/ and T2's internal timer from
a FRESH PROCESS PER INPUT.  This script measures both programs under both protocols, in
the same session, with the reviewer's own builds (t2_own = the T2 sources and objects of
speedup/odd-order/guarded linked into this directory; a4 = a4.c):

  one-shot   one process per input, internal timer of that single decision, median of 3 launches
  warm       one process for the whole list fed 4 times on stdin; per input the median of
             passes 2..4 (pass 1 carries the one-time costs)

Usage: t2_compare.py BITS NINPUTS
"""
import os, re, statistics as st, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
bits, nin = int(sys.argv[1]), int(sys.argv[2])
nums = [l.strip() for l in open(os.path.join(ROOT, 'data', f'random_{bits}.txt')) if l.strip()][:nin]
rows = [l.split() for l in open(os.path.join(ROOT, 'results', f'random_{bits}_k128.txt'))
        if not l.startswith('#') and l.strip()][:nin]
A4, T2 = os.path.join(HERE, 'a4'), os.path.join(HERE, 't2_own')


def t2_ns(out_line):
    return int(out_line.split()[-1]) / 1e6


def a4_ns(out_line):
    return float(re.search(r'time_ns=(\d+)', out_line).group(1)) / 1e6


def oneshot(cmd, parse):
    return st.median(parse(subprocess.run(cmd, capture_output=True, text=True).stdout.strip()) for _ in range(3))


def warm(cmd, parse):
    text = ('\n'.join(nums) + '\n') * 4
    out = subprocess.run(cmd, input=text, capture_output=True, text=True).stdout.strip().split('\n')
    assert len(out) == 4 * len(nums)
    first = [parse(out[i]) for i in range(len(nums))]
    later = [st.median(parse(out[p * len(nums) + i]) for p in (1, 2, 3)) for i in range(len(nums))]
    return first, later


# interleave the two programs so that drifts of the machine load hit both
t2_first, t2_warm = warm([T2, '128'], t2_ns)
a4_first, a4_warm = warm([A4, '-v'], a4_ns)
t2_cold = [oneshot([T2, '128', n], t2_ns) for n in nums]
a4_cold = [oneshot([A4, '-v', n], a4_ns) for n in nums]
t2_first2, t2_warm2 = warm([T2, '128'], t2_ns)
a4_first2, a4_warm2 = warm([A4, '-v'], a4_ns)
t2_warm = [min(x, y) for x, y in zip(t2_warm, t2_warm2)]
a4_warm = [min(x, y) for x, y in zip(a4_warm, a4_warm2)]
a4_file = [float(f[1]) for f in rows]
S = sum
print(f'bits={bits} inputs={len(nums)}  totals in ms:')
print(f'   A4  results file (warm bench)      {S(a4_file):10.3f}')
print(f'   A4  warm, own build, this session  {S(a4_warm):10.3f}')
print(f'   A4  one-shot per process           {S(a4_cold):10.3f}')
print(f'   T2  warm, this session             {S(t2_warm):10.3f}')
print(f'   T2  one-shot per process           {S(t2_cold):10.3f}   (first input of a warm-run process: {t2_first[0]:.3f} vs later median {t2_warm[0]:.3f})')
print(f'   ratio as in compare_t2.py  (T2 one-shot / A4 results file): {S(t2_cold) / S(a4_file):.2f}')
print(f'   like for like, warm        (T2 warm / A4 warm):             {S(t2_warm) / S(a4_warm):.2f}')
print(f'   like for like, one-shot    (T2 one-shot / A4 one-shot):     {S(t2_cold) / S(a4_cold):.2f}')
print(f'   T2 one-shot / T2 warm: {S(t2_cold) / S(t2_warm):.2f}    A4 one-shot / A4 warm: {S(a4_cold) / S(a4_warm):.2f}    '
      f'mean one-time cost per process: T2 {(S(t2_cold) - S(t2_warm)) / len(nums) * 1e3:.0f} us, A4 {(S(a4_cold) - S(a4_warm)) / len(nums) * 1e3:.0f} us')
print(f'   A4 faster than T2 on: compare_t2 protocol {sum(1 for x, y in zip(a4_file, t2_cold) if x < y)}/{len(nums)}, '
      f'warm like-for-like {sum(1 for x, y in zip(a4_warm, t2_warm) if x < y)}/{len(nums)}')
