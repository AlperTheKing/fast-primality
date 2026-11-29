#!/usr/bin/env python3
"""One-shot (fresh process) cost of the reviewer's own a4 binary against the warm in-process
time of the result files.  Usage: oneshot.py BITS NINPUTS LAUNCHES"""
import os, re, statistics as st, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
bits, nin, launches = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
nums = [l.strip() for l in open(os.path.join(ROOT, 'data', f'random_{bits}.txt')) if l.strip()][:nin]
rows = [l.split() for l in open(os.path.join(ROOT, 'results', f'random_{bits}_k128.txt')) if not l.startswith('#') and l.strip()][:nin]
A4 = os.path.join(HERE, 'a4')
def wall(cmd):
    t0 = time.perf_counter(); out = subprocess.run(cmd, capture_output=True, text=True).stdout; return (time.perf_counter() - t0) * 1e3, out
base = st.median(wall(['/usr/bin/true'])[0] for _ in range(launches))
triv = st.median(wall([A4, '3'])[0] for _ in range(launches))
ratios = []; cold_ms = []; warm_ms = []; walls = []
for n, f in zip(nums, rows):
    ts = []; ws = []
    for _ in range(launches):
        w, out = wall([A4, '-v', n]); ws.append(w)
        ts.append(float(re.search(r'time_ns=(\d+)', out).group(1)) / 1e6)
    c = st.median(ts); cold_ms.append(c); warm_ms.append(float(f[1])); ratios.append(c / float(f[1])); walls.append(st.median(ws))
print(f'bits={bits}: launch /usr/bin/true {base:.2f} ms, launch "a4 3" {triv:.2f} ms; over {len(nums)} inputs: '
      f'in-process time of a fresh process (median of {launches} launches) / warm bench time (results file): '
      f'mean {st.mean(ratios):.3f} min {min(ratios):.3f} max {max(ratios):.3f}; '
      f'mean cold {st.mean(cold_ms):.3f} ms, mean warm {st.mean(warm_ms):.3f} ms, mean wall per launch {st.mean(walls):.2f} ms')
