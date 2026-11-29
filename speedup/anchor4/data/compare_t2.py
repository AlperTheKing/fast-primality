#!/usr/bin/env python3
"""Same inputs: A4 (in-process median from results/) against the repo's T2 and
order-torus binaries (their internal nanoseconds, median of 3 runs)."""
import subprocess, statistics as st, sys
T2 = "../odd-order/guarded/target/t2"
OT = "../odd-order/target/order-matched"
for bits in sys.argv[1:]:
    rows = [l.split() for l in open(f"results/random_{bits}_k128.txt") if not l.startswith('#') and l.strip()]
    nums = [l.strip() for l in open(f"data/random_{bits}.txt") if l.strip()]
    a4 = []; t2 = []; ot = []; mr = []
    for n, f in zip(nums, rows):
        if f[-1] != 'probable-prime':
            continue
        a4.append(float(f[1])); mr.append(float(f[2]))
        v = []
        for _ in range(3):
            out = subprocess.run([T2, "128", n], capture_output=True, text=True).stdout.split()
            v.append(int(out[-1]) / 1e6)
        t2.append(st.median(v))
        v = []
        for _ in range(3):
            out = subprocess.run([OT, "torus", "128", n], capture_output=True, text=True).stdout.split()
            v.append(int(out[-1]) / 1e6)
        ot.append(st.median(v))
    n = len(a4)
    u = lambda xs: [x / m for x, m in zip(xs, mr)]
    print(f"bits {bits} n={n}: mean MR-units  A4 {st.mean(u(a4)):.2f}  T2 {st.mean(u(t2)):.2f}  order-torus {st.mean(u(ot)):.2f} | "
          f"median A4 {st.median(u(a4)):.2f} T2 {st.median(u(t2)):.2f} OT {st.median(u(ot)):.2f} | "
          f"total T2/A4 {sum(t2)/sum(a4):.2f} OT/A4 {sum(ot)/sum(a4):.2f} | A4 faster than T2 on {sum(1 for x, y in zip(a4, t2) if x < y)}/{n}")
