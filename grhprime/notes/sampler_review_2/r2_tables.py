#!/usr/bin/env python3
"""Referee 2: scaling tables extracted from the F4 ladders of r2_attack_T*.out (least-squares fits)."""
import math, re, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
print("least-squares fits  max_chi b * sqrt(T') = s*log q + i  over primes q of the ladder (all nonprincipal chi mod q)")
print("  %5s | %21s | %21s | %25s | %25s" % ("T'", "q <= T': s, i", "q > T': s, i", "bound A(2.2)*sqrtT: s, i", "bound B1*sqrtT: s, i"))
for tb in (16, 18, 20, 22, 24):
    rows = []
    on = False
    for line in open(os.path.join(HERE, "r2_attack_T%d.out" % tb)):
        if "F4: scaling" in line:
            on = True; continue
        if on:
            w = line.split()
            if len(w) >= 11 and w[0].isdigit():
                rows.append([float(x) for x in w[:8]])
            elif "random-phase" in line:
                break
    r = np.array(rows)
    T = 2.0 ** tb; sq = math.sqrt(T); L = math.log(T)
    lo = r[r[:, 1] <= L + 1e-9]; hi = r[r[:, 1] > L + 1e-9]
    f1 = np.polyfit(lo[:, 1], lo[:, 4], 1)
    f2 = np.polyfit(hi[:, 1], hi[:, 4], 1) if len(hi) >= 3 else (float("nan"), float("nan"))
    fa = np.polyfit(r[:, 1], r[:, 6] * sq, 1); fb = np.polyfit(r[:, 1], r[:, 7] * sq, 1)
    print("  2^%-3d | %9.3f %9.3f   | %9.3f %9.3f   | %11.3f %11.3f   | %11.3f %11.3f" % (tb, f1[0], f1[1], f2[0], f2[1], fa[0], fa[1], fb[0], fb[1]))
print()
print("selected ladder rows (max and rms of b over all nonprincipal chi mod q, times sqrt(T'))")
for tb in (16, 20, 24):
    print("  T' = 2^%d" % tb)
    on = False
    for line in open(os.path.join(HERE, "r2_attack_T%d.out" % tb)):
        if "F4: scaling" in line:
            on = True; continue
        if on:
            w = line.split()
            if len(w) >= 11 and w[0].isdigit():
                q = int(w[0])
                if q in (5, 37, 257, 2053, 16633, 131221, 1051051, 4201751, 16796161):
                    T = 2.0 ** tb
                    print("     q = %9d  log q = %6.3f | max %7.3f  rms %6.3f | bound A(2.2) %7.3f  bound B1 %7.3f | max/A %.3f max/B %.3f"
                          % (q, float(w[1]), float(w[4]), float(w[5]), float(w[6]) * math.sqrt(T), float(w[7]) * math.sqrt(T), float(w[2]) / float(w[6]), float(w[2]) / float(w[7])))
            elif "random-phase" in line:
                print("    ", line.strip()); break
