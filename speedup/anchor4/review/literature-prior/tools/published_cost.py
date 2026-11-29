#!/usr/bin/env python3
"""Rounds and cost, in the units each source states, to reach worst-case error 2^-128
on an arbitrary 2048-bit input with the published per-round bounds.  Pure arithmetic."""
from math import ceil, log2

K, BITS = 128, 2048

def rounds(bits_per_round, slack=0.0):
    return ceil((K + slack) / bits_per_round - 1e-12)

print("target 2^-%d, %d-bit input" % (K, BITS))

t = rounds(2.0)
print("Miller-Rabin  (1/4 per round, 1 unit)                : t=%d  cost=%d" % (t, t))

b = log2(7710)
t = rounds(b)
print("Grantham RQFT (1/7710, 3 selfridges)  log2=%.4f     : t=%d  cost=%d" % (b, t, 3 * t))

b = log2(331000)
t = rounds(b)
print("Mueller 2003  (n=3 mod 4: 1/331000, ~3 MR + ~1 start) log2=%.4f : t=%d  cost=%d+1" % (b, t, 3 * t))
b1, b2 = log2(1048350), log2(131040)
t = 1 + ceil((K - b1) / b2 - 1e-12)
print("Mueller 2001  (n=1 mod 4: first 1/1048350 at 4 MR, then 1/131040 at 3 MR): t=%d  cost=%d" % (t, 4 + 3 * (t - 1)))

b = log2(119726)
t = rounds(b)
print("Zhang OPQBT   (1/119726, 4 MR worst case) log2=%.4f : t=%d  cost=%d" % (b, t, 4 * t))

b = 4 * log2(24)
t = rounds(b, 8)
print("DF EQFTwc     (256/331776^t)  4log2(24)=%.4f        : t=%d  cost=2t+2=%d (BRICS Thm 25); "
      "2.6t+2.3=%.1f MSQ units (J. Cryptology 1.2); bound 2^%.1f" % (b, t, 2 * t + 2, 2.6 * t + 2.3, 8 - b * t))
t = rounds(b, 4)
print("Seysen SQFT3  (16/331776^t)                           : t=%d  cost=2t+1=%d (Thm 18); "
      "2.6t+1=%.1f in the MSQ model; bound 2^%.1f" % (t, 2 * t + 1, 2.6 * t + 1, 4 - b * t))
# 7 rounds of SQFT3 plus one independent Miller-Rabin round (computed here, not a published statement)
for om in (5, 6, 7):
    e = (om - 1) - 7 * (om - 1) * log2(24) - (om - 1)
    print("   mix: 7 SQFT3 + 1 MR, squarefree omega=%d, F=1: 2^%.2f" % (om, e))
print("   mix cost = 2*7+1+1 = 16")

# Couveignes-Ezome-Lercier, Section 5.2 / Section 6 cost model, d_cyc = 1
lam, bb = K, BITS
A = (2 + 2 * lam / (bb - 1)) / 0.9995
print("CEL: A=%.4f  (eq. 23);  lambda*A=%.2f" % (A, lam * A))
best = None
for d in range(3, 200):
    if d <= A:
        continue
    r = ceil(lam * A / (d - A))
    unit = bb ** 2.6
    t_mr = r
    t_zeta = 19 * bb ** 2.4 / unit
    t_sigma = d
    t_pow = 19 * d ** 1.2 * bb ** 2.4 / unit
    tot = t_mr + t_zeta + t_sigma + t_pow
    tot_nosigma = t_mr + t_zeta + t_pow
    if best is None or tot < best[0]:
        best = (tot, d, r, tot_nosigma)
print("CEL Galois test, best d_kum=%d r=%d: %.1f MR units (%.1f without the sigma term) vs lambda/2 = %d MR"
      % (best[1], best[2], best[0], best[3], lam // 2))
