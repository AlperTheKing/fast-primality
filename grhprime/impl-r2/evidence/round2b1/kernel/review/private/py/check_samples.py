#!/usr/bin/env python3
"""Independent Python checks of sampled kernel outputs.

usage: check_samples.py pow FILE     lines "N b e result": result == pow(b, e, N), 0 <= result < N
       check_samples.py mul1 FILE    lines "NC M x b res": (x*b - res) % M == 0 and res < B^k
                                     lines "C  M x b res": same and res < M (canonical routine)
"""
import sys

kind, path = sys.argv[1], sys.argv[2]
fails = 0
n = 0
maxk = 0
ebits = 0
for line in open(path):
    p = line.split()
    if not p:
        continue
    n += 1
    if kind == "pow":
        N, b, e, r = (int(x, 16) for x in p)
        k = (N.bit_length() + 63) // 64
        maxk = max(maxk, k)
        ebits += e.bit_length()
        ok = 0 <= r < N and r == pow(b, e, N)
    else:
        tag = p[0]
        M, x, b, r = (int(v, 16) for v in p[1:])
        k = (M.bit_length() + 63) // 64
        maxk = max(maxk, k)
        ok = (x * b - r) % M == 0 and 0 <= r < (1 << (64 * k))
        if tag == "C":
            ok = ok and r < M and x < M
    if not ok:
        fails += 1
        if fails <= 10:
            print("FAIL", line.strip()[:300])
print(kind, "lines", n, "max_limbs", maxk, "exponent_bits_total", ebits, "FAILURES", fails)
sys.exit(1 if fails else 0)
