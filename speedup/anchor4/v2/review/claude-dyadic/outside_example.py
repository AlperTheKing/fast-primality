#!/usr/bin/env python3
"""outside_example.py n a -- list the z outside H that pass the joint test of
"what the program computes" (first coordinate of U = z^((n+1)/2) zero and
sigma*y/h in <g>) for f = 1, with their Frobenius defect."""
import sys
from sec6_brute import jacobi, rmul, rpow, v2
n, a = int(sys.argv[1]), int(sys.argv[2])
s = v2(n - 1); u = (n - 1) >> s
g = pow(a, u, n); h = pow(a, (u - 1) // 2, n); hinv = pow(h, -1, n)
subg = set(pow(g, k, n) for k in range(1 << s))
out = []
for x in range(n):
    for y in range(n):
        if not (x or y): continue
        z = (x, y)
        U = rpow(z, (n + 1) // 2, a, n)
        if U[0]: continue
        N = (x * x - a * y * y) % n
        W = rpow(z, (u - 1) // 2, a, n)
        sigma = (W[0] * W[0] - a * W[1] * W[1]) % n          # f = 1
        if (sigma * U[1] * hinv) % n not in subg: continue
        zn = rpow(z, n, a, n)
        if zn == (x, (-y) % n): continue                      # in H (or a non-unit Frobenius point)
        out.append((z, N, jacobi(N, n), U, sigma, zn))
print("n=%d a=%d s=%d u=%d g=%d h=%d: %d elements outside H pass the joint test (f=1)" % (n, a, s, u, g, h, len(out)))
for z, N, j, U, sigma, zn in out[:8]:
    print("  z=%s  N(z)=%d  Jacobi=%d  U=z^((n+1)/2)=%s  sigma=%d  sigma*y/h=%d in <g>  z^n=%s != conj(z)=%s"
          % (z, N, j, U, sigma, sigma * U[1] * hinv % n, zn, (z[0], (-z[1]) % n)))
