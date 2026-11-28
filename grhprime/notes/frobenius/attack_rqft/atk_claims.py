#!/usr/bin/env python3
"""Spot checks of side claims of ../rqft_spec.md (each printed with its result).

  python3 atk_claims.py
"""
import math
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A

# section 0: 5133 primes up to 50000, product of 71749 bits
P = A.primes_upto(50000)
prod = 1
for p in P:
    prod *= p
print('section 0: primes up to 50000: %d; bits of their product: %d' % (len(P), prod.bit_length()))

# section 3.2: the numbers of the table
B = 50000
k5 = 2.0 ** -13 + 2.0 ** -17 + 4.0 / B ** 2
print('section 3.2: k=5 term %.10e, 1/7710 = %.10e, margin %.3e, relative %.3e' % (k5, 1 / 7710, 1 / 7710 - k5, (1 / 7710 - k5) * 7710))
Bmin = math.sqrt(4.0 / (1 / 7710 - 2.0 ** -13 - 2.0 ** -17))
print('            smallest B with 2^-13 + 2^-17 + 4/B^2 < 1/7710: %.1f' % Bmin)
print('            k=3 term %.3e; k=7 term %.3e; (3/4)^B = 10^%.1f' % (
    4.0 / B ** 2 + 3.0 * (B ** 2 + 1) / (2.0 * (B ** 4 - 3 * B ** 2)), 2.0 ** -19 + 2.0 ** -25 + 4.0 / B ** 2, B * math.log10(0.75)))

# section 3.5
print('section 3.5: 1/(4*7710) = %.5e, 7710^-2 = %.4e' % (1 / 30840, 7710.0 ** -2))

# section 5.9: two-symbol pair search equals P2, P3 (all pairs, odd n <= 151)
bad = tot = 0
for n in range(3, 152, 2):
    for b in range(1, n):
        for c in range(1, n):
            ref = A.pair_stage(n, b, c)
            D = b * b + 4 * c
            s1, s2 = A.jacobi(D, n), A.jacobi(-c * b * b, n)
            if s1 != 0 and s2 != 0:
                alt = None if (s1 == -1 and s2 == 1) else 'symbols'
            else:
                alt = A.pair_stage(n, b, c)        # a zero symbol: fall back to the gcds
            tot += 1
            bad += (alt != ref)
print('section 5.9: two-symbol search vs P2/P3 on %d pairs (odd n <= 151): %d differences' % (tot, bad))

# section 3.4 item 6: w^(n-1) = -1 mod n has no solution for odd n
cnt = 0
for n in range(3, 3001, 2):
    for w in range(1, n):
        if pow(w, n - 1, n) == n - 1:
            cnt += 1
print('section 3.4 item 6: solutions of w^(n-1) = -1 mod n, odd n < 3001: %d' % cnt)

# section 4.5 / 4.6 item 1: exponent identities (corrected form for n = 3 mod 4)
badid = 0
misprint_holds = 0
for n in range(3, 20001, 2):
    N2 = n * n - 1
    r = A.v2(N2)
    s = N2 >> r
    base = n - 1 if n % 4 == 1 else n + 1
    rp = A.v2(base)
    sp = base >> rp
    t = (sp - 1) // 2
    if r != rp + 1:
        badid += 1
    for e in range(0, rp):
        if n % 4 == 1:
            ok = (s == n * t + t + (n - 1) // 2 + 1) and ((2 ** (e + 1)) * s == n * 2 ** e * sp + 2 ** e * sp)
        else:
            ok = (s == n * t - t + (n + 1) // 2 - 1) and ((2 ** (e + 1)) * s == n * 2 ** e * sp - 2 ** e * sp)
            misprint_holds += ((2 ** e) * s == n * 2 ** e * sp - 2 ** e * sp)
        badid += (not ok)
print('section 4.6 item 1: corrected identities fail for %d (n, e), odd n < 20001; the printed form '
      '"2^e s = n 2^e s\' - 2^e s\'" holds for %d (n, e)' % (badid, misprint_holds))
