#!/usr/bin/env python3
"""rough_carmichael.py [B] - an explicit three-prime Carmichael number
N = (1 + aM)(1 + bM)(1 + cM), all factors = 3 (mod 4), such that no odd prime
below B divides any (p_i - 1)/2.

Why: for such N every unit a satisfies a^((N-1)/q^w) = 1 (mod N) for every odd
prime q < B and every q^w | N-1, and a^((N-1)/(2 q^w)) = a^((N-1)/2).  So powers
with exponents (N-1)/(2^i q^w), q < B, show nothing that a prime modulus could
not show, and the strong-liar density is exactly 1/4.

Construction.  For pairwise coprime odd a, b, c the three Korselt conditions
for N = (1+aM)(1+bM)(1+cM) read
    bc M = -(b + c) (mod a),  ac M = -(a + c) (mod b),  ab M = -(a + b) (mod c),
one residue class M0 modulo abc.  We take a, b, c primes > B, M = 2 (mod 4)
and M/2 free of odd primes < B, and search M = M0 (mod abc) for three primes.
"""
import sys
from fractions import Fraction
from math import gcd, prod

from families import is_prime
from phi_exact import closed_form, struct_stats

B = int(sys.argv[1]) if len(sys.argv) > 1 else 100
small = [q for q in range(3, B, 2) if all(q % r for r in range(3, int(q ** 0.5) + 1, 2))]


def crt(res, mods):
    x, m = 0, 1
    for r, n in zip(res, mods):
        x += m * ((r - x) * pow(m, -1, n) % n)
        m *= n
    return x % m, m


def search(a, b, c, limit=400000):
    M0, mod = crt([(-(b + c) * pow(b * c, -1, a)) % a, (-(a + c) * pow(a * c, -1, b)) % b,
                   (-(a + b) * pow(a * b, -1, c)) % c, 2], [a, b, c, 4])
    M = M0
    for _ in range(limit):
        if M > 0 and all((M // 2) % q for q in small):
            ps = (1 + a * M, 1 + b * M, 1 + c * M)
            if all(is_prime(p) for p in ps):
                return M, ps
        M += mod
    return None


primes_above = [q for q in range(B + 1, B + 60, 2) if all(q % r for r in range(3, int(q ** 0.5) + 1, 2))]
found = None
for i in range(len(primes_above)):
    for j in range(i + 1, len(primes_above)):
        for k in range(j + 1, len(primes_above)):
            a, b, c = primes_above[i], primes_above[j], primes_above[k]
            found = search(a, b, c)
            if found:
                break
        if found:
            break
    if found:
        break
if not found:
    sys.exit("nothing found")
M, ps = found
N = prod(ps)
fac = [(p, 1) for p in ps]
st, cf = struct_stats(fac, kmax=2), closed_form(fac)
assert all((N - 1) % (p - 1) == 0 for p in ps) and all(p % 4 == 3 for p in ps) and N % 4 == 3
assert st["L"] == cf["L"] and Fraction(st["L"], st["phi"]) == Fraction(1, 4)
us = [(p - 1) // 2 for p in ps]
assert all(u % q for u in us for q in small)
r8, r16 = int((8 * N + 1) ** 0.5), 0
from math import isqrt
assert isqrt(8 * N + 1) ** 2 != 8 * N + 1
print(f"B = {B}: (a, b, c) = ({a}, {b}, {c}), M = {M}")
print(f"N = {N}  ({N.bit_length()} bits) = {ps[0]} * {ps[1]} * {ps[2]}")
print(f"all p_i = 3 (mod 4); p_i - 1 | N - 1; no odd prime < {B} divides any (p_i - 1)/2; 8N+1 is not a square")
print(f"strong liars: L / phi = {st['L']} / {st['phi']} = {Fraction(st['L'], st['phi'])}")
qs = [q for q in small if (N - 1) % q == 0]
print(f"odd primes q < {B} dividing N - 1: {qs}")
import random
rng = random.Random(1)
bases = [rng.randrange(2, N - 1) for _ in range(200)]
bases = [x for x in bases if gcd(x, N) == 1]
for q in qs:
    w = 0
    while (N - 1) % q ** (w + 1) == 0:
        w += 1
    ok1 = all(pow(x, (N - 1) // q ** w, N) == 1 for x in bases)
    ok2 = all(pow(x, (N - 1) // (2 * q ** w), N) == pow(x, (N - 1) // 2, N) for x in bases)
    print(f"  q = {q}, q^{w} || N-1: a^((N-1)/q^{w}) = 1 for {len(bases)} random units: {ok1}; "
          f"a^((N-1)/(2 q^{w})) = a^((N-1)/2): {ok2}")
