#!/usr/bin/env python3
"""simulate.py - Monte Carlo run of the procedures exactly as worded in SPEC 2.4,
with wide bases (uniform on [2, N-2]), on small composites where the acceptance
probability is large enough to be seen.  An end-to-end check that the tallies
S_m / M^m of brute.c really are the acceptance probabilities of the procedures
(the simulation shares no code with the counting programs).  With wide bases a
drawn base may share a factor with N, which ends the run with "composite"; for
the tiny moduli used here this is not negligible and is included exactly.
"""
import random
from fractions import Fraction
from math import gcd, sqrt


def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def retained(N, rng):
    """draw until the Jacobi symbol is -1; None if a base shares a factor with N"""
    while True:
        a = rng.randrange(2, N - 1)
        j = jacobi(a, N)
        if j == 0:
            return None
        if j == -1:
            return a


def phi4(N, rng, rounds=4):
    z1 = None
    for i in range(rounds):
        a = retained(N, rng)
        if a is None:
            return False
        z = pow(a, (N - 1) // 4, N)
        if i == 0:
            if z * z % N != N - 1:
                return False
            z1 = z
        elif z != z1 and z != N - z1:
            return False
    return True


def phi8(N, rng, rounds=3):
    ok = None
    for i in range(rounds):
        a = retained(N, rng)
        if a is None:
            return False
        z = pow(a, (N - 1) // 8, N)
        if i == 0:
            if pow(z, 4, N) != N - 1:
                return False
            z3 = pow(z, 3, N)
            ok = {z, N - z, z3, N - z3}
        elif z not in ok:
            return False
    return True


def strong(N, rng, rounds):
    s = ((N - 1) & -(N - 1)).bit_length() - 1
    d = (N - 1) >> s
    for _ in range(rounds):
        a = rng.randrange(2, N - 1)
        x = pow(a, d, N)
        if x in (1, N - 1):
            continue
        for _ in range(s - 1):
            x = x * x % N
            if x == N - 1:
                break
        else:
            return False
    return True


def rho(N, rounds):
    """probability that `rounds` retained bases are obtained before a base sharing a factor
    with N is drawn: (M / (M + Z))^rounds, M = phi/2 units with J = -1, Z = N - 1 - phi non-units"""
    phi = sum(1 for a in range(1, N) if gcd(a, N) == 1)
    return Fraction(phi // 2, phi // 2 + N - 1 - phi) ** rounds


def report(name, N, hits, trials, p):
    sd = sqrt(trials * float(p) * (1 - float(p)))
    z = (hits - trials * float(p)) / sd
    print(f"{name:28s} N = {N:7d}: accepted {hits:6d} of {trials}; exact probability {float(p):.6e} "
          f"-> expected {trials * float(p):9.1f}, z = {z:+.2f}")
    assert abs(z) < 4.5


rng = random.Random(27112026)
T = 400000
# Phi4, Phi8: acceptance = rho^m * (uniform-on-{J = -1} value of Theorem 3.1 = brute.c tallies);
# the factor rho^m accounts for runs that end because a drawn base shares a factor with N.
for N, p in ((2701, Fraction(1, 2 ** 11)), (85, Fraction(1, 2 ** 15)), (325, Fraction(1, 80000))):
    report("Phi4 (4 rounds)", N, sum(phi4(N, rng) for _ in range(T)), T, rho(N, 4) * p)
report("Phi4 with 2 rounds", 29341, sum(phi4(29341, rng, 2) for _ in range(T)), T,
       rho(29341, 2) * Fraction(1, 64))
for N, p in ((18721, Fraction(1, 2 ** 10)), (31417, Fraction(1, 2 ** 13)), (1649, Fraction(1, 27648))):
    report("Phi8 (3 rounds)", N, sum(phi8(N, rng) for _ in range(T)), T, rho(N, 3) * p)
report("Phi8 with 2 rounds", 410041, sum(phi8(410041, rng, 2) for _ in range(T)), T,
       rho(410041, 2) * Fraction(1, 256))
# strong test with bases uniform on [2, N-2]: probability ((L - 2)/(N - 3))^rounds
for N, L, rounds in ((8911, 1782, 3), (1024651, 240570, 3), (451, 50, 2)):
    report(f"strong test, {rounds} rounds", N, sum(strong(N, rng, rounds) for _ in range(T)), T,
           Fraction(L - 2, N - 3) ** rounds)
