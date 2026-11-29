#!/usr/bin/env python3
"""Shared plain-integer helpers for the review scripts in this directory.

Everything is written from the formulas of PROOF.md / PROOF-v2.md; nothing is ported
from a4v2.c.  R = (Z/n)[X]/(X^2 - c), elements are pairs (x0, x1) = x0 + x1 X.
"""
from math import gcd


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd n > 0."""
    assert n > 0 and n & 1
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def is_prime(n, rounds=24, rng=None):
    """Miller-Rabin; deterministic bases below 3.3e24, random bases above."""
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    if n < 3317044064679887385961981:
        bases = small
    else:
        import random
        rng = rng or random.Random(n & 0xFFFFFFFF)
        bases = [rng.randrange(2, n - 1) for _ in range(rounds)]
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor(n):
    """trial division; list of (p, e)"""
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def vq(x, q):
    v = 0
    while x % q == 0:
        x //= q
        v += 1
    return v


# ---- the ring R(n, c)

def rmul(a, b, c, n):
    return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)


def rsqr(a, c, n):
    return ((a[0] * a[0] + c * a[1] * a[1]) % n, (2 * a[0] * a[1]) % n)


def rpow(a, e, c, n):
    assert e >= 0
    r = (1 % n, 0)
    a = (a[0] % n, a[1] % n)
    while e:
        if e & 1:
            r = rmul(r, a, c, n)
        e >>= 1
        if e:
            a = rsqr(a, c, n)
    return r


def rconj(a, n):
    return (a[0], (-a[1]) % n)


def rnorm(a, c, n):
    return (a[0] * a[0] - c * a[1] * a[1]) % n


def rinv(a, c, n):
    """inverse of a unit of R; ValueError if the norm is not a unit"""
    N = rnorm(a, c, n)
    Ni = pow(N, -1, n)
    return (a[0] * Ni % n, (-a[1]) * Ni % n)


def crt_pair(r1, m1, r2, m2):
    """x = r1 mod m1, x = r2 mod m2, coprime moduli"""
    return (r1 + m1 * ((r2 - r1) * pow(m1, -1, m2) % m2)) % (m1 * m2)
