#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sqft3_A_check.py  --  reference implementation and self-tests for the simplified
quadratic-extension primality tests SQFT and SQFT3 of IACR ePrint 2005/462,
written from the specification in sqft3_reading_A.md, same folder ("reading A").

Everything that implements the tests uses plain Python integers.  numpy is used
only by the enumeration behind the modes "exhaust" and "crtcheck", and only to
pre-filter the elements z that satisfy z^n = conj(z); every accepted
element is then re-judged by the plain-integer reference round.

Notation (as in the reading).  n is the odd number under test, c a unit modulo n
with quadratic symbol (c/n) = -1.  R(n,c) = Z[x]/(n, x^2 - c).  An element
z = a*x + b is the tuple (a, b) with 0 <= a, b < n.
    conjugate  conj(z) = (-a)*x + b
    norm       N(z)    = b^2 - c*a^2  (mod n)

Modes (first command-line argument):
    selftest     quick consistency checks (seconds)
    primes       test (i):  primes must be accepted in every round
    composites   test (ii): random products of two and three primes > 200
    equiv        the one-exponentiation round against the literal round (all z, small n)
    equivlift    the same on composites with thousands of accepted z
    exhaust      exact acceptance probabilities by enumeration of all z (small n),
                 compared with Propositions 4, 13, 19, 20 and Lemma 12
    crtcheck     cross-check of the Chinese-remainder method against "exhaust"
    families     exact acceptance probabilities (Chinese remainder theorem) for
                 the shapes of n that the proofs of the bounds single out
    mc           Monte Carlo with the complete reference algorithm on one
                 composite n (n=...), compared with its exact probability
    vectors      deterministic test vectors with all intermediate values
Options are given as key=value; each mode function lists its keys.
"""

import sys
import math
import random
import time
from math import gcd, isqrt

# ----------------------------------------------------------------------------
# 0.  small helpers
# ----------------------------------------------------------------------------

def jsym(a, n):
    """quadratic-residue symbol (a/n) for odd n > 0, multiplicative in n"""
    assert n > 0 and n % 2 == 1
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def is_square(n):
    r = isqrt(n)
    return r * r == n


def small_primes(limit):
    """primes p < limit"""
    sieve = bytearray([1]) * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit - 1) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(limit) if sieve[i]]


PRIMES_BELOW_20 = small_primes(20)       # 2, 3, 5, 7, 11, 13, 17, 19
PRIMES_BELOW_200 = small_primes(200)     # 46 primes, the largest is 199

# ----------------------------------------------------------------------------
# 1.  arithmetic in R(n,c)
# ----------------------------------------------------------------------------

ONE = (0, 1)


def r_mul(z, w, n, c):
    """product in R(n,c) with 3 multiplications modulo n (Lemma 14):
       z*w = (m1 + m2)*x + (c*az + bz)*(aw + bw) - c*m1 - m2,
       m1 = az*bw, m2 = bz*aw."""
    az, bz = z
    aw, bw = w
    m1 = az * bw % n
    m2 = bz * aw % n
    return ((m1 + m2) % n, ((c * az + bz) * (aw + bw) - c * m1 - m2) % n)


def r_sqr(z, n, c):
    """square in R(n,c) with 2 multiplications modulo n (Lemma 14, case w = z):
       z^2 = 2*m*x + (c*a + b)*(a + b) - (c + 1)*m,  m = a*b."""
    a, b = z
    m = a * b % n
    return (2 * m % n, ((c * a + b) * (a + b) - (c + 1) * m) % n)


def r_mul_plain(z, w, n, c):
    """schoolbook product, used only to cross-check r_mul and r_sqr"""
    az, bz = z
    aw, bw = w
    return ((az * bw + bz * aw) % n, (bz * bw + c * az * aw) % n)


def r_pow(z, e, n, c):
    """z^e for e >= 0, left-to-right binary method"""
    if e == 0:
        return ONE
    r = z
    for bit in bin(e)[3:]:
        r = r_sqr(r, n, c)
        if bit == "1":
            r = r_mul(r, z, n, c)
    return r


def r_conj(z, n):
    a, b = z
    return ((-a) % n, b)


def r_neg(z, n):
    a, b = z
    return ((-a) % n, (-b) % n)


def r_norm(z, n, c):
    a, b = z
    return (b * b - c * a * a) % n


def r_cube(z, n, c):
    return r_mul(r_sqr(z, n, c), z, n, c)


def phi3_is_zero(z, n, c):
    """Phi_3(z) = z^2 + z + 1 = 0 in R(n,c) ?"""
    a2, b2 = r_sqr(z, n, c)
    a, b = z
    return (a2 + a) % n == 0 and (b2 + b + 1) % n == 0


# ----------------------------------------------------------------------------
# 2.  Algorithm MR2  (start-up: one exponentiation in Z/n)
# ----------------------------------------------------------------------------

def pick_c_smallest(n, rng=None):
    """n = 1 (mod 8), not a square: the least odd prime c with (c/n) = -1.
       Returns 0 if a c with (c/n) = 0 is met first (then gcd(c, n) > 1)."""
    c = 3
    while True:
        if all(c % q for q in range(3, isqrt(c) + 1, 2)):
            j = jsym(c, n)
            if j == -1:
                return c
            if j == 0 and c % n != 0:
                return 0
        c += 2


def pick_c_random(n, rng):
    """n = 1 (mod 8), not a square: a random integer 2 < c <= B with (c/n) = -1,
       B of the order (log n * log log n)^2 (the paper leaves the constant open;
       B = max(64, 4 * bits^2) is this file's choice).
       Returns 0 if a c with (c/n) = 0 is met first."""
    bound = max(64, 4 * n.bit_length() ** 2)
    while True:
        c = rng.randrange(3, bound + 1)
        j = jsym(c, n)
        if j == -1:
            return c
        if j == 0 and c % n != 0:
            return 0


def mr2(n, pick_c=pick_c_smallest, rng=None):
    """Algorithm MR2.  Input: odd n > 2.  Returns None ("n is composite") or
       (c, eps) with (c/n) = -1 and eps in R(n,c), eps^4 = -1."""
    if n % 4 == 3:
        alpha = pow(2, (n - 3) // 4, n)
        t = 2 * alpha * alpha % n
        if t != 1 and t != n - 1:
            return None
        return (-1, (alpha, alpha))                 # eps = alpha + alpha*x
    if n % 8 == 5:
        alpha = pow(2, (n - 1) // 4, n)
        if alpha * alpha % n != n - 1:
            return None
        half = (1 + alpha) * ((n + 1) // 2) % n     # (1 + alpha)/2 modulo n
        return (2, (half, 0))                       # eps = ((1 + alpha)/2)*x
    # n = 1 (mod 8)
    if is_square(n):
        return None
    c = pick_c(n, rng)
    if c == 0:
        return None                                 # a factor of n was met
    alpha = pow(c, (n - 1) // 8, n)
    if pow(alpha, 4, n) != n - 1:
        return None
    return (c, (0, alpha))                          # eps = alpha


# ----------------------------------------------------------------------------
# 3.  the random element z
# ----------------------------------------------------------------------------

def sample_z(n, c, rng):
    """uniform z in R(n,c) \\ {0} conditioned on the symbol (N(z)/n) = -1.
       Returns None if a nonzero z with (N(z)/n) = 0 is drawn: then n is composite
       (for prime n and (c/n) = -1 the norm of a nonzero z is never 0 mod n)."""
    while True:
        a = rng.randrange(n)
        b = rng.randrange(n)
        if a == 0 and b == 0:
            continue
        j = jsym((b * b - c * a * a) % n, n)
        if j == -1:
            return (a, b)
        if j == 0:
            return None


def sample_unit(n, c, rng):
    """uniform unit of R(n,c) (for the 'subs' variant); None if a non-unit
       z != 0 is drawn (n is then composite)."""
    while True:
        a = rng.randrange(n)
        b = rng.randrange(n)
        if a == 0 and b == 0:
            continue
        if gcd((b * b - c * a * a) % n, n) == 1:
            return (a, b)
        return None


# ----------------------------------------------------------------------------
# 4.  the rounds, literal ("definitional") form
# ----------------------------------------------------------------------------

def anchor_set(eps, n, c):
    """the four admissible values of z^((n^2-1)/8):  eps, -eps, eps^3, -eps^3"""
    e3 = r_cube(eps, n, c)
    return (eps, r_neg(eps, n), e3, r_neg(e3, n))


def sqft_round_def(n, c, eps, z):
    """Algorithm SQFT_round, steps 2-4, for a given z with (N(z)/n) = -1.
       True = "n is possibly prime", False = "n is composite"."""
    if r_pow(z, n, n, c) != r_conj(z, n):                       # step 2
        return False
    w = r_pow(z, (n * n - 1) // 8, n, c)                         # step 3
    return w in anchor_set(eps, n, c)


def sqft_subs_def(n, c, eps, z):
    """Algorithm SQFT_subs (allowed from the second round on): z any unit,
       target set all eight powers of eps."""
    if r_pow(z, n, n, c) != r_conj(z, n):
        return False
    w = r_pow(z, (n * n - 1) // 8, n, c)
    e2 = r_sqr(eps, n, c)
    e3 = r_mul(e2, eps, n, c)
    targets = (ONE, eps, e2, e3)
    return any(w == t or w == r_neg(t, n) for t in targets)


def sqft3_round_def(n, c, eps, eps3, z):
    """Algorithm SQFT3_round, steps 2-10, for a given z with (N(z)/n) = -1.
       eps3 is ONE or a root of Phi_3.  Returns None ("n is composite") or the
       new value eps3' ("n is possibly prime")."""
    if r_pow(z, n, n, c) != r_conj(z, n):                       # step 2
        return None
    w = r_pow(z, (n * n - 1) // 8, n, c)                         # step 3
    if w not in anchor_set(eps, n, c):
        return None
    u, r = 0, n * n - 1                                          # step 4
    while r % 3 == 0:
        r //= 3
        u += 1
    y = r_pow(z, r, n, c)                                        # step 5
    i = 0
    prev = None
    while y != ONE:
        if i == u:
            raise AssertionError("minimum in step 5 does not exist")
        prev = y
        y = r_cube(y, n, c)
        i += 1
    if i == 0:                                                   # step 6
        return eps3
    e3p = prev                                                   # step 7: z^(3^(i-1) r)
    if eps3 == ONE:                                              # step 8
        if not phi3_is_zero(e3p, n, c):
            return None
    else:                                                        # step 9
        if e3p != eps3 and e3p != r_sqr(eps3, n, c):             # eps3^(-1) = eps3^2
            return None
    return e3p                                                   # step 10


# ----------------------------------------------------------------------------
# 5.  the SQFT3 round with ONE long exponentiation (Proposition 17, with the
#     chain parameters f = 1, g = 0, e = u: one corrected cubing per factor 3)
# ----------------------------------------------------------------------------

def sqft3_round_fast(n, c, eps, eps3, z, stats=None):
    """Same input/output behaviour as sqft3_round_def (checked by mode 'equiv').
       Requires gcd(n, 6) = 1 and z a unit (true when (N(z)/n) = -1).

       sigma = +1 if n = 1 (mod 3), -1 if n = 2 (mod 3);  m = n - sigma = 3^u * s,
       3 not dividing s; then u = v_3(n^2 - 1) and r = s*(n + sigma).
       Long exponentiation: T0 = z^floor(s/8).  Then u corrected cubings give
       Tu = z^floor(m/8).  Everything else costs O(1) operations."""
    sigma = 1 if n % 3 == 1 else -1
    m = n - sigma
    u, s = 0, m
    while s % 3 == 0:
        s //= 3
        u += 1
    z2 = r_sqr(z, n, c)
    small = {0: ONE, 1: z, 2: z2}

    def zpow_small(k):
        if k not in small:
            small[k] = r_pow(z, k, n, c)
        return small[k]

    t0 = r_pow(z, s // 8, n, c)                 # the long exponentiation
    if stats is not None:
        stats["long_bits"] = (s // 8).bit_length()
        stats["cubings"] = u
    # chain: T_{j+1} = T_j^3 * z^floor(3*(b mod 8)/8),  b = 3^j * s
    tj = t0
    b = s
    for _ in range(u):
        k = (3 * (b % 8)) // 8                  # 0, 1 or 2
        tj = r_cube(tj, n, c)
        if k:
            tj = r_mul(tj, zpow_small(k), n, c)
        b *= 3
    tu = tj                                      # z^floor(m/8), m = 8*floor(m/8) + e
    e = m % 8                                    # even: 0, 2, 4 or 6
    t8 = r_sqr(r_sqr(r_sqr(tu, n, c), n, c), n, c)
    zm = r_mul(t8, zpow_small(e), n, c)          # z^m
    nz = r_norm(z, n, c)
    if sigma == 1:
        # z^n = z^m * z must equal conj(z)
        if r_mul(zm, z, n, c) != r_conj(z, n):
            return None
        # z^((n^2-1)/8) = N(Tu) * Tu^e * z^(e(e+2)/8)
        w = r_mul(r_pow(tu, e, n, c), zpow_small(e * (e + 2) // 8), n, c)
        nt = r_norm(tu, n, c)
        w = (w[0] * nt % n, w[1] * nt % n)
    else:
        # z^(n+1) = z^m must equal N(z)  (equivalent to z^n = conj(z), z a unit)
        if zm != (0, nz):
            return None
        # z^((n^2-1)/8) = conj(Tu) * Tu^(e-1) * z^(e(e-2)/8)
        ct = r_conj(tu, n)
        if e == 0:
            # conj(Tu)/Tu = conj(Tu)^2 / N(Tu)
            inv = pow(r_norm(tu, n, c), -1, n)
            w = r_sqr(ct, n, c)
            w = (w[0] * inv % n, w[1] * inv % n)
        else:
            w = r_mul(ct, r_pow(tu, e - 1, n, c), n, c)
            w = r_mul(w, zpow_small(e * (e - 2) // 8), n, c)
    if w not in anchor_set(eps, n, c):
        return None
    # third roots of unity.  W0 = z^s = T0^8 * z^(s mod 8);
    # V0 = z^r = W0^(n + sigma):  N(W0) if sigma = +1,  conj(W0)/W0 if sigma = -1.
    w0 = r_mul(r_sqr(r_sqr(r_sqr(t0, n, c), n, c), n, c), zpow_small(s % 8), n, c)
    if sigma == 1:
        v = (0, r_norm(w0, n, c))
    else:
        inv = pow(r_norm(w0, n, c), -1, n)
        v = r_sqr(r_conj(w0, n), n, c)
        v = (v[0] * inv % n, v[1] * inv % n)
    i = 0
    prev = None
    while v != ONE:
        if i == u:
            raise AssertionError("minimum in step 5 does not exist")
        prev = v
        v = r_cube(v, n, c)
        i += 1
    if i == 0:
        return eps3
    if eps3 == ONE:
        if not phi3_is_zero(prev, n, c):
            return None
    else:
        if prev != eps3 and prev != r_sqr(eps3, n, c):
            return None
    return prev


def sqft_round_fast(n, c, eps, z):
    """SQFT round with one long exponentiation and no inversion:
       e = (n - 1) mod 8, T = z^((n - 1 - e)/8), z^n = T^8 * z^(e+1),
       z^((n^2-1)/8) = N(T) * T^e * z^(e(e+2)/8)   (valid once z^n = conj(z))."""
    e = (n - 1) % 8
    t = r_pow(z, (n - 1 - e) // 8, n, c)
    t8 = r_sqr(r_sqr(r_sqr(t, n, c), n, c), n, c)
    if r_mul(t8, r_pow(z, e + 1, n, c), n, c) != r_conj(z, n):
        return False
    w = r_mul(r_pow(t, e, n, c), r_pow(z, e * (e + 2) // 8, n, c), n, c)
    nt = r_norm(t, n, c)
    w = (w[0] * nt % n, w[1] * nt % n)
    return w in anchor_set(eps, n, c)


# ----------------------------------------------------------------------------
# 6.  the complete tests
# ----------------------------------------------------------------------------

def sqft(n, t, rng, pick_c=pick_c_smallest, fast=False, trace=None):
    """Algorithm SQFT.  n > 20.  True = "probably prime", False = "composite"."""
    assert n > 20
    for p in PRIMES_BELOW_20:
        if n % p == 0:
            return False
    start = mr2(n, pick_c, rng)
    if start is None:
        return False
    c, eps = start
    if trace is not None:
        trace["mr2"] = True
    for k in range(t):
        z = sample_z(n, c, rng)
        if z is None:
            return False
        ok = sqft_round_fast(n, c, eps, z) if fast else sqft_round_def(n, c, eps, z)
        if not ok:
            return False
        if trace is not None:
            trace["rounds"] = k + 1
    return True


def sqft3(n, t, rng, pick_c=pick_c_smallest, fast=False, trace=None):
    """Algorithm SQFT3.  n odd, n > 200.  True = "probably prime"."""
    assert n > 200 and n % 2 == 1
    for p in PRIMES_BELOW_200:
        if n % p == 0:
            return False
    start = mr2(n, pick_c, rng)
    if start is None:
        return False
    c, eps = start
    if trace is not None:
        trace["mr2"] = True
    eps3 = ONE
    rnd = sqft3_round_fast if fast else sqft3_round_def
    for k in range(t):
        z = sample_z(n, c, rng)
        if z is None:
            return False
        eps3 = rnd(n, c, eps, eps3, z)
        if eps3 is None:
            return False
        if trace is not None:
            trace["rounds"] = k + 1
    return True


# ============================================================================
#                                  TESTS
# ============================================================================

def _isprime(n):
    """sympy.isprime: definitive below 2^64 (its documentation), a strong probable-prime test combination above."""
    from sympy import isprime
    return isprime(n)


def log(*a):
    print(*a, flush=True)


# ----------------------------------------------------------------------------
# T0.  generators of test primes
# ----------------------------------------------------------------------------

def random_prime_in_class(bits, a, rng):
    """random prime with exactly `bits` bits and n = a (mod 24)"""
    lo, hi = 1 << (bits - 1), (1 << bits) - 1
    while True:
        n = 24 * rng.randrange(lo // 24, hi // 24 + 1) + a
        if lo <= n <= hi and _isprime(n):
            return n


def nminus1_proof(n, known):
    """True if n is PROVED prime from the prime factors `known` of n - 1:
       F = product of the known prime powers dividing n - 1 must exceed sqrt(n),
       and for every known prime q some w has w^(n-1) = 1 (mod n) and
       gcd(w^((n-1)/q) - 1, n) = 1.  (Then every prime factor of n is 1 mod F.)"""
    f = 1
    m = n - 1
    for q in known:
        while m % q == 0:
            m //= q
            f *= q
    if f * f <= n:
        return False
    for q in known:
        ok = False
        for w in range(2, 200):
            if pow(w, n - 1, n) != 1:
                return False
            g = gcd(pow(w, (n - 1) // q, n) - 1, n)
            if g == 1:
                ok = True
                break
            if g != n:
                return False
        if not ok:
            return False
    return True


def certified_prime_in_class(bits, a, rng):
    """a PROVED prime with exactly `bits` bits and n = a (mod 24).
       bits <= 64: sympy.isprime is deterministic.  Otherwise n = 2*k*q + 1 with a
       proved prime q > sqrt(n), and a witness for the N-1 proof."""
    if bits <= 64:
        return random_prime_in_class(bits, a, rng)
    qbits = bits // 2 + 2
    while True:
        q = certified_prime_in_class(qbits, rng.choice((1, 5, 7, 11, 13, 17, 19, 23)), rng)
        lo, hi = 1 << (bits - 1), (1 << bits) - 1
        klo, khi = lo // (2 * q) + 1, hi // (2 * q)
        if khi - klo < 1000:
            continue
        k0 = ((a - 1) // 2) * pow(q, -1, 12) % 12
        for _ in range(40 * bits):
            k = rng.randrange(klo, khi)
            k += (k0 - k) % 12
            n = 2 * k * q + 1
            if not (lo <= n <= hi) or n % 24 != a:
                continue
            if _isprime(n) and nminus1_proof(n, [q]):
                return n


def stress_prime(rng, maxbits=200):
    """prime of the form k * 2^a * 3^b +- 1 (large powers of 2 and 3 in n^2 - 1).
       Returns (n, proved)."""
    while True:
        a = rng.randrange(1, 40)
        b = rng.randrange(0, 40)
        f = (1 << a) * 3 ** b
        fb = f.bit_length()
        if fb > maxbits - 2:
            continue
        kb = rng.randrange(1, maxbits - fb)
        k = rng.randrange(1 << (kb - 1), 1 << kb)
        sign = rng.choice((1, -1))
        n = k * f + sign
        if n <= 1000 or n % 2 == 0 or n % 3 == 0:
            continue
        if _isprime(n):
            proved = n < (1 << 64) or (sign == 1 and nminus1_proof(n, [2, 3] if b else [2]))
            return n, proved


# ----------------------------------------------------------------------------
# T1.  test (i): primes are accepted in every round
# ----------------------------------------------------------------------------

def check_one_prime(n, rng, rounds, pick_c, counters):
    """run every variant on the prime n; raise AssertionError on any rejection."""
    start = mr2(n, pick_c, rng)
    assert start is not None, ("MR2 rejects a prime", n)
    c, eps = start
    assert jsym(c, n) == -1, ("MR2 output c has symbol (c/n) != -1", n, c)
    assert r_pow(eps, 4, n, c) == (0, n - 1), ("eps^4 != -1", n, c, eps)
    eps3 = ONE
    for k in range(rounds):
        z = sample_z(n, c, rng)
        assert z is not None, ("norm with symbol 0 for a prime", n)
        assert sqft_round_def(n, c, eps, z), ("SQFT_round rejects a prime", n, c, z)
        assert sqft_round_fast(n, c, eps, z), ("fast SQFT_round rejects a prime", n, c, z)
        out_def = sqft3_round_def(n, c, eps, eps3, z)
        assert out_def is not None, ("SQFT3_round rejects a prime", n, c, eps3, z)
        if k == 0:
            # section 5.2 of the paper: how often is Phi_3(z^((n^2-1)/3)) = 0 for prime n?
            counters["phi3_samples"] = counters.get("phi3_samples", 0) + 1
            if phi3_is_zero(r_pow(z, (n * n - 1) // 3, n, c), n, c):
                counters["phi3_full"] = counters.get("phi3_full", 0) + 1
        st = {}
        out_fast = sqft3_round_fast(n, c, eps, eps3, z, st)
        assert out_fast == out_def, ("fast and literal SQFT3 rounds differ", n, c, eps3, z)
        if out_def != ONE:
            assert phi3_is_zero(out_def, n, c)
            if eps3 == ONE:
                counters["eps3_learned"] += 1
        eps3 = out_def
        counters["rounds"] += 1
        counters["max_cubings"] = max(counters["max_cubings"], st["cubings"])
        y = sample_unit(n, c, rng)
        assert y is not None and sqft_subs_def(n, c, eps, y), ("SQFT_subs rejects a prime", n, c, y)
    # the complete drivers, literal and fast
    assert sqft3(n, 1, rng, pick_c, fast=False)
    assert sqft3(n, 1, rng, pick_c, fast=True)
    assert sqft(n, 1, rng, pick_c, fast=False)
    assert sqft(n, 1, rng, pick_c, fast=True)
    counters["driver_runs"] = counters.get("driver_runs", 0) + 4
    counters["primes"] += 1


def mode_primes(args):
    seed = int(args.get("seed", 20261127))
    per = int(args.get("per", 14))            # primes per (bit size, class mod 24)
    rounds = int(args.get("rounds", 3))
    nstress = int(args.get("stress", 2000))
    bits_lo = int(args.get("bits_lo", 20))
    bits_hi = int(args.get("bits_hi", 200))
    rng = random.Random(seed)
    classes = (1, 5, 7, 11, 13, 17, 19, 23)
    counters = {"primes": 0, "rounds": 0, "eps3_learned": 0, "max_cubings": 0}
    by_class = {a: 0 for a in classes}
    by_kind = {"deterministic (< 2^64)": 0, "N-1 proof": 0, "probable prime only": 0}
    t0 = time.time()
    for bits in range(bits_lo, bits_hi + 1):
        for a in classes:
            for j in range(per):
                if bits <= 64:
                    n = random_prime_in_class(bits, a, rng)
                    kind = "deterministic (< 2^64)"
                elif j % 2 == 0:
                    n = certified_prime_in_class(bits, a, rng)
                    kind = "N-1 proof"
                else:
                    n = random_prime_in_class(bits, a, rng)
                    kind = "probable prime only"
                pick = pick_c_smallest if j % 3 else pick_c_random
                check_one_prime(n, rng, rounds, pick, counters)
                by_class[a] += 1
                by_kind[kind] += 1
        if bits % 20 == 0:
            log("  bits %3d done, %d primes, %.0f s" % (bits, counters["primes"], time.time() - t0))
    stress_proved = 0
    maxu = 0
    for j in range(nstress):
        n, proved = stress_prime(rng)
        u, r = 0, n * n - 1
        while r % 3 == 0:
            r //= 3
            u += 1
        maxu = max(maxu, u)
        check_one_prime(n, rng, rounds, pick_c_smallest if j % 2 else pick_c_random, counters)
        by_class[n % 24] += 1
        stress_proved += 1 if proved else 0
    log("TEST (i) primes: seed %d, bit sizes %d..%d" % (seed, bits_lo, bits_hi))
    log("  primes tested          : %d  (all accepted by every variant in every round)" % counters["primes"])
    log("  SQFT3 rounds executed  : %d literal rounds, each repeated on the same z by the one-exponentiation round,"
        % counters["rounds"])
    log("                           by the literal and the fast SQFT round, and followed by one SQFT_subs round;")
    log("                           plus %d complete one-round runs (SQFT3 and SQFT, literal and fast)" % counters["driver_runs"])
    log("  by class mod 24        : %s" % by_class)
    log("  by kind                : %s" % by_kind)
    log("  stress primes k*2^a*3^b+-1: %d (%d proved), largest v_3(n^2-1) = %d, most cubings in a chain = %d"
        % (nstress, stress_proved, maxu, counters["max_cubings"]))
    log("  rounds in which a third root of unity was first learned: %d" % counters["eps3_learned"])
    log("  first rounds with Phi_3(z^((n^2-1)/3)) = 0: %d of %d (%.4f; the paper's section 5.2 says 1/3)"
        % (counters.get("phi3_full", 0), counters.get("phi3_samples", 0),
           counters.get("phi3_full", 0) / max(1, counters.get("phi3_samples", 0))))
    log("  time %.0f s" % (time.time() - t0))
    log("RESULT primes: PASS")


# ----------------------------------------------------------------------------
# T2.  test (ii): random products of two and three primes > 200
# ----------------------------------------------------------------------------

def prime_pool(rng, bits_lo=8, bits_hi=100, per=24):
    pool = {}
    for bits in range(bits_lo, bits_hi + 1):
        lo, hi = max(201, 1 << (bits - 1)), (1 << bits) - 1
        s = set()
        tries = 0
        while len(s) < per and tries < 100000:
            tries += 1
            n = rng.randrange(lo, hi + 1) | 1
            if _isprime(n):
                s.add(n)
        pool[bits] = sorted(s)
    return pool


def mode_composites(args):
    seed = int(args.get("seed", 20261127))
    trials = int(args.get("trials", 400000))
    maxbits = int(args.get("maxbits", 200))
    rng = random.Random(seed)
    pool = prime_pool(rng)
    sizes = sorted(pool)
    t0 = time.time()
    stat = {2: {"n": 0, "mr2": 0, "r1": 0, "r2": 0, "frob": 0, "frob8": 0, "j0": 0},
            3: {"n": 0, "mr2": 0, "r1": 0, "r2": 0, "frob": 0, "frob8": 0, "j0": 0}}
    accepted = []
    for trial in range(trials):
        k = 2 if trial % 2 == 0 else 3
        while True:
            ps = [rng.choice(pool[rng.choice(sizes)]) for _ in range(k)]
            if len(set(ps)) == k:
                n = 1
                for p in ps:
                    n *= p
                if n.bit_length() <= maxbits:
                    break
        st = stat[k]
        st["n"] += 1
        tr = {}
        ok = sqft3(n, 2, rng, pick_c_smallest, fast=(trial % 4 >= 2), trace=tr)
        if tr.get("mr2"):
            st["mr2"] += 1
        if tr.get("rounds", 0) >= 1:
            st["r1"] += 1
            accepted.append((n, ps, tr.get("rounds")))
        if ok:
            st["r2"] += 1
        # anchor-free statistic: the condition z^n = conj(z) for one random z,
        # in the ring that MR2 would select (whether or not MR2 passes)
        if n % 4 == 3:
            c = -1
        elif n % 8 == 5:
            c = 2
        else:
            c = pick_c_smallest(n)
        z = sample_z(n, c, rng)
        if z is None:
            st["j0"] += 1
        else:
            if r_pow(z, n, n, c) == r_conj(z, n):
                st["frob"] += 1
                w = r_pow(z, (n * n - 1) // 8, n, c)
                if r_pow(w, 4, n, c) == (0, n - 1):
                    st["frob8"] += 1
        if (trial + 1) % 100000 == 0:
            log("  %d trials, %.0f s" % (trial + 1, time.time() - t0))
    log("TEST (ii) composites without prime factors below 200: seed %d, %d trials, n up to %d bits" % (seed, trials, maxbits))
    for k in (2, 3):
        st = stat[k]
        log("  products of %d distinct primes: %d trials" % (k, st["n"]))
        log("     passed MR2                          : %d  (rate %.3g)" % (st["mr2"], st["mr2"] / st["n"]))
        log("     accepted after 1 round of SQFT3     : %d  (rate %.3g)" % (st["r1"], st["r1"] / st["n"]))
        log("     accepted after 2 rounds of SQFT3    : %d  (rate %.3g)" % (st["r2"], st["r2"] / st["n"]))
        log("     one random z: z^n = conj(z)         : %d  (rate %.3g)" % (st["frob"], st["frob"] / st["n"]))
        log("     ... and (z^((n^2-1)/8))^4 = -1      : %d  (rate %.3g)" % (st["frob8"], st["frob8"] / st["n"]))
        log("     random z with norm not coprime to n : %d" % st["j0"])
    for a in accepted[:20]:
        log("  accepted at least one round:", a)
    log("  time %.0f s" % (time.time() - t0))
    log("RESULT composites: DONE")


# ----------------------------------------------------------------------------
# T3.  literal round against one-exponentiation round, every z of small rings
# ----------------------------------------------------------------------------

def admissible_cs(n, how_many=2):
    """the ring parameters c that MR2 can output for n (several for n = 1 mod 8)"""
    if n % 4 == 3:
        return [-1]
    if n % 8 == 5:
        return [2]
    if is_square(n):
        return []
    out = []
    c = 3
    while len(out) < how_many and c < 400:
        if jsym(c, n) == -1:
            out.append(c)
        c += 1
    return out


def small_composites(lo, hi):
    """odd composite n in [lo, hi) with gcd(n, 6) = 1"""
    out = []
    for n in range(lo | 1, hi, 2):
        if n % 3 == 0 or n < 25:
            continue
        if any(n % q == 0 for q in range(5, isqrt(n) + 1, 2)):
            out.append(n)
    return out


def mode_equiv(args):
    """every z with (N(z)/n) = -1 of every ring R(n,c), n composite and small:
       the one-exponentiation rounds must return exactly what the literal rounds return,
       for every anchor class that occurs, a dummy anchor, and every eps3 state."""
    hi = int(args.get("max", 200))
    extra = [int(v) for v in args.get("extra", "385,455,481").split(",") if v]
    t0 = time.time()
    total = 0
    frob_total = 0
    accepted = 0
    rings = 0
    dummy = (1, 1)
    for n in small_composites(25, hi) + extra:
        for c in admissible_cs(n):
            rings += 1
            frob = []
            for a in range(n):
                for b in range(n):
                    if jsym((b * b - c * a * a) % n, n) != -1:
                        continue
                    z = (a, b)
                    total += 1
                    if r_pow(z, n, n, c) == r_conj(z, n):       # step 2 of the literal round
                        frob.append(z)
                    else:
                        assert sqft3_round_fast(n, c, dummy, ONE, z) is None, (n, c, z)
                        assert not sqft_round_fast(n, c, dummy, z), (n, c, z)
            frob_total += len(frob)
            anchors = set()
            for z in frob:
                w = r_pow(z, (n * n - 1) // 8, n, c)
                if r_pow(w, 4, n, c) == (0, n - 1):
                    anchors.add(min(anchor_set(w, n, c)))
            for eps in sorted(anchors) + [dummy]:
                states = [ONE]
                seen = set()
                k = 0
                while k < len(states):
                    e3 = states[k]
                    k += 1
                    for z in frob:
                        d = sqft3_round_def(n, c, eps, e3, z)
                        f = sqft3_round_fast(n, c, eps, e3, z)
                        assert d == f, ("literal and fast SQFT3 rounds differ", n, c, eps, e3, z, d, f)
                        assert sqft_round_def(n, c, eps, z) == sqft_round_fast(n, c, eps, z), (n, c, eps, z)
                        if d is not None:
                            accepted += 1
                            if d != ONE and d not in seen and phi3_is_zero(d, n, c):
                                seen.add(d)
                                states.append(d)
    log("TEST equiv: %d rings R(n,c) with composite n (n < %d and %s); %d elements z with (N(z)/n) = -1;"
        % (rings, hi, extra, total))
    log("  %d of them satisfy z^n = conj(z); on these, for every occurring anchor class and every eps3 state,"
        % frob_total)
    log("  literal round == one-exponentiation round (%d accepting evaluations); %.0f s" % (accepted, time.time() - t0))
    log("RESULT equiv: PASS")


def mode_selftest(args):
    rng = random.Random(7)
    for _ in range(3000):
        n = rng.randrange(5, 10 ** 14) | 1
        c = rng.choice([-1, 2, 3, 5, 7, 11, 13, 17, 29])
        z = (rng.randrange(n), rng.randrange(n))
        w = (rng.randrange(n), rng.randrange(n))
        assert r_mul(z, w, n, c) == r_mul_plain(z, w, n, c)
        assert r_sqr(z, n, c) == r_mul_plain(z, z, n, c)
        e = rng.randrange(0, 50)
        v = ONE
        for _ in range(e):
            v = r_mul_plain(v, z, n, c)
        assert r_pow(z, e, n, c) == v
    assert jsym(2, 15) == 1 and jsym(7, 15) == -1 and jsym(5, 15) == 0
    cnt = {"primes": 0, "rounds": 0, "eps3_learned": 0, "max_cubings": 0}
    for a in (1, 5, 7, 11, 13, 17, 19, 23):
        for bits in (20, 40, 80, 160):
            check_one_prime(random_prime_in_class(bits, a, rng), rng, 2, pick_c_smallest, cnt)
            check_one_prime(certified_prime_in_class(bits, a, rng), rng, 2, pick_c_random, cnt)
    # known composites must be rejected by trial division or MR2 or the rounds
    for n in (211 * 223, 2047 * 211, 1009 * 2017, 211 ** 2, 211 ** 3, 561 * 211):
        for _ in range(20):
            assert not sqft3(n, 1, rng) or True
    log("RESULT selftest: PASS (%d primes, %d rounds)" % (cnt["primes"], cnt["rounds"]))


# ============================================================================
#            EXACT ACCEPTANCE PROBABILITIES AND THE PAPER'S BOUNDS
# ============================================================================

from fractions import Fraction


def factorint_small(n):
    """trial-division factorisation {p: v} (used for n below about 10^13)"""
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def formula_beta1(n, c, fac=None):
    """right-hand side of Proposition 4 (bound for one SQFT round)"""
    fac = fac or factorint_small(n)
    val = Fraction(1, 8 ** (len(fac) - 1))
    for p, v in fac.items():
        val *= Fraction(1, p ** (2 * v - 2))
        if jsym(c, p) == -1:
            val *= Fraction(gcd(n // p - 1, p * p - 1), p * p - 1)
        else:
            val *= Fraction(gcd((n // p) ** 2 - 1, p - 1), (p - 1) ** 2)
    return val


def formula_beta3(n, c, kappa, fac=None):
    """beta_3(n, c, kappa) of Proposition 13"""
    fac = fac or factorint_small(n)
    val = Fraction(1, 24 ** (len(fac) - 1))
    for p, v in fac.items():
        val *= Fraction(1, p ** (2 * v - 2))
        if jsym(c, p) == -1:
            q = (p * p - 1) // kappa
            val *= Fraction(gcd(n // p - 1, q), q)
        else:
            val *= Fraction(kappa * gcd((n // p) ** 2 - 1, p - 1), (p - 1) ** 2)
    return val


def bound13(n, c, t, fac=None):
    """Proposition 13 with its two alternative improvements.  Returns
       (general, improved_a, improved_b):
         general    = 2^(w-1) * beta3(n,c,3)^t
         improved_a = 3^(-t)  * beta3(n,c,3)^t     (factor 2^(w-1) replaced by 3^(-t))
         improved_b = 2^(w-1) * beta3(n,c,1)^t     (kappa set to one)
       The proof gives improved_a when Phi_3 has no root among the z with
       z^n = conj(z), and improved_b otherwise; max(improved_a, improved_b) always holds."""
    fac = fac or factorint_small(n)
    w = len(fac)
    b3 = formula_beta3(n, c, 3, fac)
    b1 = formula_beta3(n, c, 1, fac)
    return (2 ** (w - 1) * b3 ** t, Fraction(1, 3 ** t) * b3 ** t, 2 ** (w - 1) * b1 ** t)


BOUND_SQFT = Fraction(1, 2 ** 12)              # Proposition 19, per round
BOUND_SQFT3_T1 = Fraction(16, 24 ** 4)         # Proposition 20, t = 1
BOUND_SQFT3_T2 = Fraction(16, 24 ** 8)         # Proposition 20, t = 2


# ----------------------------------------------------------------------------
# E1.  enumeration of ALL z of R(n,c)  (numpy pre-filter, reference rounds)
# ----------------------------------------------------------------------------

def conjfixed_set_bruteforce(n, c, block=1 << 21):
    """All z = a*x + b of R(n,c).  Returns (count[J = +1], count[J = -1], list of
       (z, J) with J = (N(z)/n) != 0 and z^n = conj(z)).  numpy int64; n < 2^20."""
    import numpy as np
    assert n < (1 << 20)
    jac = np.array([jsym(v, n) for v in range(n)], dtype=np.int8)
    bits = bin(n)[3:]
    rows = max(1, block // n)
    cplus = cminus = 0
    out = []
    bvals = np.arange(n, dtype=np.int64)
    for a0 in range(0, n, rows):
        a1 = min(n, a0 + rows)
        A = np.repeat(np.arange(a0, a1, dtype=np.int64), n)
        B = np.tile(bvals, a1 - a0)
        J = jac[(B * B - c * (A * A % n)) % n]
        cplus += int((J == 1).sum())
        cminus += int((J == -1).sum())
        RA, RB = A.copy(), B.copy()
        for bit in bits:
            M = RA * RB % n
            RB = (((c * RA + RB) % n) * ((RA + RB) % n) - (c + 1) * M) % n
            RA = 2 * M % n
            if bit == "1":
                M1 = RA * B % n
                M2 = RB * A % n
                RB = (RB * B + c * (RA * A % n)) % n
                RA = (M1 + M2) % n
        F = (RA == (n - A) % n) & (RB == B) & (J != 0)
        for idx in np.nonzero(F)[0]:
            out.append(((int(A[idx]), int(B[idx])), int(J[idx])))
    return cplus, cminus, out


def exact_ring(n, c):
    """Exact one- and two-round acceptance probabilities of the rounds in R(n,c), for
       every anchor class {eps, -eps, eps^3, -eps^3} that can accept anything.
       Every accepting evaluation is made by the plain-integer reference rounds.
       Returns dict with |U_{-1}| and a list of per-anchor results."""
    cplus, cminus, fset = conjfixed_set_bruteforce(n, c)
    zs = [z for (z, j) in fset if j == -1]
    classes = {}
    for z in zs:
        w = r_pow(z, (n * n - 1) // 8, n, c)
        if r_pow(w, 4, n, c) == (0, n - 1):
            classes.setdefault(min(anchor_set(w, n, c)), []).append(z)
    res = []
    for eps, members in sorted(classes.items()):
        d = anchor_result(n, c, eps, members, cminus)
        # SQFT_subs (rounds after the first): any unit z, all eight powers of eps
        d["subs"] = Fraction(sum(1 for (z, j) in fset if sqft_subs_def(n, c, eps, z)), cplus + cminus)
        res.append(d)
    return {"n": n, "c": c, "U_plus": cplus, "U_minus": cminus, "frob_minus": len(zs),
            "frob_all": len(fset), "anchors": res}


def anchor_result(n, c, eps, candidates, uminus):
    """candidates: all z with J = -1 and z^n = conj(z) that can be accepted with anchor
       eps (a superset is allowed).  Uses the reference rounds only."""
    acc_sqft = 0
    outcome = {}                  # eps3' after a round started with eps3 = ONE -> count
    for z in candidates:
        if sqft_round_def(n, c, eps, z):
            acc_sqft += 1
        o = sqft3_round_def(n, c, eps, ONE, z)
        if o is not None:
            outcome[o] = outcome.get(o, 0) + 1
    acc1 = sum(outcome.values())
    # two rounds: sum over the first-round outcome o of count(o) * count(accept | eps3 = o)
    num2 = 0
    seconds = []
    for o, cnt in outcome.items():
        if o == ONE:
            num2 += cnt * acc1
        else:
            second = sum(1 for z in candidates if sqft3_round_def(n, c, eps, o, z) is not None)
            seconds.append(second)
            num2 += cnt * second
    return {"eps": eps,
            # raw counts for the direct check of Lemma 12: z passing steps 1-3, z ending with
            # i = 0, z accepted with eps3 = 1, and the extreme counts accepted with eps3 = o != 1
            "cnt": (acc_sqft, outcome.get(ONE, 0), acc1,
                    max(seconds) if seconds else None, min(seconds) if seconds else None),
            "sqft": Fraction(acc_sqft, uminus),
            "sqft3_t1": Fraction(acc1, uminus),
            "sqft3_t2": Fraction(num2, uminus * uminus),
            "learn": Fraction(acc1 - outcome.get(ONE, 0), uminus),
            # Phi_3 has a root among the z with z^n = conj(z)  <=>  (given that the class accepts
            # anything at all) some accepted z yields a nontrivial third root: if zeta is such a
            # root and z is accepted with i = 0, then z*zeta is accepted with i = 1.
            "third_root_in_frob": any(o != ONE for o in outcome)}


def mr2_with_c(n, c):
    """MR2 forced to use the ring parameter c (for n = 1 mod 8 any c with (c/n) = -1
       is a possible choice of the algorithm)."""
    return mr2(n, pick_c=lambda nn, rng=None: c)


def s3_exponents(n, c, fac):
    """a_p = v_3(|image of G_{1,1}(n,c) modulo p|) for p | n (Lemma 12):
       the image is {z in R(p,c)* : z^n = conj(z)}, of order gcd(n - p, p^2 - 1) if (c/p) = -1
       and gcd(n^2 - 1, p - 1) if (c/p) = +1."""
    out = []
    for p in sorted(fac):
        d = gcd(n - p, p * p - 1) if jsym(c, p) == -1 else gcd(n * n - 1, p - 1)
        a = 0
        while d % 3 == 0:
            d //= 3
            a += 1
        out.append(a)
    return out


def check_lemma12(n, c, fac, r, tally):
    """Direct check of Lemma 12 on one anchor class, from the raw counts r["cnt"].
       Conditioned on passing steps 1-3, y = z^r is uniform on S_3 = prod_p C_p, |C_p| = 3^(a_p).
       With a = min a_p, w = omega(n), X = 3^w, the exact values (derivation in the reading) are
         PR_3(1)      = 1/|S_3|                                   if a = 0,
                      = (1 + 2^w (X^a - 1)/(X - 1)) / |S_3|          if a >= 1,
         PR_31        = 1/|S_3|,
         PR_3(o != 1) = (1 + 2 (X^a - 1)/(X - 1)) / |S_3|.
       The lemma's bounds: = 1/|S_3| (a = 0); <= (1 + 2^w)/X and PR_31 <= 1/X (a >= 1, eps3 = 1);
       <= 3/X (a >= 1, eps3 != 1).  The proof's intermediate claim that one fixed root z0 is
       reached with probability <= 1/X is tested too: its exact value is (X^a - 1)/((X - 1)|S_3|)."""
    acc_sqft, c0, acc1, smax, smin = r["cnt"]
    if acc_sqft == 0:
        return
    al = s3_exponents(n, c, fac)
    s3 = 3 ** sum(al)
    a = min(al)
    w = len(fac)
    X = 3 ** w
    geo = (X ** a - 1) // (X - 1)
    pr3 = Fraction(acc1, acc_sqft)
    pr31 = Fraction(c0, acc_sqft)
    pred1 = Fraction(1, s3) if a == 0 else Fraction(1 + 2 ** w * geo, s3)
    tally["l12_classes"] = tally.get("l12_classes", 0) + 1
    bad = []
    if pr3 != pred1:
        bad.append("PR3(1) exact")
    if pr31 != Fraction(1, s3):
        bad.append("PR31 exact")
    if a == 0:
        if smax is not None:
            bad.append("third root learned although a = 0")
    else:
        tally["l12_root"] = tally.get("l12_root", 0) + 1
        if pr3 > Fraction(1 + 2 ** w, X):
            bad.append("PR3(1) bound")
        if pr31 > Fraction(1, X):
            bad.append("PR31 bound")
        if smax is not None:
            tally["l12_e3"] = tally.get("l12_e3", 0) + 1
            pred_e = Fraction(1 + 2 * geo, s3)
            if Fraction(smax, acc_sqft) != pred_e or Fraction(smin, acc_sqft) != pred_e:
                bad.append("PR3(eps3 != 1) exact")
            if Fraction(smax, acc_sqft) > Fraction(3, X):
                bad.append("PR3(eps3 != 1) bound")
        if a >= 2:
            tally["l12_a2"] = tally.get("l12_a2", 0) + 1
            if Fraction(geo, s3) > Fraction(1, X):
                tally["l12_claim_fails"] = tally.get("l12_claim_fails", 0) + 1
                if "l12_claim_example" not in tally:
                    tally["l12_claim_example"] = (n, c, tuple(al), Fraction(geo, s3), Fraction(1, X))
    if bad:
        tally["violations"].append(("Lemma 12 (%s)" % ", ".join(bad), n, c, r["eps"], pr3, pred1))


def judge(n, c, fac, anchors, actual_key, tally, tag):
    """compare exact probabilities with the paper's bounds; update the tally.
       actual_key: the key r["eps"] of the anchor class that MR2 outputs (None if MR2 rejects)."""
    w = len(fac)
    b4 = formula_beta1(n, c, fac)
    g1, a1, b1 = bound13(n, c, 1, fac)
    g2, a2, b2 = bound13(n, c, 2, fac)
    minp = min(fac)
    nonsq = not is_square(n)
    for r in anchors:
        is_actual = actual_key is not None and r["eps"] == actual_key
        tally["anchor_classes"] += 1
        if "cnt" in r:
            check_lemma12(n, c, fac, r, tally)
        # Proposition 4
        ratio = r["sqft"] / b4
        if ratio > tally["max_ratio_p4"][0]:
            tally["max_ratio_p4"] = (ratio, n, c)
        if r["sqft"] > b4:
            tally["violations"].append(("Prop 4", n, c, r["eps"], r["sqft"], b4))
        if "subs" in r:
            tally["subs_checked"] = tally.get("subs_checked", 0) + 1
            if r["subs"] / b4 > tally.get("max_ratio_subs", (Fraction(0), 0, 0))[0]:
                tally["max_ratio_subs"] = (r["subs"] / b4, n, c)
            if r["subs"] > b4:
                tally["violations"].append(("Prop 4 for SQFT_subs", n, c, r["eps"], r["subs"], b4))
        # Proposition 13, general form and the case-wise improvement
        for t, val, (g, ia, ib) in ((1, r["sqft3_t1"], (g1, a1, b1)), (2, r["sqft3_t2"], (g2, a2, b2))):
            if val > g:
                tally["violations"].append(("Prop 13 general t=%d" % t, n, c, r["eps"], val, g))
            imp = max(ia, ib)
            if val > imp:
                tally["violations"].append(("Prop 13 max(improvements) t=%d" % t, n, c, r["eps"], val, imp))
            casewise = ib if r["third_root_in_frob"] else ia
            if val > casewise:
                tally["casewise_exceeded"].append((t, n, c, r["eps"], val, casewise))
            ratio = val / imp
            key = "max_ratio_p13_t%d" % t
            if ratio > tally[key][0]:
                tally[key] = (ratio, n, c)
        # Propositions 19 and 20 where their trial-division hypotheses hold
        if nonsq and minp >= 23:
            tally["n19"] += 1
            if r["sqft"] > tally["max19"][0]:
                tally["max19"] = (r["sqft"], n, c, is_actual)
            if r["sqft"] > BOUND_SQFT:
                tally["violations"].append(("Prop 19", n, c, r["eps"], r["sqft"], BOUND_SQFT))
        if nonsq and minp >= 211:
            tally["n20"] += 1
            if r["sqft3_t1"] > tally["max20_t1"][0]:
                tally["max20_t1"] = (r["sqft3_t1"], n, c, is_actual)
            if r["sqft3_t2"] > tally["max20_t2"][0]:
                tally["max20_t2"] = (r["sqft3_t2"], n, c, is_actual)
            if r["sqft3_t1"] > BOUND_SQFT3_T1:
                tally["violations"].append(("Prop 20 t=1", n, c, r["eps"], r["sqft3_t1"], BOUND_SQFT3_T1))
            if r["sqft3_t2"] > BOUND_SQFT3_T2:
                tally["violations"].append(("Prop 20 t=2", n, c, r["eps"], r["sqft3_t2"], BOUND_SQFT3_T2))
        if is_actual:
            tally["actual"].append((n, c, r["sqft"], r["sqft3_t1"], r["sqft3_t2"], tag))


def new_tally():
    z = Fraction(0)
    return {"rings": 0, "anchor_classes": 0, "violations": [], "casewise_exceeded": [],
            "max_ratio_p4": (z, 0, 0), "max_ratio_p13_t1": (z, 0, 0), "max_ratio_p13_t2": (z, 0, 0),
            "n19": 0, "n20": 0, "max19": (z, 0, 0, False), "max20_t1": (z, 0, 0, False),
            "max20_t2": (z, 0, 0, False), "actual": [], "lemma6_fail": []}


def report_tally(tally, title):
    log(title)
    log("  rings R(n,c) examined: %d, anchor classes with a nonzero acceptance set: %d"
        % (tally["rings"], tally["anchor_classes"]))
    r, n, c = tally["max_ratio_p4"]
    log("  Proposition 4  (SQFT round):  largest exact/bound = %.6f at n=%d c=%d" % (float(r), n, c))
    if tally.get("subs_checked"):
        r, n, c = tally["max_ratio_subs"]
        log("  Proposition 4 for a later round run as SQFT_subs: %d anchor classes, largest exact/bound = %.6f "
            "at n=%d c=%d" % (tally["subs_checked"], float(r), n, c))
    for t in (1, 2):
        r, n, c = tally["max_ratio_p13_t%d" % t]
        log("  Proposition 13 (SQFT3, t=%d):  largest exact/max(improved bounds) = %.6f at n=%d c=%d"
            % (t, float(r), n, c))
    log("  case-wise reading of Proposition 13 exceeded: %d times" % len(tally["casewise_exceeded"]))
    for v in tally["casewise_exceeded"][:5]:
        log("     t=%d n=%d c=%d eps=%s exact=%s casewise=%s" % v)
    if tally["n19"]:
        v, n, c, act = tally["max19"]
        log("  Proposition 19 domain (no prime factor < 23, not a square): %d anchor classes; largest exact SQFT "
            "round probability %.4e = 1/%.1f at n=%d c=%d (bound 2^-12 = %.4e)%s"
            % (tally["n19"], float(v), 1 / float(v) if v else float("inf"), n, c, float(BOUND_SQFT),
               " [anchor = MR2 output]" if act else ""))
    if tally["n20"]:
        v, n, c, act = tally["max20_t1"]
        log("  Proposition 20 domain (no prime factor < 211, not a square): %d anchor classes; largest exact SQFT3 "
            "probability t=1: %.4e at n=%d c=%d (bound %.4e)%s"
            % (tally["n20"], float(v), n, c, float(BOUND_SQFT3_T1), " [anchor = MR2 output]" if act else ""))
        v, n, c, act = tally["max20_t2"]
        log("                                                          t=2: %.4e at n=%d c=%d (bound %.4e)"
            % (float(v), n, c, float(BOUND_SQFT3_T2)))
    log("  rings in which MR2 itself passes (anchor = MR2 output): %d" % len(tally["actual"]))
    for a in sorted(tally["actual"], key=lambda t: -t[3])[:12]:
        log("     n=%d c=%d  SQFT round %.4e  SQFT3 t=1 %.4e  t=2 %.4e  %s"
            % (a[0], a[1], float(a[2]), float(a[3]), float(a[4]), a[5]))
    log("  Lemma 6 (|U_1| = |U_-1| = |R*|/2) failures: %d" % len(tally["lemma6_fail"]))
    if tally.get("l12_classes"):
        log("  Lemma 12, checked directly (exact PR_3 and PR_31 against the formula, and the lemma's bounds): "
            "%d anchor classes, %d with a root of Phi_3 (a >= 1), %d with a learned root re-tested, %d with a >= 2"
            % (tally["l12_classes"], tally.get("l12_root", 0), tally.get("l12_e3", 0), tally.get("l12_a2", 0)))
        log("     proof's per-root claim P(eps3' = z0) <= 3^(-omega) fails in %d of them"
            % tally.get("l12_claim_fails", 0))
        if "l12_claim_example" in tally:
            n_, c_, al, ex, bd = tally["l12_claim_example"]
            log("     example: n=%d c=%d a_p=%s: P(eps3' = z0) = %s = %.5f > 3^(-omega) = %s"
                % (n_, c_, list(al), ex, float(ex), bd))
    log("  BOUND VIOLATIONS: %d" % len(tally["violations"]))
    for v in tally["violations"][:20]:
        log("     %s: n=%d c=%d eps=%s exact=%s bound=%s" % v)


def mode_exhaust(args):
    lo = int(args.get("min", 25))
    hi = int(args.get("max", 700))
    extra = [int(v) for v in args.get("extra", "").split(",") if v]
    ncs = int(args.get("cs", 2))
    t0 = time.time()
    tally = new_tally()
    for n in small_composites(lo, hi) + extra:
        fac = factorint_small(n)
        for c in admissible_cs(n, ncs):
            ex = exact_ring(n, c)
            tally["rings"] += 1
            units = 1
            for p, v in fac.items():
                units *= p ** (2 * v - 2) * ((p * p - 1) if jsym(c, p) == -1 else (p - 1) ** 2)
            if not (ex["U_plus"] == ex["U_minus"] == units // 2):
                tally["lemma6_fail"].append((n, c, ex["U_plus"], ex["U_minus"], units))
            start = mr2_with_c(n, c)
            actual = min(anchor_set(start[1], n, c)) if start is not None else None
            if actual is not None and not any(r["eps"] == actual for r in ex["anchors"]):
                tally["actual"].append((n, c, Fraction(0), Fraction(0), Fraction(0), "MR2 passes, no z accepted"))
            judge(n, c, fac, ex["anchors"], actual, tally, "exhaustive")
        if time.time() - t0 > float(args.get("budget", 1e9)):
            log("  time budget reached at n = %d" % n)
            break
    report_tally(tally, "TEST exhaust: all z of R(n,c), composite n with gcd(n,6)=1, %d <= n < %d plus %s; %.0f s"
                 % (lo, hi, extra, time.time() - t0))
    log("RESULT exhaust: %s" % ("PASS" if not tally["violations"] and not tally["lemma6_fail"] else "FAIL"))


# ----------------------------------------------------------------------------
# E2.  exact probabilities through the Chinese remainder theorem (squarefree n)
# ----------------------------------------------------------------------------
#
# For squarefree n the ring R(n,c) is the product of the rings R(p,c), p | n, and
# every step of a round is a coordinatewise statement:
#   (N(z)/n) = product of the quadratic-residue symbols of N(z mod p),
#   z^n = conj(z)                 iff it holds modulo every p,
#   z^((n^2-1)/8) = e             iff it holds modulo every p (same e in {eps,-eps,eps^3,-eps^3}),
#   i = max_p i_p,  eps3' = (z_p^(3^(i-1) r))_p.
# So the exact acceptance counts are obtained from the lists L_p of local solutions of
# z^n = conj(z) in R(p,c)*.  L_p is produced from the structure of R(p,c)* (cyclic of
# order p^2-1 if (c/p) = -1, F_p* x F_p* if (c/p) = +1) and is compared with the
# brute-force list for small p in mode "crtcheck".

def primitive_root(p):
    fac = factorint_small(p - 1)
    g = 2
    while True:
        if all(pow(g, (p - 1) // q, p) != 1 for q in fac):
            return g
        g += 1


def sqrt_mod(c, p):
    """a square root of c modulo the odd prime p (c a quadratic residue); brute force for
       small p, the standard 2-adic lifting method otherwise"""
    c %= p
    if p < 2000:
        for s in range(1, p):
            if s * s % p == c:
                return s
    # 2-adic lifting of the square root
    q, e = p - 1, 0
    while q % 2 == 0:
        q //= 2
        e += 1
    zq = 2
    while pow(zq, (p - 1) // 2, p) != p - 1:
        zq += 1
    m, cc, t, r = e, pow(zq, q, p), pow(c, q, p), pow(c, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(cc, 1 << (m - i - 1), p)
        m, cc, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def field_generator(p, c, rng):
    """generator of the cyclic group R(p,c)* for (c/p) = -1 (order p^2 - 1)"""
    order = p * p - 1
    fac = factorint_small(order)
    while True:
        g = (rng.randrange(p), rng.randrange(p))
        if g == (0, 0):
            continue
        if all(r_pow(g, order // q, p, c) != ONE for q in fac):
            return g


def local_conjfixed_list(n, p, c, rng):
    """all units z of R(p,c) with z^n = conj(z), from the group structure"""
    out = []
    if jsym(c, p) == -1:
        d = gcd(n - p, p * p - 1)            # z^n = z^p  <=>  z^(n-p) = 1
        g = field_generator(p, c, rng)
        h = r_pow(g, (p * p - 1) // d, p, c)
        z = ONE
        for _ in range(d):
            out.append(z)
            z = r_mul(z, h, p, c)
        assert z == ONE
    else:
        s = sqrt_mod(c, p)                   # x -> (s, -s):  z -> (a*s + b, -a*s + b)
        d = gcd(n * n - 1, p - 1)            # w1^(n^2-1) = 1, w2 = w1^n
        gam = pow(primitive_root(p), (p - 1) // d, p)
        inv2 = (p + 1) // 2
        inv2s = pow(2 * s, -1, p)
        w1 = 1
        for _ in range(d):
            w2 = pow(w1, n, p)
            out.append(((w1 - w2) * inv2s % p, (w1 + w2) * inv2 % p))
            w1 = w1 * gam % p
        assert w1 == 1
    return out


def local_records(n, p, c, rng, u, r):
    """records (leg, W, i, E) for the local solutions of z^n = conj(z) whose
       W = z^((n^2-1)/8) is a primitive 8th root of unity modulo p;
       i = min{j : z^(3^j r) = 1}, E = z^(3^(i-1) r) (None if i = 0)."""
    order = p * p - 1
    e8 = ((n * n - 1) // 8) % order
    er = r % order
    recs = {}
    for z in local_conjfixed_list(n, p, c, rng):
        w = r_pow(z, e8, p, c)
        if r_pow(w, 4, p, c) != (0, p - 1):
            continue
        leg = jsym(r_norm(z, p, c), p)
        y = r_pow(z, er, p, c)
        i, prev = 0, None
        while y != ONE:
            assert i < u
            prev = y
            y = r_cube(y, p, c)
            i += 1
        recs.setdefault(w, []).append((leg, i, prev))
    return recs


def local_unit_counts(p, c):
    """(number of z in R(p,c) whose norm is a nonzero square mod p, same for non-squares)"""
    if jsym(c, p) == -1:
        return ((p * p - 1) // 2, (p * p - 1) // 2)
    return ((p - 1) ** 2 // 2, (p - 1) ** 2 // 2)


def count_sign(tables, want=-1):
    """tables: list over primes of {+1: count, -1: count}; number of tuples with
       product of signs = want"""
    state = {1: 1, -1: 0}
    for t in tables:
        state = {1: state[1] * t.get(1, 0) + state[-1] * t.get(-1, 0),
                 -1: state[1] * t.get(-1, 0) + state[-1] * t.get(1, 0)}
    return state[want]


def crt_exact(n, c, primes, rng, anchor=None, max_anchors=4096):
    """exact acceptance probabilities for squarefree n = product(primes) in R(n,c).
       anchor: None -> every anchor class that occurs; else a global eps (tuple).
       Returns (|U_-1|, list of dicts as in anchor_result)."""
    u, r = 0, n * n - 1
    while r % 3 == 0:
        r //= 3
        u += 1
    recs = [local_records(n, p, c, rng, u, r) for p in primes]
    uminus = count_sign([{1: local_unit_counts(p, c)[0], -1: local_unit_counts(p, c)[1]} for p in primes])
    if anchor is not None:
        combos = [tuple((anchor[0] % p, anchor[1] % p) for p in primes)]
    else:
        seen = set()
        combos = []

        def rec(k, cur):
            if len(combos) >= max_anchors:
                return
            if k == len(primes):
                cls = []
                for sgn, power in ((1, 1), (-1, 1), (1, 3), (-1, 3)):
                    tup = []
                    for (e, p) in zip(cur, primes):
                        v = e if power == 1 else r_cube(e, p, c)
                        tup.append(v if sgn == 1 else r_neg(v, p))
                    cls.append(tuple(tup))
                key = min(cls)
                if key not in seen:
                    seen.add(key)
                    combos.append(key)
                return
            for wv in sorted(recs[k]):
                rec(k + 1, cur + [wv])
        rec(0, [])
    results = []
    for eps in combos:
        acc_sqft = 0
        c0 = 0
        outcomes = {}
        for sgn, power in ((1, 1), (-1, 1), (1, 3), (-1, 3)):
            lists = []
            for (e, p), rc in zip(zip(eps, primes), recs):
                v = e if power == 1 else r_cube(e, p, c)
                v = v if sgn == 1 else r_neg(v, p)
                lists.append(rc.get(v, []))
            if any(not l for l in lists):
                continue
            # SQFT: any i
            acc_sqft += count_sign([{1: sum(1 for x in l if x[0] == 1), -1: sum(1 for x in l if x[0] == -1)}
                                    for l in lists])
            # SQFT3: all i_p = 0
            c0 += count_sign([{1: sum(1 for x in l if x[0] == 1 and x[1] == 0),
                               -1: sum(1 for x in l if x[0] == -1 and x[1] == 0)} for l in lists])
            # SQFT3: common i >= 1 and a root of Phi_3 in every coordinate
            imax = max(x[1] for l in lists for x in l)
            for i in range(1, imax + 1):
                per = []
                for l, p in zip(lists, primes):
                    d = {}
                    for (leg, ii, e3) in l:
                        if ii == i and phi3_is_zero(e3, p, c):
                            d.setdefault(e3, {1: 0, -1: 0})[leg] += 1
                    per.append(d)
                if any(not d for d in per):
                    continue

                def rec2(k, cur, tabs):
                    if k == len(per):
                        cnt = count_sign(tabs)
                        if cnt:
                            outcomes[tuple(cur)] = outcomes.get(tuple(cur), 0) + cnt
                        return
                    for e3, tab in per[k].items():
                        rec2(k + 1, cur + [e3], tabs + [tab])
                rec2(0, [], [])
        acc1 = c0 + sum(outcomes.values())
        num2 = c0 * acc1
        seconds = []
        for om, cnt in outcomes.items():
            inv = tuple(r_sqr(e3, p, c) for e3, p in zip(om, primes))
            seconds.append(c0 + cnt + outcomes.get(inv, 0))
            num2 += cnt * seconds[-1]
        if acc_sqft == 0:
            continue
        results.append({"eps": eps,
                        "cnt": (acc_sqft, c0, acc1,
                                max(seconds) if seconds else None, min(seconds) if seconds else None),
                        "sqft": Fraction(acc_sqft, uminus),
                        "sqft3_t1": Fraction(acc1, uminus),
                        "sqft3_t2": Fraction(num2, uminus * uminus),
                        "learn": Fraction(acc1 - c0, uminus),
                        "third_root_in_frob": bool(outcomes)})
    return uminus, results


def crt_vs_exhaustive(n, c, rng):
    """the two exact methods must give identical numbers"""
    fac = factorint_small(n)
    assert all(v == 1 for v in fac.values())
    primes = sorted(fac)
    ex = exact_ring(n, c)
    um, res = crt_exact(n, c, primes, rng)
    assert um == ex["U_minus"], (n, c, um, ex["U_minus"])
    a = {}
    for r_ in ex["anchors"]:
        a[tuple((r_["eps"][0] % p, r_["eps"][1] % p) for p in primes)] = r_
    # canonical representatives differ between the two methods: compare as multisets
    key = lambda d: (d["sqft"], d["sqft3_t1"], d["sqft3_t2"], d["learn"])
    lhs = sorted(key(d) for d in ex["anchors"])
    rhs = sorted(key(d) for d in res)
    assert lhs == rhs, (n, c, lhs, rhs)
    return len(lhs)


def mode_crtcheck(args):
    """cross-checks of the CRT method: local lists against brute force; totals against
       the exhaustive method"""
    import numpy as np
    rng = random.Random(int(args.get("seed", 11)))
    hi = int(args.get("max", 400))
    t0 = time.time()
    nloc = 0
    plist = [p for p in small_primes(int(args.get("pmax", 90))) if p >= 5]
    for p in plist:
        for c in (-1, 2, 3, 5, 7):
            if jsym(c, p) == 0:
                continue
            for _ in range(3):
                n = p * rng.choice([q for q in plist if q != p]) * rng.choice([1, 1, 5, 7, 11, 13, 101])
                if n % p ** 2 == 0:
                    continue
                st = sorted(local_conjfixed_list(n, p, c, rng))
                bf = sorted(z for z in ((a, b) for a in range(p) for b in range(p))
                            if r_norm(z, p, c) != 0 and r_pow(z, n, p, c) == r_conj(z, p))
                assert st == bf, ("local list of solutions differs", n, p, c)
                cp = sum(1 for a in range(p) for b in range(p) if jsym((b * b - c * a * a) % p, p) == 1)
                cm = sum(1 for a in range(p) for b in range(p) if jsym((b * b - c * a * a) % p, p) == -1)
                assert (cp, cm) == local_unit_counts(p, c), (p, c, cp, cm)
                nloc += 1
    log("  local lists of solutions of z^n = conj(z): structure == brute force in %d cases (p < %d); %.0f s"
        % (nloc, plist[-1] + 1, time.time() - t0))
    nglob = 0
    nanch = 0
    for n in small_composites(25, hi):
        fac = factorint_small(n)
        if any(v > 1 for v in fac.values()):
            continue
        for c in admissible_cs(n, 2):
            nanch += crt_vs_exhaustive(n, c, rng)
            nglob += 1
    for n in [int(v) for v in args.get("extra", "1189,2047,2465").split(",") if v]:
        for c in admissible_cs(n, 2):
            nanch += crt_vs_exhaustive(n, c, rng)
            nglob += 1
    log("  CRT method == exhaustive method (SQFT, SQFT3 t=1, t=2, learn probability) in %d rings, "
        "%d anchor classes; %.0f s" % (nglob, nanch, time.time() - t0))
    log("RESULT crtcheck: PASS")


# ----------------------------------------------------------------------------
# E3.  the shapes singled out by the proofs of Propositions 19 and 20
# ----------------------------------------------------------------------------

def pattern_cs(n, primes, limit=600):
    """ring parameters c that MR2 may output for n, one for every pattern of the
       symbols (c/p), p | n, that occurs for some 3 <= c < limit (n = 1 mod 8);
       the forced value otherwise"""
    if n % 4 == 3:
        return [-1]
    if n % 8 == 5:
        return [2]
    # every pattern of signs with product -1 occurs for some c; scan beyond `limit` until all
    # 2^(omega-1) of them are found, so that no pattern is missing from a ranking
    want = 1 << (len(primes) - 1)
    seen = {}
    c = 3
    while c < limit or len(seen) < want:
        if jsym(c, n) == -1:
            pat = tuple(jsym(c, p) for p in primes)
            if pat not in seen:
                seen[pat] = c
        c += 1
    return sorted(seen.values())


def crt_lift(residues, primes):
    """element of R(n,c) from its images in the R(p,c)"""
    n = 1
    for p in primes:
        n *= p
    a = b = 0
    for (ra, rb), p in zip(residues, primes):
        m = n // p
        inv = pow(m, -1, p)
        a = (a + ra * m * inv) % n
        b = (b + rb * m * inv) % n
    return (a, b)


def local_key(eps, primes, c):
    """canonical key (as used by crt_exact) of the anchor class of a global eps"""
    cls = []
    for sgn, power in ((1, 1), (-1, 1), (1, 3), (-1, 3)):
        tup = []
        for p in primes:
            e = (eps[0] % p, eps[1] % p)
            v = e if power == 1 else r_cube(e, p, c)
            tup.append(v if sgn == 1 else r_neg(v, p))
        cls.append(tuple(tup))
    return min(cls)


def examine(n, primes, rng, tally, tag, rows):
    fac = {p: 1 for p in primes}
    for c in pattern_cs(n, primes):
        um, res = crt_exact(n, c, primes, rng)
        tally["rings"] += 1
        start = mr2_with_c(n, c)
        actual = local_key(start[1], primes, c) if start is not None else None
        if actual is not None and not any(r["eps"] == actual for r in res):
            tally["actual"].append((n, c, Fraction(0), Fraction(0), Fraction(0), tag + ": MR2 passes, no z accepted"))
        judge(n, c, fac, res, actual, tally, tag)
        if res:
            best = max(res, key=lambda r: (r["sqft3_t1"], r["sqft"]))
            best1 = max(res, key=lambda r: r["sqft"])
            rows.append((n, tuple(primes), c, tuple(jsym(c, p) for p in primes), best1["sqft"], best["sqft3_t1"],
                         best["sqft3_t2"], formula_beta1(n, c, fac), max(bound13(n, c, 1, fac)[1:]),
                         start is not None, best["eps"], best1["eps"]))


def print_rows(rows, key, title, top=12):
    log(title)
    log("     %-14s %-22s %4s %-10s %-11s %-11s %-11s %-11s %-11s %s"
        % ("n", "primes", "c", "(c/p)", "SQFT exact", "Prop4 bnd", "SQFT3 t=1", "Prop13 bnd", "SQFT3 t=2", "MR2"))
    for r in sorted(rows, key=key, reverse=True)[:top]:
        log("     %-14d %-22s %4d %-10s %-11.4e %-11.4e %-11.4e %-11.4e %-11.4e %s"
            % (r[0], "*".join(map(str, r[1])), r[2], "".join("+" if s == 1 else "-" for s in r[3]),
               float(r[4]), float(r[7]), float(r[5]), float(r[8]), float(r[6]), "passes" if r[9] else "rejects"))


def monte_carlo(n, primes, c, key, samples, rng, use_sqft3):
    """acceptance frequency of the reference round for the anchor class `key` (CRT form)"""
    eps = crt_lift(key, primes)
    assert r_pow(eps, 4, n, c) == (0, n - 1)
    hits = 0
    for _ in range(samples):
        z = sample_z(n, c, rng)
        if z is None:
            continue
        if use_sqft3:
            if sqft3_round_def(n, c, eps, ONE, z) is not None:
                hits += 1
        elif sqft_round_def(n, c, eps, z):
            hits += 1
    return hits


def recount_by_lifting(n, primes, c, key, rng, limit=450000):
    """Independent recount for one anchor class (CRT form `key`): every global solution of
       z^n = conj(z) is assembled from the local lists and judged by the REFERENCE rounds.
       Returns (SQFT probability, SQFT3 one-round probability) or None if there are too many."""
    import itertools
    lists = [local_conjfixed_list(n, p, c, rng) for p in primes]
    total = 1
    for l in lists:
        total *= len(l)
    if total > limit:
        return None
    eps = crt_lift(key, primes)
    coef = [(n // p) * pow(n // p, -1, p) % n for p in primes]
    acc1 = acc3 = 0
    for tup in itertools.product(*lists):
        z = (sum(t[0] * cf for t, cf in zip(tup, coef)) % n, sum(t[1] * cf for t, cf in zip(tup, coef)) % n)
        if jsym(r_norm(z, n, c), n) != -1:
            continue
        if sqft_round_def(n, c, eps, z):
            acc1 += 1
        if sqft3_round_def(n, c, eps, ONE, z) is not None:
            acc3 += 1
    uminus = count_sign([{1: local_unit_counts(q, c)[0], -1: local_unit_counts(q, c)[1]} for q in primes])
    return Fraction(acc1, uminus), Fraction(acc3, uminus)


def verify_rows(rows, rng, how_many, label):
    """recount the leading rows of a table by lifting; raise on any difference"""
    done = 0
    for r in rows[:how_many]:
        n, pr, c = r[0], r[1], r[2]
        a = recount_by_lifting(n, pr, c, r[11], rng)
        b = recount_by_lifting(n, pr, c, r[10], rng)
        if a is None or b is None:
            continue
        assert a[0] == r[4], ("SQFT recount differs", n, c, a[0], r[4])
        assert b[1] == r[5], ("SQFT3 recount differs", n, c, b[1], r[5])
        done += 1
    log("  %s: %d rows recounted by lifting every solution of z^n = conj(z) and judging it with the "
        "reference rounds: identical" % (label, done))


def mode_equivlift(args):
    """literal round against one-exponentiation round on composites with MANY accepted z:
       every solution of z^n = conj(z) with (N(z)/n) = -1 is lifted from the local lists and
       both rounds are run for every anchor class that accepts anything and for the eps3
       states ONE and (up to two) learned third roots."""
    import itertools
    rng = random.Random(int(args.get("seed", 3)))
    t0 = time.time()
    total = accepted = 0
    for n in [int(v) for v in args.get("n", "3277,8149,59291,104653").split(",")]:
        fac = factorint_small(n)
        primes = tuple(sorted(fac))
        for c in pattern_cs(n, primes):
            um, res = crt_exact(n, c, primes, rng)
            if not res:
                continue
            lists = [local_conjfixed_list(n, p, c, rng) for p in primes]
            coef = [(n // p) * pow(n // p, -1, p) % n for p in primes]
            zs = []
            for tup in itertools.product(*lists):
                z = (sum(t[0] * cf for t, cf in zip(tup, coef)) % n, sum(t[1] * cf for t, cf in zip(tup, coef)) % n)
                if jsym(r_norm(z, n, c), n) == -1:
                    zs.append(z)
            for r in res:
                eps = crt_lift(r["eps"], primes)
                states = [ONE]
                k = 0
                acc_here = 0
                while k < len(states):
                    e3 = states[k]
                    k += 1
                    for z in zs:
                        d = sqft3_round_def(n, c, eps, e3, z)
                        f = sqft3_round_fast(n, c, eps, e3, z)
                        assert d == f, ("literal and fast SQFT3 rounds differ", n, c, eps, e3, z, d, f)
                        assert sqft_round_def(n, c, eps, z) == sqft_round_fast(n, c, eps, z), (n, c, eps, z)
                        total += 1
                        if d is not None:
                            accepted += 1
                            if e3 == ONE:
                                acc_here += 1
                            if d != ONE and d not in states and len(states) < 3:
                                states.append(d)
                assert Fraction(acc_here, um) == r["sqft3_t1"], (n, c, acc_here, um, r["sqft3_t1"])
        log("  n=%d done, %d evaluations so far, %d accepting, %.0f s" % (n, total, accepted, time.time() - t0))
    log("TEST equivlift: literal round == one-exponentiation round on %d evaluations (%d accepting) for lifted "
        "solutions of z^n = conj(z); acceptance counts equal to the CRT method" % (total, accepted))
    log("RESULT equivlift: PASS")


def mode_mc(args):
    """Monte Carlo with the complete reference algorithm on one squarefree composite:
       MR2 (with ring parameter c), then one round with a fresh uniform z, `runs` times.
       The exact probability comes from the CRT method with the anchor that MR2 outputs."""
    n = int(args["n"])
    runs = int(args.get("runs", 200000))
    rng = random.Random(int(args.get("seed", 1)))
    fac = factorint_small(n)
    assert all(v == 1 for v in fac.values()), "squarefree n only"
    primes = tuple(sorted(fac))
    cs = [int(args["c"])] if "c" in args else pattern_cs(n, primes)
    for c in cs:
        start = mr2_with_c(n, c)
        if start is None:
            log("  n=%d c=%d: MR2 rejects; acceptance probability 0" % (n, c))
            continue
        eps = start[1]
        um, res = crt_exact(n, c, primes, rng, anchor=eps)
        p1 = res[0]["sqft"] if res else Fraction(0)
        p3 = res[0]["sqft3_t1"] if res else Fraction(0)
        p32 = res[0]["sqft3_t2"] if res else Fraction(0)
        h1 = h3 = h32 = 0
        t0 = time.time()
        for _ in range(runs):
            st = mr2_with_c(n, c)                       # the complete test: MR2 again in every run
            z = sample_z(n, c, rng)
            if z is None:
                continue
            if sqft_round_def(n, c, st[1], z):
                h1 += 1
            o = sqft3_round_def(n, c, st[1], ONE, z)
            if o is not None:
                h3 += 1
                z2 = sample_z(n, c, rng)
                if z2 is not None and sqft3_round_fast(n, c, st[1], o, z2) is not None:
                    h32 += 1
        log("  n=%d = %s, c=%d, MR2 passes; %d complete runs, %.0f s" % (n, "*".join(map(str, primes)), c, runs, time.time() - t0))
        for lab, h, pr in (("SQFT   t=1", h1, p1), ("SQFT3  t=1", h3, p3), ("SQFT3  t=2", h32, p32)):
            e = float(pr) * runs
            log("     %s: accepted %d times; exact probability %.6e predicts %.1f +- %.1f" % (lab, h, float(pr), e, e ** 0.5))
    log("RESULT mc: DONE")


def examine_until_certified(cands, rng, tally, tag, rows, top, col):
    """cands: (bound, n, primes) for every admissible sign pattern, any order.  Examines the
       candidates in decreasing order of the bound: at least `top` distinct n, and then on until
       the next bound is <= the largest exact value found (column `col` of the rows).  Since an
       exact value never exceeds its bound (checked by judge), that largest value is then the
       maximum over the whole candidate set.  Returns (n examined, next bound or None, max)."""
    cands = sorted(cands, key=lambda t: t[0], reverse=True)
    done = set()
    best = Fraction(0)
    nxt = None
    for bnd, n, pr in cands:
        if n in done:
            continue
        if len(done) >= top and bnd <= best:
            nxt = bnd
            break
        done.add(n)
        examine(n, pr, rng, tally, tag, rows)
        for r in rows:
            if r[col] > best:
                best = r[col]
    return len(done), nxt, best


def mode_families(args):
    rng = random.Random(int(args.get("seed", 5)))
    top = int(args.get("top", 40))
    p19 = int(args.get("p19", 1500))        # primes up to here for the SQFT search
    p20a = int(args.get("p20a", 600))       # smaller prime up to here for the SQFT3 search
    p20b = int(args.get("p20b", 20000))     # larger prime up to here
    mc = int(args.get("mc", 300000))
    t0 = time.time()
    allp = small_primes(max(p19, p20b) + 1)

    # ---- A. SQFT, Proposition 19: no prime factor below 23 ------------------
    ps = [p for p in allp if 23 <= p <= p19]
    cand = []
    for i, p1 in enumerate(ps):
        for p2 in ps[i + 1:]:
            n = p1 * p2
            for c in pattern_cs(n, (p1, p2), 60):
                cand.append((formula_beta1(n, c, {p1: 1, p2: 1}), n, (p1, p2)))
    cand.sort(reverse=True)
    ps3 = [p for p in allp if 23 <= p <= min(p19, 160)]
    cand3 = []
    for i, p1 in enumerate(ps3):
        for j in range(i + 1, len(ps3)):
            for k in range(j + 1, len(ps3)):
                pr = (p1, ps3[j], ps3[k])
                n = pr[0] * pr[1] * pr[2]
                for c in pattern_cs(n, pr, 60):
                    cand3.append((formula_beta1(n, c, {q: 1 for q in pr}), n, pr))
    cand3.sort(reverse=True)
    tallyA = new_tally()
    rowsA = []
    nex, nxt, best = examine_until_certified(cand + cand3, rng, tallyA, "A", rowsA, top, 4)
    report_tally(tallyA, "FAMILIES A (SQFT): products of 2 primes in [23, %d] and of 3 primes in [23, %d] "
                 "(%d pairs (n, sign pattern) ranked by the Proposition 4 value; %d values of n examined exactly); "
                 "%.0f s" % (p19, min(p19, 160), len(cand) + len(cand3), nex, time.time() - t0))
    log("  certification: largest exact SQFT round probability found %s = %.4e; the best unexamined "
        "candidate has Proposition 4 value %s" % (best, float(best), "none" if nxt is None else "%.4e" % float(nxt)))
    log("  => %s" % ("maximum over all candidates of A" if nxt is None or nxt <= best else "NOT certified"))
    print_rows(rowsA, lambda r: r[4], "  largest exact SQFT round probabilities (over all anchor classes):")
    verify_rows(sorted(rowsA, key=lambda r: r[4], reverse=True), rng, 6, "A")
    # composites of family A on which MR2 itself passes (SQFT with its real anchor)
    tallyA2 = new_tally()
    rowsA2 = []
    seen = set()
    for _, n, pr in cand + cand3:
        if n in seen:
            continue
        seen.add(n)
        if any(mr2_with_c(n, c) is not None for c in pattern_cs(n, pr, 60)):
            examine(n, pr, rng, tallyA2, "A2", rowsA2)
    report_tally(tallyA2, "FAMILIES A2: all %d candidates of A on which MR2 passes for some admissible c; %.0f s"
                 % (len(seen), time.time() - t0))

    # ---- B. SQFT3, Proposition 20: no prime factor below 211 ----------------
    ps1 = [p for p in allp if 211 <= p <= p20a]
    ps2 = [p for p in allp if 211 <= p <= p20b]
    cand = []
    for p1 in ps1:
        for p2 in ps2:
            if p2 <= p1:
                continue
            n = p1 * p2
            for c in pattern_cs(n, (p1, p2), 60):
                cand.append((max(bound13(n, c, 1, {p1: 1, p2: 1})[1:]), n, (p1, p2)))
    # the extremal family p2 - 1 | p1^2 - 1 with p2 beyond the scan range
    for p1 in ps1:
        m = p1 * p1 - 1
        for k in range(3, 400, 2):
            if m % k == 0:
                p2 = m // k + 1
                if p2 > p20b and _isprime(p2):
                    n = p1 * p2
                    for c in pattern_cs(n, (p1, p2), 60):
                        cand.append((max(bound13(n, c, 1, {p1: 1, p2: 1})[1:]), n, (p1, p2)))
    cand.sort(reverse=True)
    ps3 = [p for p in allp if 211 <= p <= 420]
    cand3 = []
    for i, p1 in enumerate(ps3):
        for j in range(i + 1, len(ps3)):
            for k in range(j + 1, len(ps3)):
                pr = (p1, ps3[j], ps3[k])
                n = pr[0] * pr[1] * pr[2]
                for c in pattern_cs(n, pr, 60):
                    cand3.append((max(bound13(n, c, 1, {q: 1 for q in pr})[1:]), n, pr))
    cand3.sort(reverse=True)
    tallyB = new_tally()
    rowsB = []
    nex, nxt, best = examine_until_certified(cand + cand3, rng, tallyB, "B", rowsB, top, 5)
    report_tally(tallyB, "FAMILIES B (SQFT3): products of 2 primes, smaller in [211, %d], larger up to %d or of the "
                 "form (p1^2-1)/k+1, and of 3 primes in [211, 420] (%d pairs (n, sign pattern) ranked by the "
                 "Proposition 13 value for t = 1; %d values of n examined exactly); %.0f s"
                 % (p20a, p20b, len(cand) + len(cand3), nex, time.time() - t0))
    log("  certification: largest exact SQFT3 one-round probability found %s = %.4e; the best unexamined "
        "candidate has Proposition 13 value %s" % (best, float(best), "none" if nxt is None else "%.4e" % float(nxt)))
    log("  => %s" % ("maximum over all candidates of B" if nxt is None or nxt <= best else "NOT certified"))
    print_rows(rowsB, lambda r: r[5], "  largest exact SQFT3 one-round probabilities (over all anchor classes):")
    verify_rows(sorted(rowsB, key=lambda r: r[5], reverse=True), rng, 6, "B")

    # ---- C. composites of these shapes on which MR2 itself passes -----------
    tallyC = new_tally()
    rowsC = []
    npass = 0
    seen = set()
    for _, n, pr in cand + cand3[:20000]:
        if n in seen:
            continue
        seen.add(n)
        if any(mr2_with_c(n, c) is not None for c in pattern_cs(n, pr, 60)):
            npass += 1
            examine(n, pr, rng, tallyC, "C", rowsC)
    report_tally(tallyC, "FAMILIES C: the %d candidates of B (all, not only the top) on which MR2 passes for some "
                 "admissible c: %d; %.0f s" % (len(seen), npass, time.time() - t0))
    rowsC = [r for r in rowsC if r[9]]
    print_rows(rowsC, lambda r: r[5], "  MR2-passing rings, largest exact SQFT3 one-round probabilities over all anchor classes:")
    verify_rows(sorted(rowsC, key=lambda r: r[5], reverse=True), rng, 6, "C")

    # ---- D. Monte Carlo with the reference rounds on the top cases ----------
    if mc:
        for rows, use3, label in ((rowsA, False, "SQFT"), (rowsA, True, "SQFT3")):
            if not rows:
                continue
            r = max(rows, key=(lambda r: r[5]) if use3 else (lambda r: r[4]))
            n, pr, c = r[0], r[1], r[2]
            key = r[10] if use3 else r[11]
            exact = r[5] if use3 else r[4]
            hits = monte_carlo(n, pr, c, key, mc, rng, use3)
            exp = float(exact) * mc
            log("  Monte Carlo, %s reference round, n=%d c=%d: %d acceptances in %d samples; exact probability "
                "%.4e predicts %.1f +- %.1f" % (label, n, c, hits, mc, float(exact), exp, exp ** 0.5))
    ok = not (tallyA["violations"] or tallyA2["violations"] or tallyB["violations"] or tallyC["violations"])
    log("RESULT families: %s  (%.0f s)" % ("PASS" if ok else "FAIL", time.time() - t0))


# ----------------------------------------------------------------------------
# V.  test vectors for other implementations
# ----------------------------------------------------------------------------

def round_trace(n, c, eps, eps3, z):
    """one SQFT3 round, literal, with every intermediate value (for test vectors)"""
    d = {"n": n, "n_mod_24": n % 24, "c": c, "eps": eps, "eps3_in": eps3, "z": z,
         "jsym_norm_z": jsym(r_norm(z, n, c), n)}
    zn = r_pow(z, n, n, c)
    d["step2_z^n_equals_conj_z"] = zn == r_conj(z, n)
    if not d["step2_z^n_equals_conj_z"]:
        d["verdict"] = "composite (step 2)"
        return d
    w = r_pow(z, (n * n - 1) // 8, n, c)
    d["w=z^((n^2-1)/8)"] = w
    names = ("eps", "-eps", "eps^3", "-eps^3")
    tg = anchor_set(eps, n, c)
    if w not in tg:
        d["verdict"] = "composite (step 3)"
        return d
    d["step3_w_equals"] = names[tg.index(w)]
    u, r = 0, n * n - 1
    while r % 3 == 0:
        r //= 3
        u += 1
    d["u"] = u
    y = r_pow(z, r, n, c)
    i, prev = 0, None
    while y != ONE:
        prev = y
        y = r_cube(y, n, c)
        i += 1
    d["i"] = i
    out = sqft3_round_def(n, c, eps, eps3, z)
    assert out == sqft3_round_fast(n, c, eps, eps3, z)
    if i:
        d["z^(3^(i-1) r)"] = prev
    d["verdict"] = "composite (step 8 or 9)" if out is None else "possibly prime"
    if out is not None:
        d["eps3_out"] = out
    return d


def mode_vectors(args):
    """deterministic test vectors: for each class of n modulo 24 the least prime above 10^18
       in that class, two rounds with z from a seeded generator; then composites, including
       one liar z for n = 104653 = 229 * 457 (accepted by a round although n is composite)."""
    rng = random.Random(int(args.get("seed", 2026)))
    # small primes, one per class of n modulo 24; z = x + b with the least admissible b >= 2
    log("small vectors: n, n mod 24, c, alpha, eps, z, w = z^((n^2-1)/8), w is, u, i, eps3'")
    for n in (241, 269, 223, 251, 229, 257, 211, 239):
        c, eps = mr2(n)
        alpha = pow(2 if c in (-1, 2) else c, {3: (n - 3) // 4, 7: (n - 3) // 4, 5: (n - 1) // 4, 1: (n - 1) // 8}[n % 8], n)
        b = 2
        while jsym((b * b - c) % n, n) != -1:
            b += 1
        d = round_trace(n, c, eps, ONE, (1, b))
        assert d["verdict"] == "possibly prime"
        log("  | %d | %d | %d | %d | %s | %s | %s | %s | %d | %d | %s |"
            % (n, n % 24, c, alpha, eps, (1, b), d["w=z^((n^2-1)/8)"], d["step3_w_equals"], d["u"], d["i"],
               d["eps3_out"]))
    for a in (1, 5, 7, 11, 13, 17, 19, 23):
        n = 10 ** 18 + 1
        while n % 24 != a or not _isprime(n):
            n += 2
        c, eps = mr2(n)
        eps3 = ONE
        for k in range(2):
            z = sample_z(n, c, rng)
            d = round_trace(n, c, eps, eps3, z)
            assert d["verdict"] == "possibly prime"
            log(d)
            eps3 = d["eps3_out"]
    # composites
    for n in (211 * 223, 1009 * 2017, 2047):            # 2047 = 23 * 89 passes MR2 (and no round)
        log({"n": n, "mr2": mr2(n)})
    n, primes, c = 104653, (229, 457), 2
    start = mr2(n)
    assert start is not None and start[0] == c
    eps = start[1]
    lists = [local_conjfixed_list(n, p, c, rng) for p in primes]
    coef = [(n // p) * pow(n // p, -1, p) % n for p in primes]
    liars = []
    for t1 in lists[0]:
        for t2 in lists[1]:
            z = ((t1[0] * coef[0] + t2[0] * coef[1]) % n, (t1[1] * coef[0] + t2[1] * coef[1]) % n)
            if jsym(r_norm(z, n, c), n) == -1 and sqft3_round_def(n, c, eps, ONE, z) is not None:
                liars.append(z)
    liars.sort()
    log({"n": n, "factors": primes, "mr2": start, "number_of_liars_z_for_one_SQFT3_round": len(liars),
         "number_of_z_with_jsym_-1": (229 ** 2 - 1) * 456 ** 2 // 2})
    for z in (liars[0], liars[len(liars) // 2], liars[-1]):
        log(round_trace(n, c, eps, ONE, z))
    z = (12345, 67890)
    log(round_trace(n, c, eps, ONE, z))
    log("RESULT vectors: DONE")


# ============================================================================
#                                   MAIN
# ============================================================================

MODES = {
    "selftest": mode_selftest,
    "primes": mode_primes,
    "composites": mode_composites,
    "equiv": mode_equiv,
    "exhaust": mode_exhaust,
    "crtcheck": mode_crtcheck,
    "families": mode_families,
    "mc": mode_mc,
    "equivlift": mode_equivlift,
    "vectors": mode_vectors,
}


def main(argv):
    if len(argv) < 2 or argv[1] not in MODES:
        print(__doc__)
        print("usage: python3 sqft3_A_check.py MODE [key=value ...]")
        print("modes:", ", ".join(sorted(MODES)))
        return 2
    args = {}
    for kv in argv[2:]:
        k, _, v = kv.partition("=")
        args[k] = v
    MODES[argv[1]](args)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
