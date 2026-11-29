#!/usr/bin/env python3
"""Reference arithmetic for the prime/composite fuzz of a4v2 (review/claude-primefuzz).

Pure Python, no third-party modules.  The label of every input comes from is_prime():
  n < 3317044064679887385961981 : Miller-Rabin with the first 13 prime bases (deterministic
                                  below that bound, Sorenson-Webster 2015)
  larger n                      : BPSW (strong base 2 + strong Lucas, Selfridge parameters)
                                  followed by further fixed strong bases
a4v2 itself is never used to find or to label an input.
"""
import math
import sys

sys.set_int_max_str_digits(0)


def sieve(limit):
    bs = bytearray([1]) * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(limit) + 1):
        if bs[i]:
            bs[i * i::i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(limit + 1) if bs[i]]


PRIMES = sieve(1 << 20)                      # all primes below 2^20 (the table of a4v2 has the odd ones)
PRIMES_2K = [p for p in PRIMES if p < 2000]
SMALL_SET = set(PRIMES_2K)
PROD_2K = math.prod(PRIMES_2K)
ODD_PRIMES = PRIMES[1:]
DET_LIMIT = 3317044064679887385961981
DET_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd n > 0."""
    a %= n
    t = 1
    while a:
        while not a & 1:
            a >>= 1
            if n & 7 in (3, 5):
                t = -t
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def strong_prp(n, a):
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
        if x == 1:
            return False
    return False


def strong_lucas(n):
    """Strong Lucas probable prime test, Selfridge's parameters (method A). n odd, no small factor."""
    r = math.isqrt(n)
    if r * r == n:
        return False
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1:
            break
        if j == 0 and abs(D) % n != 0:
            return False
        D = -(D + 2) if D > 0 else -(D - 2)
    P, Q = 1, (1 - D) // 4
    d = n + 1
    s = (d & -d).bit_length() - 1
    d >>= s
    inv2 = (n + 1) // 2
    U, V, Qk = 1, P, Q % n
    for bit in bin(d)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            U, V = (P * U + V) * inv2 % n, (D * U + P * V) * inv2 % n
            Qk = Qk * Q % n
    if U == 0 or V == 0:
        return True
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def is_prime(n):
    """The reference label."""
    if n < 2:
        return False
    if math.gcd(n, PROD_2K) != 1:
        return n in SMALL_SET
    if n < 4000000:
        return True
    if n < DET_LIMIT:
        return all(strong_prp(n, a) for a in DET_BASES)
    if not strong_prp(n, 2) or not strong_lucas(n):
        return False
    extra = (3, 5, 7, 11) if n.bit_length() <= 1100 else (3,)
    return all(strong_prp(n, a) for a in extra)


def is_prime_fast(n):
    """Same answer as is_prime, with a cheap Fermat filter first (used in searches)."""
    if n < 4000000:
        return is_prime(n)
    if math.gcd(n, PROD_2K) != 1:
        return False
    if pow(2, n - 1, n) != 1:
        return False
    return is_prime(n)


def next_prime(n):
    n += 1
    if n <= 2:
        return 2
    n |= 1
    while not is_prime_fast(n):
        n += 2
    return n


def prev_prime(n):
    n -= 1
    if n < 2:
        return None
    if n == 2:
        return 2
    if not n & 1:
        n -= 1
    while n > 2 and not is_prime_fast(n):
        n -= 2
    return n


def val(n, q):
    v = 0
    while n % q == 0:
        n //= q
        v += 1
    return v


def anchor_bound(bits):
    """The trial-division bound of a4v2 (anchor_bound in a4v2.c)."""
    b = bits * bits / 48.0
    if b < 2048:
        b = 2048
    if b > 1048576:
        b = 1048576
    return int(b)


def small_primes_dividing(m, bound):
    out = []
    for p in PRIMES:
        if p > bound:
            break
        if m % p == 0:
            out.append(p)
    return out


def crt(residues, moduli):
    """x mod prod(moduli) with x = r_i mod m_i (pairwise coprime moduli)."""
    x, M = 0, 1
    for r, m in zip(residues, moduli):
        t = (r - x) * pow(M, -1, m) % m
        x += M * t
        M *= m
    return x % M, M


# ---- the parameters a4v2 derives from n (a4_decide): base a, discriminant c, fixed element t + X
def a4_base(n):
    """least prime a < 4096 with (a/n) = -1, or 0."""
    for p in PRIMES:
        if p >= 4096:
            return 0
        if jacobi(p, n) == -1:
            return p
    return 0


def a4_params(n):
    a = a4_base(n)
    c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else a
    t = 0
    if c:
        for tt in range(2 if c == -1 else 1, 4096):
            if jacobi(tt * tt - c, n) == -1:
                t = tt
                break
    return a, c, t


# ---- R = (Z/n)[X]/(X^2 - c)
def ext_mul(x, y, c, n):
    return ((x[0] * y[0] + c * x[1] * y[1]) % n, (x[0] * y[1] + x[1] * y[0]) % n)


def ext_pow(x, e, c, n):
    r = (1, 0)
    while e:
        if e & 1:
            r = ext_mul(r, x, c, n)
        x = ext_mul(x, x, c, n)
        e >>= 1
    return r


def torus_u0(n, c, t):
    """conj(z0)/z0 for z0 = t + X."""
    d = (t * t - c) % n
    inv = pow(d, -1, n)
    return ((t * t + c) * inv % n, (-2 * t) * inv % n)


def scalar_gap(n, q, a=None):
    """(v, j): q^v || n-1 and j least with (a^((n-1)/q^v))^(q^j) = 1 (prime n)."""
    if a is None:
        a = a4_base(n)
    v = val(n - 1, q)
    g = pow(a, (n - 1) // q ** v, n)
    j = 0
    while g != 1:
        g = pow(g, q, n)
        j += 1
    return v, j


def torus_gap(n, q):
    a, c, t = a4_params(n)
    if not t:
        return None
    v = val(n + 1, q)
    g = ext_pow(torus_u0(n, c, t), (n + 1) // q ** v, c, n)
    j = 0
    while g != (1, 0):
        g = ext_pow(g, q, c, n)
        j += 1
    return v, j


def selftest():
    # against the sieve below 2^20
    ps = set(PRIMES)
    for n in range(0, 200000):
        assert is_prime(n) == (n in ps), n
    import random
    rr = random.Random(7)
    for _ in range(20000):
        n = rr.randrange(1 << 20)
        assert is_prime_fast(n) == (n in ps), n
    # BPSW branch against the deterministic branch on numbers below the limit
    cnt = 0
    for _ in range(4000):
        n = rr.getrandbits(rr.choice((40, 64, 80))) | 1
        det = all(strong_prp(n, a) for a in DET_BASES) if math.gcd(n, PROD_2K) == 1 else n in SMALL_SET
        if math.gcd(n, PROD_2K) == 1:
            bp = strong_prp(n, 2) and strong_lucas(n)
            assert bp == det, n
            cnt += det
    # known values
    for p in (2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279):
        assert is_prime((1 << p) - 1), p
    for p in (11, 23, 29, 37, 41, 67, 257, 263):
        assert not is_prime((1 << p) - 1), p
    for n in (2047, 1373653, 25326001, 3215031751, 2152302898747, 3474749660383, 341550071728321,
              3825123056546413051, 318665857834031151167461, 3317044064679887385961981,
              561, 1105, 1729, 294409, 56052361, 118901521, 172947529, (1 << 32) + 1, (1 << 64) + 1, (1 << 128) + 1):
        assert not is_prime(n), n
    assert 3317044064679887385961981 == 1287836182261 * 2575672364521
    assert is_prime(1287836182261) and is_prime(2575672364521)
    assert is_prime((1 << 64) - 59) and is_prime((1 << 64) + 13) and is_prime((1 << 127) - 1)
    assert is_prime(10 ** 100 + 267) and not is_prime(10 ** 100 + 269)
    # Jacobi against Euler for primes
    for p in (3, 7, 101, 65537, 1000003):
        for a in range(1, 60):
            e = pow(a, (p - 1) // 2, p)
            assert jacobi(a, p) == (1 if e == 1 else -1 if e == p - 1 else 0)
    # extension arithmetic: z^n = conj(z) for prime n and (c/n) = -1
    for n in (10007, 1000003, (1 << 61) - 1, (1 << 64) - 59):
        a, c, t = a4_params(n)
        z = (rr.randrange(n), rr.randrange(1, n))
        zn = ext_pow(z, n, c, n)
        assert zn == (z[0], (-z[1]) % n), n
        u = torus_u0(n, c, t)
        assert ext_pow(u, n + 1, c, n) == (1, 0)
    print("pf_common selftest ok (%d primes in the BPSW cross-check)" % cnt)


if __name__ == "__main__":
    selftest()
