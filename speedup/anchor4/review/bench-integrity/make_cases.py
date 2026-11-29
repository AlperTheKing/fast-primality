#!/usr/bin/env python3
"""Small auxiliary inputs for the bench-integrity review (pure Python, seeded).

  make_cases.py fallback-composite   one 512-bit n = p*q, n = 3 mod 8, 3 || n+1, such that
                                     (n-1)/2 and (n+1)/12 have no prime factor below 2^13: A4
                                     hands it to SQFT3 before any chain (used to show what
                                     `bench` prints)
  make_cases.py squares BITS COUNT   odd perfect squares m^2 of exactly BITS bits with no prime
                                     factor below 2^20 (a4_decide stops after the screen)
  make_cases.py primes BITS COUNT SEED   random primes with the top bit set, selected with
                                     Miller-Rabin in Python (independent of A4)
"""
import math, random, sys

sys.set_int_max_str_digits(0)


def sieve(limit):
    s = bytearray([1]) * (limit + 1)
    s[0:2] = b'\0\0'
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(limit + 1) if s[i]]


def is_prime(n, rnd, rounds=24):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rnd.randrange(2, n - 1)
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


def rand_prime(bits, rnd):
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(n, rnd):
            return n


mode = sys.argv[1]
if mode == 'fallback-composite':
    # 3 always divides n-1 or n+1.  Take 3 || n+1 (one weak torus anchor) and nothing else
    # below the bound: every plan then costs more than SQFT3 and a4_decide leaves early.
    rnd = random.Random(20261128)
    P = math.prod(p for p in sieve(1 << 13) if p > 3)
    p = rand_prime(256, rnd)
    while True:
        q = rand_prime(256, rnd)
        n = p * q
        if (n.bit_length() == 512 and n % 8 == 3 and n % 9 in (2, 5)
                and math.gcd((n - 1) // 2, P) == 1 and math.gcd((n + 1) // 12, P) == 1):
            print(n)
            break
elif mode == 'squares':
    bits, count = int(sys.argv[2]), int(sys.argv[3])
    rnd = random.Random(7 + bits)
    P = math.prod(sieve(1 << 20))
    lo = math.isqrt(1 << (bits - 1)) + 1
    hi = math.isqrt((1 << bits) - 1)
    out = 0
    while out < count:
        m = rnd.randrange(lo, hi) | 1
        if math.gcd(m, P) == 1 and (m * m).bit_length() == bits:
            print(m * m)
            out += 1
elif mode == 'primes':
    bits, count, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rnd = random.Random(seed)
    for _ in range(count):
        print(rand_prime(bits, rnd))
