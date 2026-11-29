#!/usr/bin/env python3
# Reviewer's helper: primes n with a high power of 2 (resp. 3) dividing n-1, to show that A4 tests at a level
# below the full prime power (a4.c tested_level caps q^kappa at 2^16 for q=2 and 2^20 for odd q).
import random, sys
sys.set_int_max_str_digits(0)

def is_prp(n, rounds=24, rng=random.Random(12345)):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True

def find(bits, q, v, seed):
    rng = random.Random(seed)
    while True:
        m = rng.getrandbits(bits - (q ** v).bit_length()) | 1
        if m % q == 0: continue
        n = q ** v * m * (2 if q != 2 else 1) + 1
        if n.bit_length() >= bits - 2 and is_prp(n): return n

if __name__ == "__main__":
    print(find(512, 2, 40, 1))   # 2^40 || n-1
    print(find(512, 3, 20, 2))   # 3^20 || n-1  (3^20 > 2^20)
