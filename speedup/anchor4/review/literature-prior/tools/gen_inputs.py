#!/usr/bin/env python3
"""Write a few reproducible test inputs for the context runs in REPORT.md (seeded, no third-party packages).

usage: python3 gen_inputs.py OUT.txt
Each line: one decimal integer.  Order: 3 random 2048-bit primes (seeded), then the
largest 2048-bit prime n with n = 3 mod 8, n = 2 mod 3 found below 2^2048 by a short downward scan.
"""
import random
import sys

sys.set_int_max_str_digits(0)
SMALL = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


def is_probable_prime(n, rng, rounds=8):
    if n < 2:
        return False
    for p in [2] + SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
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


def main(out):
    rng = random.Random(20261128)
    res = []
    while len(res) < 3:
        n = rng.getrandbits(2048) | (1 << 2047) | 1
        if is_probable_prime(n, rng):
            res.append(n)
    n = (1 << 2048) - 1
    while n % 24 != 11:          # n = 3 mod 8 and n = 2 mod 3
        n -= 2
    while not is_probable_prime(n, rng):
        n -= 24
    res.append(n)
    with open(out, "w") as f:
        for v in res:
            f.write(str(v) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
