#!/usr/bin/env python3
"""Reviewer's inputs for the branch "no prime below 4096 has Jacobi symbol -1".

n = 8 * P * k + 1 with P the product of the odd primes below 4096: n = 1 mod 8 and
n = 1 mod q, hence (q/n) = 1 for every prime q < 4096.  Writes nonres.txt with one
prime of this form (own Miller-Rabin, 12 fixed bases) and two composites of this form
that have no prime factor below 2^21 (they pass A4's trial division).
"""
import random, sys
sys.set_int_max_str_digits(0)
rnd = random.Random(99)

def primes_upto(lim):
    s = bytearray([1]) * (lim + 1)
    s[0:2] = b"\0\0"
    for i in range(2, int(lim ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(lim + 1) if s[i]]

SP = primes_upto(1 << 21)
P = 1
for q in SP:
    if 2 < q < 4096:
        P *= q
M = 8 * P
big = [q for q in SP if q >= 4096]

def mr(n):
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

prime = None
comps = []
tries = 0
while prime is None or len(comps) < 2:
    k = rnd.getrandbits(40) | (1 << 39)
    n = M * k + 1
    if any(n % q == 0 for q in big):
        continue
    tries += 1
    if pow(2, n - 1, n) == 1 and mr(n):
        if prime is None:
            prime = n
    elif len(comps) < 2:
        comps.append(n)
    if tries % 50 == 0:
        sys.stderr.write("tries %d\n" % tries)
with open("nonres.txt", "w") as f:
    f.write("%d\n" % prime)
    for c in comps:
        f.write("%d\n" % c)
print("bits", prime.bit_length(), "candidates without small factor tested:", tries)
