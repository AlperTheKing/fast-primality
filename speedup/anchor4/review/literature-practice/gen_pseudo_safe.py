#!/usr/bin/env python3
"""Primes that look like safe primes to A4.

A safe prime p = 2q + 1 has p - 1 = 2q, so the n-1 side of A4 finds the anchor 2 and nothing
else.  True 2048-bit safe primes are expensive to generate; for A4's planner only the primes
r <= B (B = anchor bound) matter.  This script outputs probable primes p = 2m + 1 with m odd
and with neither m nor p divisible by any odd prime r <= B.  For every r <= B the residue of m
is then restricted exactly as for a true safe prime (m != 0 and m != (r-1)/2 mod r), so A4 sees
the same anchor structure: Q_- = {2}, and p + 1 = 2(m + 1) is as smooth as for a safe prime.

usage: gen_pseudo_safe.py BITS COUNT [SEED]     (decimal p, one per line, to stdout)
Candidates passing the sieve are screened with a base-2 Fermat test here; the final verdict is
left to a4 (bench prints the verdicts of A4, Miller-Rabin and SQFT3).
"""
import random
import sys

sys.set_int_max_str_digits(0)


def small_odd_primes(limit):
    s = bytearray([1]) * (limit + 1)
    s[0:2] = b'\x00\x00'
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(3, limit + 1) if s[i]]


def anchor_bound(bits):          # same rule as a4.c
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))


def main():
    bits = int(sys.argv[1])
    count = int(sys.argv[2])
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 20261128)
    B = anchor_bound(bits)
    primes = small_odd_primes(B)
    L = 1 << 17                   # odd candidates m0 + 2i per window
    found = 0
    while found < count:
        m0 = rng.getrandbits(bits - 1) | (1 << (bits - 2)) | 1      # m odd, p = 2m+1 has `bits` bits
        ok = bytearray([1]) * L
        for r in primes:
            inv2 = (r + 1) // 2                                   # 1/2 mod r
            a = m0 % r
            # m0 + 2i == 0 (mod r)  <=>  i == -a/2
            i0 = (-a * inv2) % r
            ok[i0::r] = bytearray(len(ok[i0::r]))
            # 2(m0 + 2i) + 1 == 0 (mod r)  <=>  i == (-(2a+1)/4)
            i1 = (-(2 * a + 1) * inv2 * inv2) % r
            ok[i1::r] = bytearray(len(ok[i1::r]))
        idx = [i for i in range(L) if ok[i]]
        rng.shuffle(idx)
        for i in idx:
            m = m0 + 2 * i
            p = 2 * m + 1
            if p.bit_length() != bits:
                continue
            if pow(2, p - 1, p) == 1:
                print(p)
                sys.stdout.flush()
                found += 1
                break                 # one prime per random window


if __name__ == '__main__':
    main()
