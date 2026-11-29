#!/usr/bin/env python3
"""Check a file of claimed safe primes with an independent Miller-Rabin (pure Python).
usage: verify_safe.py FILE [RES8]
For each p: p mod 8, q = (p-1)/2, 12 Miller-Rabin rounds (bases 2,3,5,...,37) on p and on q.
"""
import sys

sys.set_int_max_str_digits(0)
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def mr(n):
    if n < 2:
        return False
    for b in BASES:
        if n % b == 0:
            return n == b
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in BASES:
        x = pow(b, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def main():
    want = int(sys.argv[2]) if len(sys.argv) > 2 else None
    bad = 0
    cnt = 0
    classes = {}
    for line in open(sys.argv[1]):
        if not line.strip() or line.startswith("#"):
            continue
        p = int(line)
        cnt += 1
        classes[p % 8] = classes.get(p % 8, 0) + 1
        if not (mr(p) and mr((p - 1) // 2)) or (want is not None and p % 8 != want):
            bad += 1
            print("NOT a safe prime in the class:", p)
    print("%s: %d numbers, classes mod 8 %s, not safe primes: %d" % (sys.argv[1], cnt, classes, bad))
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
