#!/usr/bin/env python3
"""find_big_cases.py -- inputs that no exhaustive count can reach (n^2 too large) but that
exercise code the small moduli never reach:

  J2P   condition 3+ together with an anchor of partial order (smallest n up to LIMIT)
  BS    a scalar anchor at a prime q > 48 (the hashed baby-step search of the C program)
  BT    a torus anchor at a prime q > 48

usage: find_big_cases.py LIMIT
"""
import sys
from math import isqrt

import recount as rc


def chain_ok(fc):
    return not fc["problems"]  # also not the remark "gcd != 1 with the anchors of partial order"


def main():
    limit = int(sys.argv[1])
    found = 0
    for n in range(9, limit, 4):  # n = 1 mod 4
        s = rc.val(n - 1, 2)
        qs = [q for q in rc.PRIMES[1:] if (n - 1) % (q * q) == 0]
        if not qs:
            continue
        f = rc.factor(n)
        if (len(f) == 1 and f[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        if any((p - 1) % (1 << s) for p, _ in f):
            continue
        qs = [q for q in qs if all((p - 1) % q == 0 for p, _ in f)]
        if not qs:
            continue
        bases = [2] if n % 8 == 5 else range(2, min(n, 3000))
        hits = 0
        for a in bases:
            if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
                continue
            fc = rc.fixed_chains(n, a, a if n % 8 == 1 else 2, 0, 0)
            if not chain_ok(fc):
                continue
            part = [(q, i["j"], i["v"]) for q, i in fc["sa"].items() if i["kind"] == "partial"]
            if part:
                print("J2P n=%d factors=%s a=%d partial=%s" % (n, f, a, part), flush=True)
                hits += 1
                if hits == 2:
                    break
        found += hits > 0
        if found >= 6:
            break


if __name__ == "__main__":
    main()
