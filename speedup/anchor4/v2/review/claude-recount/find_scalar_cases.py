#!/usr/bin/env python3
"""find_scalar_cases.py -- (n, a) for which the scalar chain of the notes passes and

  J n a  odd-anchors   n = 1 mod 4, c = a, and the chain gives at least one odd anchor
                       (full "q^v" or of partial order "q^j~gap"): condition 3+ together
                       with odd projections (f > 1 in Section 6 of PROOF-v2.md)
  L n a q              q <= 47 odd, q || n-1, q | p-1 for every prime p of n and the fixed
                       base gives no anchor at q: a root at q can be learnt (Section 7)

usage: find_scalar_cases.py LOW HIGH > file
"""
import sys
from math import isqrt

import recount as rc


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    for n in range(lo | 1, hi, 2):
        f = rc.factor(n)
        if (len(f) == 1 and f[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        Qm = [q for q in rc.PRIMES if (n - 1) % q == 0]
        learn_q = [q for q in Qm if 2 < q <= 47 and rc.val(n - 1, q) == 1 and all((p - 1) % q == 0 for p, _ in f)]
        has_odd = len(Qm) > 1
        if not has_odd:
            continue
        for a in range(2, n):
            if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
                continue
            c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
            fc = rc.fixed_chains(n, a, c, 0, 0)
            if fc["problems"]:
                continue
            odd = ["%d^%d" % (q, i["j"]) + ("~%d" % (i["v"] - i["j"]) if i["kind"] == "partial" else "")
                   for q, i in sorted(fc["sa"].items()) if q != 2 and i["kind"] in ("full", "partial")]
            if n % 4 == 1 and c == a and odd:
                print("J %d %d %s" % (n, a, ".".join(odd)))
            for q in learn_q:
                if fc["sa"][q]["kind"] == "dropped":
                    print("L %d %d %d %s" % (n, a, q, ".".join(odd) or "-"))


if __name__ == "__main__":
    main()
