#!/usr/bin/env python3
"""verify_counts.py -- re-derive counts quoted in the audit's tables for N < 10^9 from the
semiprime families (closed formula) and from the referee's Carmichael list.

By the closed formula the only composites with the listed values are the semiprimes pq with
(q-1)/(p-1) = c/a for the given (a, c) (plus three-prime Carmichael numbers for 4^-7), so the
counts can be recomputed by listing primes.  A disagreement would point to an error in the
audit's sweep or in this reasoning.
usage: verify_counts.py c3_list_file
"""
import sys
from math import isqrt

import calc

X = 10 ** 9


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s


S = sieve(200000)


def isp(n):
    return bool(S[n]) if n <= 200000 else calc.is_prime(n)


def branch(N):
    return "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")


def family(a, c):
    """all N = pq < X with p = 1 + a w, q = 1 + c w both prime (a, c coprime)"""
    out = []
    w = 1
    while (1 + a * w) * (1 + c * w) < X:
        p, q = 1 + a * w, 1 + c * w
        if p > 2 and q > 2 and isp(p) and isp(q) and p != q:      # odd N only
            out.append((p * q, min(p, q), max(p, q)))
        w += 1
    return out


def count(fam, br, minp=0, need_unequal_v2=True):
    n, first = 0, None
    for N, p, q in sorted(fam):
        if branch(N) != br or p <= minp:
            continue
        if need_unequal_v2 and br != "S7" and calc.v2(p - 1) == calc.v2(q - 1):
            continue
        n += 1
        if first is None:
            first = N
    return n, first


ok = True


def check(label, got, want):
    global ok
    good = got == want
    ok = ok and good
    print("  %s %-70s referee %s, audit %s" % ("ok  " if good else "FAIL", label, got, want))


f12, f14, f16, f32, f18, f110, f52 = family(1, 2), family(1, 4), family(1, 6), family(3, 2), family(1, 8), family(1, 10), family(5, 2)
c3 = [tuple(map(int, ln.split())) for ln in open(sys.argv[1])]
c3b = [(p * q * r, p, q, r) for p, q, r in c3 if p * q * r < X]
c3_s7 = [x for x in c3b if branch(x[0]) == "S7"]

print("audit section 5.3 (all odd composites below 10^9), value -> number of composites, first composite")
n, first = count(f12, "S7")
check("S7 density 1/4, no 8N+1 screen: p(2p-1) semiprimes + three-prime Carmichael", (n + len(c3_s7), min(first, min(x[0] for x in c3_s7))), (200, 15))
check("S7 density 1/8 after the screens (q = 4p-3)", count(f14, "S7"), (244, 451))
check("Phi4 2^-11 without the 8N+1 screen (q = 2p-1)", count(f12, "Phi4"), (78, 2701))
check("Phi4 2^-15 (D = 4, q = 4p-3)", count(f14, "Phi4"), (126, 85))
a, b = count(f16, "Phi4"), count(f32, "Phi4")
check("Phi4 1/165888 (D = 6: q = 6p-5 or 3q = 2p+1)", (a[0] + b[0], min(a[1], b[1])), (220, 949))
check("Phi8 2^-10 without screens (q = 2p-1)", count(f12, "Phi8"), (77, 18721))
check("Phi8 2^-13 with the 8N+1 screen only (q = 4p-3)", count(f14, "Phi8"), (113, 31417))
a, b = count(f16, "Phi8"), count(f32, "Phi8")
check("Phi8 1/27648 (D = 6)", (a[0] + b[0], min(a[1], b[1])), (219, 1649))
check("Phi8 2^-16 (D = 8, q = 8p-7)", count(f18, "Phi8"), (46, 42121))
a, b = count(f110, "Phi8"), count(f52, "Phi8")
check("Phi8 1/128000 (D = 10: q = 10p-9 or 5q = 2p+3)", (a[0] + b[0], min(a[1], b[1])), (192, 697))
print("with trial division up to 997 (both prime factors above 997)")
check("S7 density 1/8 (q = 4p-3)", count(f14, "S7", 997), (209, 4150387))
check("Phi4 2^-15 (q = 4p-3)", count(f14, "Phi4", 997), (111, 4101637))
a, b = count(f16, "Phi8", 997), count(f32, "Phi8", 997)
check("Phi8 1/27648 (D = 6)", (a[0] + b[0], min(a[1], b[1])), (196, 2163001))
print("number of composites removed by the 16N+9 screen in the Phi8 branch among those with acceptance >= 1e-7:")
# these are the q = 4p-3 semiprimes (2^-13) only if no other N = j(4j+-3) has acceptance >= 1e-7; reported for information
print("     q = 4p-3 semiprimes in the Phi8 branch below 10^9: %d (audit: 'the 16N+9 screen removes 125 more')" % count(f14, "Phi8")[0])
print("ALL COUNTS AGREE" if ok else "SOME COUNTS DIFFER")
