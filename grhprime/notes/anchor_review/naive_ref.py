#!/usr/bin/env python3
"""naive_ref.py -- slow, literal reference for bf.c (referee's code).

For every odd N in [lo, hi) and EVERY a in 1..N-1 it evaluates, with Python's
pow() and no shortcut whatsoever, what SPEC.md section 2.4 does with base a:
the Jacobi symbol, the strong test, and z = a^((N-1)/2^k).  The tallies are
printed in the line format of bf.c, so the two outputs can be compared with
cmp/diff.  The anchored tests are evaluated in the most literal way: the tally
c runs over ALL retained bases (Jacobi symbol -1), the first round is the test
z^(2^(k-1)) == -1, and the accepted set of a later round is built from the
anchor itself.

usage: naive_ref.py lo hi [include_primes]
"""
import sys
from math import gcd
from collections import Counter


def jacobi(a, n):
    """Jacobi symbol by the classical recursive rules (n odd, positive)."""
    a %= n
    if a == 0:
        return 1 if n == 1 else 0
    if a == 1:
        return 1
    if a % 2 == 0:
        t = jacobi(a // 2, n)
        return t if n % 8 in (1, 7) else -t
    # a odd, 1 < a < n : reciprocity
    t = jacobi(n % a, a)
    return -t if (a % 4 == 3 and n % 4 == 3) else t


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def line(N):
    s, d = 0, N - 1
    while d % 2 == 0:
        s += 1
        d //= 2
    phi = M = L = nE1 = nE1p = emis = 0
    retained = []
    for a in range(1, N):
        if gcd(a, N) != 1:
            assert jacobi(a, N) == 0
            continue
        j = jacobi(a, N)
        assert j in (1, -1)
        phi += 1
        x = pow(a, d, N)
        liar = (x == 1) or any(pow(a, d << i, N) == N - 1 for i in range(s))
        half = pow(a, (N - 1) // 2, N)
        if liar:
            L += 1
            if half != (1 if j == 1 else N - 1):
                emis += 1
        if j == -1:
            M += 1
            retained.append(a)
            if half == N - 1:
                nE1 += 1
        elif half == N - 1:
            nE1p += 1
    out = [N, s, phi, M, L, nE1, nE1p, emis, max(0, s - 1)]
    for k in range(2, s + 1):
        e = (N - 1) >> k
        c = Counter(pow(a, e, N) for a in retained)          # all retained bases
        good = [z for z in c if pow(z, 1 << (k - 1), N) == N - 1]   # anchors that pass round one
        if k == 2:
            lit = sum(c[z] * (c[z] + c[N - z]) ** 3 for z in good)
        elif k == 3:
            lit = 0
            for z in good:
                z3 = pow(z, 3, N)
                acc = {z, N - z, z3, N - z3}                # the four residues of SPEC 2.4
                lit += c[z] * sum(c[w] for w in acc) ** 2
        else:
            lit = 0
        seen = {}
        bad = 0
        for z in good:
            T = frozenset(pow(z, i, N) for i in range(1, 1 << k, 2))
            if len(T) != 1 << (k - 1):
                bad += 1
            S = sum(c[w] for w in T)
            if T in seen:
                assert seen[T] == S
            seen[T] = S
        Ss = list(seen.values())
        # consistency of the two ways of writing the acceptance probability
        direct = {m: sum(c[z] * sum(c[w] for w in frozenset(pow(z, i, N) for i in range(1, 1 << k, 2))) ** (m - 1)
                         for z in good) for m in (2, 3, 4)}
        for m in (2, 3, 4):
            assert direct[m] == sum(S ** m for S in Ss)
        out += [k, len(Ss), min(Ss) if Ss else 0, max(Ss) if Ss else 0, len(good), bad, lit,
                sum(S ** 2 for S in Ss), sum(S ** 3 for S in Ss), sum(S ** 4 for S in Ss)]
    return " ".join(str(v) for v in out)


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    incp = len(sys.argv) > 3 and sys.argv[3] == "1"
    lo = max(lo, 3)
    if lo % 2 == 0:
        lo += 1
    for N in range(lo, hi, 2):
        if not incp and is_prime(N):
            continue
        print(line(N))


if __name__ == "__main__":
    main()
