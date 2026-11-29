#!/usr/bin/env python3
"""Build larger n whose prime factors are all 1 modulo a chosen prime power q^s,
and keep those where an anchor at q exists with v = v_q(n-1) >= s
(i.e. v_q(n-1) <= min v_q(p-1)).  Products of 2, 3, 4 primes, with repetition
(non-squares only).  Prints a selection, favouring several anchored primes,
high levels and repeated factors.  Output: one n per line with a comment.
"""
import sys
import itertools
from math import gcd


def primes_upto(N):
    s = bytearray([1]) * (N + 1)
    s[0] = s[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(N + 1) if s[i]]


def vq(x, q):
    v = 0
    while x % q == 0:
        x //= q
        v += 1
    return v


def small_factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def main():
    LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    PER_CLASS = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    P = primes_upto(4000)
    chosen = {}
    for (q, s) in [(2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (3, 1), (3, 2), (3, 3), (3, 4),
                   (5, 1), (5, 2), (5, 3), (7, 1), (7, 2), (11, 1), (11, 2), (13, 1),
                   (17, 1), (19, 1), (23, 1)]:
        Q = q ** s
        cand = [p for p in P if p % Q == 1]
        for size in (2, 3, 4):
            classes = {}
            for combo in itertools.combinations_with_replacement(cand[:14], size):
                n = 1
                for p in combo:
                    n *= p
                if n > LIMIT:
                    continue
                r = int(n ** 0.5)
                if r * r == n or (r + 1) * (r + 1) == n:
                    continue
                v = vq(n - 1, q)
                if v < s or any(vq(p - 1, q) < v for p in set(combo)):
                    continue
                # count anchored primes overall
                nanch = 0
                maxlev = 0
                for qq, vv in small_factor(n - 1).items():
                    if all(vq(p - 1, qq) >= vv for p in set(combo)):
                        nanch += 1
                        maxlev = max(maxlev, vv)
                omega = len(set(combo))
                key = (q, s, omega, size)
                classes.setdefault(key, []).append((-nanch, -v, n, combo))
            for key, lst in classes.items():
                lst.sort()
                for item in lst[:PER_CLASS]:
                    chosen[item[2]] = (key, item)
    for n in sorted(chosen):
        key, item = chosen[n]
        print(f"{n}  # q^s={key[0]}^{key[1]} omega={key[2]} Omega={key[3]} "
              f"factors={'*'.join(map(str, item[3]))} anchored_primes={-item[0]} v={-item[1]}")


if __name__ == "__main__":
    main()
