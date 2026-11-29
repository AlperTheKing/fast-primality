#!/usr/bin/env python3
"""Primes of special shapes and boundary sizes for the fuzz of a4v2.

usage: gen_primes.py GROUP      GROUP in A B C D E F H J L
Writes inputs/primes_GROUP.txt, one "tag n" per line.  Deterministic (fixed seeds).
Every line is asserted prime by pf_common.is_prime (own Miller-Rabin / BPSW); a4v2 is not used.
"""
import math
import os
import random
import sys
import time

from pf_common import (ODD_PRIMES, PRIMES, PROD_2K, a4_base, a4_params, anchor_bound, crt, is_prime, is_prime_fast,
                       jacobi, next_prime, prev_prime, scalar_gap, torus_gap, val)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "inputs")
SEEDS = dict(A=101, B=202, C=303, D=404, E=505, F=606, H=707, J=808, L=909)


class Gen:
    def __init__(self, name):
        self.name = name
        self.rng = random.Random(20261129 * 1000 + SEEDS[name])
        self.rows = []
        self.seen = set()
        self.t0 = time.time()

    def add(self, tag, n):
        if n is None or n in self.seen:
            return False
        assert is_prime(n), (tag, n)
        self.seen.add(n)
        self.rows.append((tag, n))
        return True

    def note(self, msg):
        print("[%s %6.1fs] %s" % (self.name, time.time() - self.t0, msg), flush=True)

    def save(self):
        os.makedirs(OUT, exist_ok=True)
        path = os.path.join(OUT, "primes_%s.txt" % self.name)
        with open(path, "w") as f:
            for tag, n in self.rows:
                f.write("%s %d\n" % (tag, n))
        self.note("wrote %d primes to %s" % (len(self.rows), path))


def rand_prime_bits(rng, bits):
    while True:
        n = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        while n.bit_length() == bits:
            if is_prime_fast(n):
                return n
            n += 2


def rand_with_bits(rng, bits):
    return rng.getrandbits(bits) | (1 << (bits - 1)) if bits > 0 else 0


def search(rng, bits, make, tries=40000, step=1, accept=None):
    """first prime make(M) for M = M0, M0+step, ... with M0 random of `bits` bits (wraps inside the bit length)."""
    if bits <= 0:
        return None
    lo, hi = 1 << (bits - 1), 1 << bits
    M = rng.randrange(lo, hi)
    for _ in range(min(tries, (hi - lo) // step + 1)):
        n = make(M)
        if n is not None and n > 2 and is_prime_fast(n) and (accept is None or accept(n)):
            return n
        M += step
        if M >= hi:
            M = lo + (M - hi)
    return None


# ------------------------------------------------------------------ A: boundary sizes
def group_A(G):
    rng = G.rng
    sizes = {}
    for b in (17, 20, 21, 22, 23, 24, 31, 32, 33, 40, 48, 56):
        sizes[b] = 6
    for b in range(57, 60):
        sizes[b] = 4
    for b in range(60, 71):
        sizes[b] = 12
    for b in range(71, 100, 4):
        sizes[b] = 3
    for b in range(100, 141):
        sizes[b] = 6
    for b in (190, 191, 192, 193, 194, 199, 200, 201, 254, 255, 256, 257, 258, 312, 313, 314, 315, 316, 398, 399, 400,
              401, 402):
        sizes[b] = 4
    for b in range(500, 521):
        sizes[b] = 4
    for b in (1023, 1024, 1025):
        sizes[b] = 8
    for b in (1199, 1200, 1201):
        sizes[b] = 2
    for b in (2047, 2048, 2049):
        sizes[b] = 1
    for b, cnt in sorted(sizes.items()):
        for _ in range(cnt):
            G.add("a:bits=%d" % b, rand_prime_bits(rng, b))
    G.note("random sizes done")
    for e in (12, 22, 31, 32, 61, 62, 63, 64, 65, 96, 127, 128, 129, 191, 192, 193, 255, 256, 257, 320, 384, 512, 1024):
        x = 1 << e
        p = prev_prime(x)
        G.add("a:below2^%d" % e, p)
        G.add("a:below2^%d" % e, prev_prime(p))
        p = next_prime(x)
        G.add("a:above2^%d" % e, p)
        G.add("a:above2^%d" % e, next_prime(p))
    G.note("extremes done")


# ------------------------------------------------------------------ B, C: n -/+ 1 = 2^k m
KLIST = list(range(1, 41)) + [63, 64, 65, 100, 200]


def two_power(G, sign, letter):
    rng = G.rng
    for k in KLIST:
        targets = sorted(set([k + 3, k + 12, k + 33, 64, 65, 128, 257]))
        for B in targets:
            mb = B - k
            if mb < 2:
                continue
            for _ in range(2):
                n = search(rng, mb - 1, lambda h: ((2 * h + 1) << k) + sign)   # m = 2h+1 odd with mb bits
                if n is not None:
                    assert val(n - sign, 2) == k
                    G.add("%s:k=%d,bits=%d" % (letter, k, n.bit_length()), n)
    G.note("2^k shapes done")


# ------------------------------------------------------------------ D: prime powers on one or both sides
VLIST = {
    3: [1, 2, 3, 5, 8, 11, 12, 13, 14, 20, 30, 38, 39, 40, 41, 45, 64],
    5: [1, 2, 4, 7, 8, 9, 10, 20, 26, 27, 28, 40],
    7: [1, 2, 5, 6, 7, 8, 9, 15, 22, 23, 24, 30],
    11: [1, 2, 3, 4, 5, 6, 7, 12, 17, 18, 19, 25],
    13: [1, 2, 3, 4, 5, 6, 7, 12, 16, 17, 18, 25],
}


def prime_power_prime(rng, q, v, sign, mbits):
    Q = q ** v

    def make(h):
        M = 2 * h
        if M % q == 0:
            return None
        return Q * M + sign

    return search(rng, mbits - 1, make)


def group_D(G):
    rng = G.rng
    for q, vs in VLIST.items():
        for v in vs:
            for sign, side in ((1, "-"), (-1, "+")):
                for mbits in (4, 18, 50):
                    n = prime_power_prime(rng, q, v, sign, mbits)
                    if n is not None:
                        assert val(n - sign, q) == v
                        cls = "cap" if q ** v <= (1 << 20) else "big" if (q ** v).bit_length() > 62 else "mid"
                        G.add("d:%d^%d|n%s1,%s" % (q, v, side, cls), n)
    G.note("prime powers done")
    # primes above 48 (baby-step giant-step membership), with powers around the cap 2^20
    for q in (53, 59, 61, 67, 97, 101, 251, 257, 1021, 1031, 2039):
        for v in (1, 2, 3):
            for sign, side in ((1, "-"), (-1, "+")):
                for mbits in (6, 40):
                    n = prime_power_prime(rng, q, v, sign, mbits)
                    if n is not None:
                        G.add("d:bsgs %d^%d|n%s1" % (q, v, side), n)
    G.note("bsgs primes done")
    # both sides at once
    pairs = [(3, 12, 5, 8), (3, 13, 5, 9), (3, 39, 5, 26), (3, 40, 5, 27), (3, 41, 5, 28), (3, 5, 5, 27), (3, 40, 5, 3),
             (7, 7, 3, 12), (7, 8, 3, 13), (7, 22, 3, 39), (7, 23, 3, 40), (7, 2, 3, 41), (5, 8, 7, 7), (11, 5, 13, 5),
             (13, 17, 11, 18), (101, 3, 53, 3), (1021, 2, 1031, 2)]
    for q1, v1, q2, v2 in pairs:
        for r4 in (1, 3):
            r, M = crt([r4, 1, q2 ** v2 - 1], [4, q1 ** v1, q2 ** v2])
            for kbits in (6, 30):
                n = search(rng, kbits, lambda k: r + k * M,
                           accept=lambda n: val(n - 1, q1) == v1 and val(n + 1, q2) == v2)
                if n is not None:
                    G.add("d:both %d^%d|n-1,%d^%d|n+1" % (q1, v1, q2, v2), n)
    G.note("two-sided prime powers done")


# ------------------------------------------------------------------ E: many small primes; smooth n-1 or n+1
PRIMORIAL_PLUS = (2, 3, 5, 7, 11, 31, 379, 1019, 1021, 2657)
PRIMORIAL_MINUS = (3, 5, 11, 13, 41, 89, 317, 337, 991, 1873, 2053, 2377)
FACTORIAL_PLUS = (3, 11, 27, 37, 41, 73, 77, 116, 154, 320, 340)
FACTORIAL_MINUS = (3, 4, 6, 7, 12, 14, 30, 32, 33, 38, 94, 166, 324)


def smooth_number(rng, bits, capped):
    N = 2 ** rng.randint(1, 16 if capped else 70)
    used = {2}
    guard = 0
    while N.bit_length() < bits and len(used) < 47 and guard < 10000:
        guard += 1
        q = rng.choice(ODD_PRIMES[:30]) if rng.random() < 0.7 else rng.choice(ODD_PRIMES[:307])
        if q in used:
            continue
        emax = int(math.log(1 << 20) / math.log(q) + 1e-9) if capped else max(1, int(math.log(1 << 70) / math.log(q)))
        N *= q ** rng.randint(1, emax)
        used.add(q)
    return N


def group_E(G):
    rng = G.rng
    # e1: n = M * 2 * (product of the first j odd primes) +- 1
    for j in (5, 8, 12, 16, 20, 30, 40, 46, 47, 48, 49, 50, 60, 80, 100, 150):
        P = 2 * math.prod(ODD_PRIMES[:j])
        for sign, side in ((1, "-"), (-1, "+")):
            for mbits in (3, 24):
                n = search(rng, mbits, lambda M: P * M + sign)
                if n is not None:
                    G.add("e:first%d odd primes|n%s1" % (j, side), n)
    G.note("primorial multiples done")
    # e2: more than 48 primes on both sides
    for J in (10, 24, 47, 48, 49, 60):
        P1 = math.prod(ODD_PRIMES[0:2 * J:2])
        P2 = math.prod(ODD_PRIMES[1:2 * J:2])
        for r8 in (1, 3, 5, 7):
            r, M = crt([r8, 1, P2 - 1], [8, P1, P2])
            n = search(rng, 16, lambda k: r + k * M)
            if n is not None:
                G.add("e:%d+%d odd primes on the two sides,n=%dmod8" % (J, J, r8), n)
    G.note("two-sided primorials done")
    # e3: squares of the small primes
    for j in (5, 10, 20):
        P = 2 * math.prod(ODD_PRIMES[:j]) ** 2
        for sign, side in ((1, "-"), (-1, "+")):
            for _ in range(2):
                n = search(rng, 12, lambda M: P * M + sign)
                if n is not None:
                    G.add("e:squares of first%d odd primes|n%s1" % (j, side), n)
    # e4: primorial and factorial primes from the published lists (each one checked here)
    for p in PRIMORIAL_PLUS:
        n = math.prod(q for q in PRIMES if q <= p) + 1
        if is_prime(n):
            G.add("e:primorial %d#+1" % p, n)
        else:
            G.note("not prime, skipped: %d#+1" % p)
    for p in PRIMORIAL_MINUS:
        n = math.prod(q for q in PRIMES if q <= p) - 1
        if is_prime(n):
            G.add("e:primorial %d#-1" % p, n)
        else:
            G.note("not prime, skipped: %d#-1" % p)
    for m in FACTORIAL_PLUS:
        n = math.factorial(m) + 1
        if is_prime(n):
            G.add("e:factorial %d!+1" % m, n)
        else:
            G.note("not prime, skipped: %d!+1" % m)
    for m in FACTORIAL_MINUS:
        n = math.factorial(m) - 1
        if is_prime(n):
            G.add("e:factorial %d!-1" % m, n)
        else:
            G.note("not prime, skipped: %d!-1" % m)
    G.note("primorial and factorial primes done")
    # s: n -/+ 1 is a product of small prime powers only (cofactor 1)
    for capped in (True, False):
        for bits in (24, 40, 62, 64, 66, 100, 128, 130, 200, 300):
            for sign, side in ((1, "-"), (-1, "+")):
                got = 0
                for _ in range(4000):
                    n = smooth_number(rng, bits, capped) + sign
                    if is_prime_fast(n):
                        got += G.add("s:smooth n%s1,%s" % (side, "capped" if capped else "uncapped"), n)
                        if got == 4:
                            break
    # Pierpont primes 2^u 3^v + 1 and the second kind 2^u 3^v - 1
    cnt = {1: 0, -1: 0}
    for u in list(range(1, 22)) + [31, 32, 33, 62, 63, 64, 65, 100]:
        for v in list(range(0, 16)) + [39, 40, 41, 60]:
            for sign in (1, -1):
                n = 2 ** u * 3 ** v + sign
                if n > 3 and cnt[sign] < 70 and is_prime_fast(n):
                    cnt[sign] += G.add("s:pierpont 2^%d*3^%d%+d" % (u, v, sign), n)
    G.note("smooth shapes done")


# ------------------------------------------------------------------ F: few small factors, special forms, only the prime 2
def few_factor_prime(rng, bits, r8):
    bound = anchor_bound(bits)
    qs = [p for p in PRIMES if 5 <= p <= bound]
    while True:
        n = rand_with_bits(rng, bits)
        n = n - (n % 8) + r8
        if n.bit_length() != bits:
            continue
        ok = True
        for q in qs:
            r = n % q
            if r <= 1 or r == q - 1:
                ok = False
                break
        if ok and is_prime_fast(n):
            return n


def safe_prime_pair(rng, bits):
    """(p, 2p+1), 2p+1 with `bits` bits."""
    while True:
        p = rand_with_bits(rng, bits - 1) | 1
        for _ in range(4000):
            if p.bit_length() != bits - 1:
                break
            q = 2 * p + 1
            if (p < 4000000 or (math.gcd(p, PROD_2K) == 1 and math.gcd(q, PROD_2K) == 1 and pow(2, p - 1, p) == 1)) \
                    and is_prime(p) and is_prime_fast(q):
                return p, q
            p += 2


def group_F(G):
    rng = G.rng
    # f: no prime in [5, bound] divides n^2 - 1
    for bits in (24, 32, 40, 48, 62, 63, 64, 65, 80, 100, 128, 160, 192, 256, 384, 512):
        for r8 in (1, 3, 5, 7):
            for _ in range(2):
                G.add("f:few small factors,bits=%d,n=%dmod8" % (bits, r8), few_factor_prime(rng, bits, r8))
    G.note("few-factor primes done")
    # g: Proth k*2^m+1 with k < 2^m, and k*2^m-1
    for m in (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 16, 17, 20, 24, 31, 32, 33, 40, 48, 60, 62, 63, 64, 65, 66, 80, 100,
              127, 128, 129, 150, 200, 256, 300):
        for sign, name in ((1, "proth"), (-1, "riesel")):
            got = 0
            for k in range(1 if sign == -1 else 3, 1 << min(m, 14), 2):
                n = (k << m) + sign
                if n > 3 and is_prime_fast(n):
                    got += G.add("g:%s %d*2^%d%+d" % (name, k, m, sign), n)
                    if got == 2:
                        break
            if m >= 12:
                n = search(rng, m // 2, lambda h: ((2 * h + 1) << m) + sign)
                if n is not None:
                    G.add("g:%s k*2^%d%+d,k~2^%d" % (name, m, sign, m // 2), n)
    G.note("proth/riesel done")
    for p in (2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423):
        n = (1 << p) - 1
        assert is_prime(n), p
        G.add("g:mersenne 2^%d-1" % p, n)
    G.note("mersenne done")
    for e in (1, 2, 4, 8, 16):
        G.add("g:fermat 2^%d+1" % e, (1 << e) + 1)
    for m in range(1, 8):
        got, b = 0, 2
        while got < 4 and b < 3000:
            n = b ** (1 << m) + 1
            if is_prime_fast(n):
                got += G.add("g:genfermat %d^%d+1" % (b, 1 << m), n)
            b += 2
        got, b = 0, 3
        while got < 2 and b < 600:
            n = (b ** (1 << m) + 1) // 2
            if is_prime_fast(n):
                got += G.add("g:genfermat (%d^%d+1)/2" % (b, 1 << m), n)
            b += 2
    G.note("fermat shapes done")
    for p in (5, 7, 11, 13, 17, 19, 23, 31, 43, 61, 79, 101, 127, 167, 191, 199, 313, 347, 701):
        n = ((1 << p) + 1) // 3
        if is_prime(n):
            G.add("g:wagstaff (2^%d+1)/3" % p, n)
    for k in (19, 23, 317):
        n = (10 ** k - 1) // 9
        if is_prime(n):
            G.add("g:repunit R%d" % k, n)
    for bits in (16, 24, 32, 48, 61, 62, 63, 64, 65, 66, 80, 100, 128, 160, 192, 256, 384):
        for _ in range(2):
            p, q = safe_prime_pair(rng, bits)
            G.add("g:sophie-germain p,bits=%d" % p.bit_length(), p)
            G.add("g:safe 2p+1,bits=%d" % q.bit_length(), q)
        n = search(rng, bits - 1, lambda p: 2 * p - 1 if (p & 1) and is_prime_fast(p) else None, tries=200000)
        if n is not None:
            G.add("g:2p-1,bits=%d" % n.bit_length(), n)
    G.note("sophie germain / safe done")
    # i: n = 1 mod 4 and 2 is the only prime of n-1 below the bound
    for s in list(range(2, 21)) + [24, 32, 40, 63, 64, 65]:
        for extra in (20, 50, 110):
            bits = s + extra
            qs = [p for p in ODD_PRIMES if p <= anchor_bound(bits + 1)]

            def make(h, s=s, qs=qs):
                m = 2 * h + 1
                for q in qs:
                    if m % q == 0:
                        return None
                return (m << s) + 1

            for _ in range(2):
                n = search(rng, extra - 1, make, tries=400000)
                if n is not None:
                    G.add("i:only 2 on n-1,s=%d,bits=%d" % (s, n.bit_length()), n)
    G.note("only-2 primes done")
    # i2: 3 | n-1 but the base is a cube (the anchor at 3 is dropped; learning may pick 3)
    for s in range(1, 17):
        for extra in (40, 100):
            def make(h, s=s):
                m = 2 * h + 1
                if m % 3 == 0:
                    return None
                return ((3 * m) << s) + 1

            def cube(n):
                a = a4_base(n)
                return a and pow(a, (n - 1) // 3, n) == 1

            n = search(rng, extra - 1, make, tries=400000, accept=cube)
            if n is not None:
                G.add("i:3|n-1 without anchor,s=%d,bits=%d" % (s, n.bit_length()), n)
    G.note("cubic-residue primes done")


# ------------------------------------------------------------------ H: large least non-residue
def qr_class(rng, Y, mode):
    qs = [q for q in ODD_PRIMES if q <= Y]
    if mode == "one":      # n = 1 mod 8 and mod every odd q <= Y
        return 1, 8 * math.prod(qs)
    if mode == "m1":       # n = -1 mod 8 and mod every odd q <= Y
        M = 8 * math.prod(qs)
        return M - 1, M
    res, mod = [1 if mode == "qr" else 7], [8]
    for q in qs:
        if mode == "qr" or q % 4 == 1:
            want = 1
        else:
            want = -1
        while True:
            x = rng.randrange(1, q)
            if jacobi(x, q) == want and (q <= 5 or x not in (1, q - 1)):
                break
        res.append(x)
        mod.append(q)
    return crt(res, mod)


def group_H(G):
    rng = G.rng
    plan = [("one", (13, 23, 47, 97, 199, 251, 499, 1021), (3, 3, 3, 3, 3, 3, 2, 1)),
            ("qr", (47, 97, 199, 251, 499, 1021, 2039), (3, 3, 3, 2, 2, 1, 1)),
            ("qr7", (47, 97, 199, 499, 1021), (2, 2, 2, 2, 1)),
            ("m1", (23, 47, 97, 199), (2, 2, 2, 2))]
    for mode, Ys, counts in plan:
        for Y, cnt in zip(Ys, counts):
            for _ in range(cnt):
                r, M = qr_class(rng, Y, mode)
                n = search(rng, 20, lambda k: r + k * M, tries=200000)
                if n is None:
                    continue
                a = a4_base(n)
                assert a == 0 or a > Y, (mode, Y, a)
                G.add("h:%s,all primes<=%d residues,a=%d,n=%dmod8" % (mode, Y, a, n % 8), n)
            G.note("%s Y=%d done" % (mode, Y))


# ------------------------------------------------------------------ J: anchors of partial order, learning
def group_J(G):
    rng = G.rng
    grid = {3: [2, 3, 6, 12], 5: [2, 4, 8], 7: [2, 4, 7], 11: [2, 5], 13: [2, 5]}
    gmax = {3: 6, 5: 4, 7: 3, 11: 2, 13: 2}
    for sign, side in ((1, "-"), (-1, "+")):
        for q, vs in grid.items():
            for v in vs:
                want = {g: 2 for g in range(0, min(v - 1, gmax[q]) + 1)}
                want[v] = 2          # trivial component: the prime is dropped
                tries = 0
                cap = 4 * q ** (min(v - 1, gmax[q]) + 1)
                while any(want.values()) and tries < cap:
                    tries += 1
                    n = prime_power_prime(rng, q, v, sign, 24)
                    if n is None or n in G.seen:
                        continue
                    if sign == 1:
                        vv, j = scalar_gap(n, q)
                    else:
                        res = torus_gap(n, q)
                        if res is None:
                            continue
                        vv, j = res
                    gap = vv - j
                    if want.get(gap, 0) > 0:
                        want[gap] -= 1
                        G.add("j:partial %d^%d|n%s1,gap=%d" % (q, v, side, gap), n)
        G.note("partial anchors on n%s1 done" % side)
    # learning: q || n-1, q <= 47 (and 53 beyond the limit), the base is a q-th power
    for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        for s in (1, 2, 3, 8):
            def make(h, s=s, q=q):
                m = 2 * h + 1
                if m % q == 0:
                    return None
                return ((q * m) << s) + 1

            def power(n, q=q):
                a = a4_base(n)
                return a and pow(a, (n - 1) // q, n) == 1

            for extra in (30, 90):
                n = search(rng, extra, make, tries=400000, accept=power)
                if n is not None:
                    G.add("k:learn q=%d,s=%d,bits=%d" % (q, s, n.bit_length()), n)
    # several primes without anchor at once
    for s in (1, 2, 3, 4, 8):
        for extra in (30, 90):
            def make(h, s=s):
                m = 2 * h + 1
                if math.gcd(m, 105) != 1:
                    return None
                return ((105 * m) << s) + 1

            def two_trivial(n):
                a = a4_base(n)
                return a and sum(pow(a, (n - 1) // q, n) == 1 for q in (3, 5, 7)) >= 2

            for _ in range(2):
                n = search(rng, extra, make, tries=400000, accept=two_trivial)
                if n is not None:
                    G.add("k:learn several of 3,5,7,s=%d,bits=%d" % (s, n.bit_length()), n)
    G.note("learning targets done")


# ------------------------------------------------------------------ L: small primes
def group_L(G):
    rng = G.rng
    for p in PRIMES:
        if p >= 20000:
            break
        if p > 2:
            G.add("l:all primes<20000", p)
    for _ in range(300):
        G.add("l:random below 2^22", next_prime(rng.randrange(20000, 1 << 22)))
    for x in (4096, 65536, 100000, 1 << 20, 1 << 21, 2048 * 2048):
        p = x
        for _ in range(6):
            p = prev_prime(p)
            G.add("l:just below %d" % x, p)
        p = x
        for _ in range(6):
            p = next_prime(p)
            G.add("l:just above %d" % x, p)
    G.note("small primes done")


def main():
    name = sys.argv[1]
    G = Gen(name)
    if name == "A":
        group_A(G)
    elif name == "B":
        two_power(G, 1, "b")
    elif name == "C":
        two_power(G, -1, "c")
    elif name == "D":
        group_D(G)
    elif name == "E":
        group_E(G)
    elif name == "F":
        group_F(G)
    elif name == "H":
        group_H(G)
    elif name == "J":
        group_J(G)
    elif name == "L":
        group_L(G)
    else:
        raise SystemExit("unknown group")
    G.save()


if __name__ == "__main__":
    main()
