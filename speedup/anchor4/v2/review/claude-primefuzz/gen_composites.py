#!/usr/bin/env python3
"""Composites for the fuzz of a4v2: every line is composite by construction (a product of at
least two primes > 1, or an explicit factorisation is asserted) and is also rejected by the
reference test pf_common.is_prime.  Writes inputs/composites.txt ("tag n" per line).
Needs inputs/primes_*.txt (gen_primes.py)."""
import collections
import glob
import itertools
import math
import os
import random
import sys
import time

from pf_common import (ODD_PRIMES, PRIMES, a4_base, is_prime, is_prime_fast, jacobi, next_prime, strong_prp)

HERE = os.path.dirname(os.path.abspath(__file__))
rng = random.Random(20261129777)
rows, seen = [], set()
t0 = time.time()


def add(tag, n, factors=None):
    if n in seen or n < 9 or n % 2 == 0:
        return False
    if factors is not None:
        assert math.prod(factors) == n and all(1 < f < n for f in factors), tag
    assert not is_prime(n), (tag, n)
    seen.add(n)
    rows.append((tag, n))
    return True


def note(msg):
    print("[%6.1fs] %s (%d so far)" % (time.time() - t0, msg, len(rows)), flush=True)


def euler_tag(n):
    """does the first test of a4v2 (Euler test with its fixed base) pass?"""
    a = a4_base(n)
    return a and pow(a, (n - 1) // 2, n) == n - 1


def rand_prime(bits):
    while True:
        n = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        while n.bit_length() == bits:
            if is_prime_fast(n):
                return n
            n += 2


# ---- the primes of the prime fuzz, by file and by tag
by_file = collections.defaultdict(list)
by_tag = collections.defaultdict(list)
for path in sorted(glob.glob(os.path.join(HERE, "inputs", "primes_*.txt"))):
    letter = os.path.basename(path)[7]
    for line in open(path):
        tag, n = line.rstrip("\n").rsplit(" ", 1)
        n = int(n)
        if n.bit_length() <= 1100 and n > 3:
            by_file[letter].append((tag, n))
            by_tag[tag.split(",bits=")[0]].append(n)

# P: products of two and three primes of the same group
for letter, items in sorted(by_file.items()):
    if letter == "L":
        items = [x for x in items if x[1] > 1000]
    for _ in range(150):
        (t1, p), (t2, q) = rng.sample(items, 2)
        add("P2:%s x %s" % (t1.split(":")[0], t2.split(":")[0]) + ":" + letter, p * q, [p, q])
    for _ in range(60):
        (t1, p), (t2, q), (t3, r) = rng.sample(items, 3)
        if (p * q * r).bit_length() <= 1600:
            add("P3:" + letter, p * q * r, [p, q, r])
note("products within a group")
# Q: products of primes with the same tag (the shape of n-1 survives: p = q = 1 mod m gives n = 1 mod m)
for tag, ps in sorted(by_tag.items()):
    if len(ps) < 2 or tag[0] in "al":
        continue
    ps = sorted(set(ps))
    for p, q in list(itertools.combinations(ps, 2))[:3]:
        add("Q2:" + tag, p * q, [p, q])
    if len(ps) >= 3:
        add("Q3:" + tag, ps[0] * ps[1] * ps[2], ps[:3])
    add("Qsq:" + tag, ps[0] * ps[0] * ps[1], [ps[0], ps[0], ps[1]])
note("products within a tag")
# K: n = p (k(p-1)+1), n = p (k(p+1)-1), n = p (1 + j (p^2-1)/2)
for bits in (10, 16, 24, 32, 48, 64, 100, 128, 256):
    ks = (2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24, 32, 48, 64, 100, 128, 256) if bits <= 64 else (2, 3, 4, 8)
    for k in ks:
        for form in ("-", "+", "sq"):
            lim = time.time() + 0.4
            while time.time() < lim:
                p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
                if not is_prime_fast(p):
                    continue
                q = k * (p - 1) + 1 if form == "-" else k * (p + 1) - 1 if form == "+" else 1 + k * (p * p - 1) // 2
                if q != p and is_prime_fast(q):
                    n = p * q
                    add("K:%s k=%d,bits=%d%s" % (form, k, n.bit_length(), ",euler" if euler_tag(n) else ""), n, [p, q])
                    break
note("k(p-1)+1 families")
# W: strong pseudoprimes
PSI = [2047, 1373653, 25326001, 3215031751, 2152302898747, 3474749660383, 341550071728321, 3825123056546413051,
       318665857834031151167461, 3317044064679887385961981]
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
for i, n in enumerate(PSI):
    nb = 0
    while nb < len(BASES) and strong_prp(n, BASES[nb]):
        nb += 1
    add("W:psi spsp to the first %d prime bases" % nb, n)
got = collections.Counter()
for bits in (8, 12, 16, 20, 24, 28, 32, 40, 48, 64, 96, 128, 200, 256, 400):
    lim = time.time() + (0.5 if bits <= 128 else 1.5)
    while time.time() < lim and (got[(bits, "spsp")] < 12 or got[(bits, "euler")] < 12):
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if not is_prime_fast(p):
            continue
        for k in (2, 3, 4, 5, 7):
            q = k * (p - 1) + 1
            if not is_prime_fast(q):
                continue
            n = p * q
            nb = sum(strong_prp(n, b) for b in (2, 3, 5, 7))
            eu = euler_tag(n)
            if nb and got[(bits, "spsp")] < 12:
                got[(bits, "spsp")] += add("W:p(%d(p-1)+1) spsp to %d of 2,3,5,7,bits=%d" % (k, nb, n.bit_length()), n, [p, q])
            elif eu and got[(bits, "euler")] < 12:
                got[(bits, "euler")] += add("W:p(%d(p-1)+1) euler for the fixed base,bits=%d" % (k, n.bit_length()), n, [p, q])
note("strong pseudoprimes")
# C: Carmichael numbers
# (i) three factors: r - 1 divides pq - 1
cnt = 0
small = [p for p in ODD_PRIMES if p < 200]
for i, p in enumerate(small):
    for q in small[i + 1:]:
        m = p * q - 1
        for d in range(2, 4000, 2):
            if m % d == 0:
                for r in (d + 1, m // d + 1):
                    if r > q and is_prime(r):
                        n = p * q * r
                        if (n - 1) % (p - 1) == 0 and (n - 1) % (q - 1) == 0 and (n - 1) % (r - 1) == 0 and cnt < 400:
                            cnt += add("C:carmichael 3 factors%s" % (",euler" if euler_tag(n) else ""), n, [p, q, r])
# (ii) Chernick
for bits in (4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 170):
    found = 0
    for _ in range(150000):
        k = rng.getrandbits(bits) | (1 << (bits - 1))
        f = [6 * k + 1, 12 * k + 1, 18 * k + 1]
        if all(is_prime_fast(x) for x in f):
            n = math.prod(f)
            found += add("C:chernick,bits=%d%s" % (n.bit_length(), ",euler" if euler_tag(n) else ""), n, f)
            if k % 2 == 0 and is_prime_fast(36 * k + 1):
                f4 = f + [36 * k + 1]
                n4 = math.prod(f4)
                assert all((n4 - 1) % (x - 1) == 0 for x in f4)
                add("C:chernick 4 factors,bits=%d" % n4.bit_length(), n4, f4)
            if found == 3:
                break
# (iii) many factors: primes p with p-1 | L, subsets with product = 1 mod L
for L in (2 ** 4 * 3 ** 2 * 5 * 7 * 11 * 13, 2 ** 6 * 3 ** 3 * 5 ** 2 * 7 * 11, 2 ** 5 * 3 ** 2 * 5 * 7 * 11 * 13 * 17,
          2 ** 8 * 3 ** 4 * 5 ** 2 * 7 * 11, 2 ** 3 * 3 ** 3 * 5 * 7 * 11 * 13 * 17 * 19):
    divs = [1]
    m = L
    for q in PRIMES[:10]:
        e = 0
        while m % q == 0:
            m //= q
            e += 1
        divs = [d * q ** i for d in divs for i in range(e + 1)]
    cand = sorted(d + 1 for d in divs if math.gcd(d + 1, L) == 1 and is_prime(d + 1))
    rng.shuffle(cand)
    cand = cand[:26]
    A, B = cand[:13], cand[13:]
    table = {}
    for mask in range(1, 1 << len(A)):
        pr = 1
        for i in range(len(A)):
            if mask >> i & 1:
                pr = pr * A[i] % L
        table.setdefault(pr, mask)
    found = 0
    for mask in range(1, 1 << len(B)):
        pr = 1
        for i in range(len(B)):
            if mask >> i & 1:
                pr = pr * B[i] % L
        inv = pow(pr, -1, L)
        if inv in table:
            fs = [A[i] for i in range(len(A)) if table[inv] >> i & 1] + [B[i] for i in range(len(B)) if mask >> i & 1]
            n = math.prod(fs)
            assert all((n - 1) % (p - 1) == 0 for p in fs)
            found += add("C:carmichael %d factors%s" % (len(fs), ",euler" if euler_tag(n) else ""), n, fs)
            if found == 60:
                break
note("carmichael numbers")
# S: prime powers and near prime powers
plist = [p for p in ODD_PRIMES if p < 100] + [1093, 3511, 1006003] + [rand_prime(b) for b in (16, 32, 48, 64) for _ in range(20)] \
    + [rand_prime(b) for b in (128, 256) for _ in range(6)]
for p in plist:
    for e in (2, 3, 4, 5, 7):
        add("S:p^%d" % e, p ** e, [p] * e)
    q = next_prime(p + rng.randrange(2, 1000))
    add("S:p^2 q", p * p * q, [p, p, q])
    add("S:p^3 q", p ** 3 * q, [p, p, p, q])
note("prime powers")
# M: classical forms
for p in [q for q in PRIMES if q < 300]:
    n = (1 << p) - 1
    if not is_prime(n):
        add("M:mersenne composite 2^%d-1" % p, n)
for m in (5, 6, 7, 8, 9, 10):
    add("M:fermat F%d" % m, (1 << (1 << m)) + 1)
for b in range(2, 40, 2):
    for m in range(1, 8):
        n = b ** (1 << m) + 1
        if not is_prime(n):
            add("M:genfermat composite %d^%d+1" % (b, 1 << m), n)
for k in (3, 5, 7, 9, 11, 13, 15):
    for m in list(range(4, 70)) + [100, 127, 128, 200, 256]:
        for sign in (1, -1):
            n = (k << m) + sign
            if math.gcd(n, 3 * 5 * 7 * 11 * 13) == 1 and not is_prime(n):
                add("M:proth/riesel composite %d*2^%d%+d" % (k, m, sign), n)
for m in range(5, 61):
    for sign in (1, -1):
        n = math.factorial(m) + sign
        if not is_prime(n):
            add("M:factorial composite %d!%+d" % (m, sign), n)
for p in [q for q in PRIMES if 13 <= q <= 200]:
    for sign in (1, -1):
        n = math.prod(q for q in PRIMES if q <= p) + sign
        if not is_prime(n):
            add("M:primorial composite %d#%+d" % (p, sign), n)
for u in range(2, 70):
    for v in range(1, 30):
        for sign in (1, -1):
            n = 2 ** u * 3 ** v + sign
            if (u + v) % 7 == 0 and n % 5 and n % 7 and not is_prime(n):
                add("M:pierpont composite 2^%d*3^%d%+d" % (u, v, sign), n)
for m in range(3, 120):
    for sign in (1, -1):
        n = m * (1 << m) + sign
        if n % 3 and n % 5 and not is_prime(n):
            add("M:cullen/woodall composite %d*2^%d%+d" % (m, m, sign), n)
note("classical forms")
# X: every odd composite below 20000
ps = set(p for p in PRIMES if p < 20000)
for n in range(9, 20000, 2):
    if n not in ps:
        add("X:odd composite below 20000", n)
note("small composites")
with open(os.path.join(HERE, "inputs", "composites.txt"), "w") as f:
    for tag, n in rows:
        f.write("%s %d\n" % (tag, n))
c = collections.Counter(t.split(":")[0] for t, _ in rows)
print("families:", dict(c))
print("euler-pass tagged:", sum(",euler" in t or "euler for" in t for t, _ in rows))
