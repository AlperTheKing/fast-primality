#!/usr/bin/env python3
"""Inputs of the sanitizer review (deterministic: fixed seed).  Writes into in/.

holdout_<bits>.txt   first 25 lines of ../../../data/holdout_{512,1024,2048,4096}.txt, first 6 of 8192
constructed.txt      third column of ../../../review/composites/constructed.txt
edge.txt             0 1 2 3 4 9 15 2^64-1 2^64+13 2^127-1 2^521-1 and neighbours of word boundaries
pow2.txt, pow3.txt   primes (Miller-Rabin, 24 bases) and composites n with n-1 or n+1 divisible by
                     2^k or 3^k, k up to 600
hits.txt             more than 48 small primes in n-1, in n+1, and in both at once (CRT), primes and
                     the raw primorial neighbours
smooth.txt           primes with many small prime powers in n-1 and n+1 (partial anchors, 2-part
                     doubling, learning are likely); every residue of n mod 8
small_composites.txt 40 odd composites for the count mode
small_primes.txt     24 odd primes for the count mode
"""
import os, random

HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(HERE, "in")
os.makedirs(OUT, exist_ok=True)
rnd = random.Random(20261129)


def is_prime(n, rounds=24):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rnd.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_below(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(limit + 1) if sieve[i]]


PR = primes_below(1 << 20)
ODD = PR[1:]


def write(name, nums):
    with open(os.path.join(OUT, name), "w") as f:
        for n in nums:
            f.write("%d\n" % n)
    print("%-22s %d inputs, %d..%d bits" % (name, len(nums), min(n.bit_length() for n in nums), max(n.bit_length() for n in nums)))


def crt(r1, m1, r2, m2):
    return (r1 + m1 * ((r2 - r1) * pow(m1, -1, m2) % m2)) % (m1 * m2)


def search_prime(base, step, want=1, mod8=None, limit=200000):
    """primes base + j*step (j >= 0, small), optionally with a prescribed residue mod 8"""
    out = []
    for j in range(limit):
        n = base + j * step
        if n < 3 or n % 2 == 0:
            continue
        if mod8 is not None and n % 8 != mod8:
            continue
        if is_prime(n):
            out.append(n)
            if len(out) == want:
                break
    return out


# ---- holdouts and constructed composites
for bits, cnt in ((512, 25), (1024, 25), (2048, 25), (4096, 25), (8192, 6)):
    lines = [l.strip() for l in open(os.path.join(A4, "data", "holdout_%d.txt" % bits)) if l.strip() and not l.startswith("#")]
    write("holdout_%d.txt" % bits, [int(x) for x in lines[:cnt]])
cons = [int(l.split()[2]) for l in open(os.path.join(A4, "review", "composites", "constructed.txt")) if l.strip()]
write("constructed.txt", cons)

# ---- edge values
edge = [0, 1, 2, 3, 4, 5, 7, 9, 15, 21, 25, 49, 121, 127, 255, 257, 65535, 65537, 2**31 - 1, 2**32 - 1, 2**32 + 1, 2**32 + 15,
        2**61 - 1, 2**62 - 57, 2**62 + 135, 2**63 - 25, 2**63 + 29, 2**64 - 59, 2**64 - 1, 2**64 + 13, 2**64 + 1, 2**89 - 1,
        2**107 - 1, 2**127 - 1, 2**127 + 45, 2**128 - 159, 2**128 + 51, 2**128 + 1, 2**192 - 237, 2**255 - 19, 2**256 - 189,
        2**256 + 297, 2**521 - 1, 2**607 - 1, (2**127 - 1) ** 2, (2**61 - 1) * (2**89 - 1), 3**81, 3**80, 7**23, 10**18 + 9,
        10**19 + 51, 10**38 + 133, 2**1279 - 1]
write("edge.txt", edge)

# ---- n -+ 1 divisible by a large power of 2 or 3
pow2, pow3 = [], []
for kexp in (17, 30, 62, 63, 64, 65, 100, 127, 128, 129, 200, 255, 256, 300, 400, 512, 600):
    for sign in (1, -1):
        # prime 2^k * m + sign, m odd
        m = 2 * rnd.randrange(1, 50) + 1
        found = search_prime((2**kexp) * m + sign, (2**kexp) * 2, 1)
        pow2 += found
        # a composite of the same shape without small factors is unlikely to be found quickly: take the product shape
        pow2.append((2**kexp) * (2 * rnd.randrange(10**6, 10**7) + 1) + sign)
    # a proth-like number with a huge cofactor (n-1 = 2^k * m with m of 300 bits)
    pow2 += search_prime((2**kexp) * (2 * rnd.getrandbits(300) + 1) + 1, 2 ** (kexp + 1), 1)
for kexp in (12, 13, 14, 20, 40, 41, 80, 100, 150, 200, 300, 379, 400, 600):
    for sign in (1, -1):
        found = search_prime((3**kexp) * 2 * rnd.randrange(1, 50) + sign, (3**kexp) * 2, 1)
        pow3 += found
        pow3.append((3**kexp) * 2 * rnd.randrange(10**6, 10**7) + sign)
    # both at once: n-1 = 2^a 3^k m
    pow3 += search_prime((3**kexp) * (2**rnd.randrange(1, 40)) * (2 * rnd.getrandbits(64) + 1) + 1, (3**kexp) * 2**41, 1)
    # n = 1 mod 3^k and n = -1 mod 2^j 5^i
    M1, M2 = 3**kexp, 2 ** rnd.randrange(2, 30) * 5 ** rnd.randrange(1, 9)
    pow3 += search_prime(crt(1, M1, M2 - 1, M2), M1 * M2, 1)
write("pow2.txt", pow2)
write("pow3.txt", pow3)

# ---- more than 48 small primes on a side
hits = []
P60 = 1
for p in PR[:60]:
    P60 *= p
hits += [P60 + 1, P60 - 1]
A_ = 1
for p in ODD[:60]:
    A_ *= p
B_ = 1
for p in ODD[60:120]:
    B_ *= p
C_ = 1
for p in ODD[120:200]:
    C_ *= p
for m8 in (1, 3, 5, 7):
    hits += search_prime(2 * A_ + 1, 2 * A_, 1, m8)            # 60 odd primes in n-1
    hits += search_prime(2 * A_ - 1, 2 * A_, 1, m8)            # 60 odd primes in n+1
    hits += search_prime(crt(1, A_, B_ - 1, B_), A_ * B_, 1, m8)  # 60 in n-1 and 60 other ones in n+1
    hits += search_prime(crt(1, B_, A_ - 1, A_), A_ * B_, 1, m8)  # the other way round
    hits += search_prime(crt(1, A_ * C_, B_ - 1, B_), A_ * B_ * C_, 1, m8)  # 140 in n-1, 60 in n+1
# squares of small primes as well: 3^2 5^2 ... in n-1 and in n+1 with full lists (partial anchors with full lists)
A2 = 1
for p in ODD[:50]:
    A2 *= p * p
B2 = 1
for p in ODD[50:100]:
    B2 *= p * p
for m8 in (1, 3, 5, 7):
    hits += search_prime(crt(1, A2, B2 - 1, B2), A2 * B2, 1, m8)
    hits += search_prime(crt(1, B2, A2 - 1, A2), A2 * B2, 1, m8)
# composites with full lists: product of two primes = 1 mod A_, and Carmichael-like 1 mod A_
pa = search_prime(2 * A_ + 1, 2 * A_, 3)
hits += [pa[0] * pa[1], pa[0] * pa[2], pa[0] * pa[1] * pa[2], crt(1, A_, B_ - 1, B_) + A_ * B_ * 2 * 7]
write("hits.txt", hits)

# ---- smooth n-1 and n+1 with prime powers: partial anchors, 2-part doubling, learning
smooth = []
small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 101, 103, 211, 1009, 2003]
for target_bits in (96, 128, 160, 192, 256, 320, 384, 512, 768, 1024, 1536):
    for rep in range(6):
        ps = small[:]
        rnd.shuffle(ps)
        half = rnd.randrange(3, 12)
        # the 2-part: 2^a exactly in n-1 (rep even) or in n+1 (rep odd); a = 1 leaves it to the other side
        a2 = (3, 2, 5, 3, 16, 1, 4, 12)[(rep + target_bits // 32) % 8]
        M1 = 1
        for p in ps[:half]:
            M1 *= p ** rnd.choice((1, 1, 2, 2, 3, 4, 5))
        M2 = 1
        for p in ps[half : half + rnd.randrange(0, 10)]:
            M2 *= p ** rnd.choice((1, 1, 2, 3, 4))
        if rep % 2 == 0:
            M1 *= 2 ** (a2 + 1)
            base = crt(1 + M1 // 2, M1, M2 - 1, M2)  # n-1 = 2^a2 * odd
        else:
            M2 *= 2 ** (a2 + 1)
            base = crt(1, M1, M2 // 2 - 1, M2)  # n+1 = 2^a2 * odd
        step = M1 * M2
        pad = target_bits - step.bit_length()
        if pad > 2:
            base += step * rnd.getrandbits(pad)
        smooth += search_prime(base, step, 1)
write("smooth.txt", smooth)

# ---- count mode
comp = [15, 21, 27, 33, 35, 39, 45, 51, 55, 57, 63, 65, 69, 75, 77, 85, 87, 91, 93, 95, 99, 105, 111, 115, 117, 119, 123, 125,
        129, 133, 135, 143, 145, 147, 153, 165, 175, 185, 189, 195]
assert len(comp) == 40 and not any(is_prime(c) for c in comp)
write("small_composites.txt", comp)
write("small_primes.txt", [p for p in PR if 5 <= p <= 131 and p % 2][:24])
big = [341, 561, 645, 703, 1105, 1387, 1729, 1905, 2047, 2465, 2701, 2821, 3277, 4033, 6601, 8911, 10585, 15841, 29341, 46657, 65281, 104653, 2**24 - 3, 2**24 - 1]
write("count_larger.txt", big)
