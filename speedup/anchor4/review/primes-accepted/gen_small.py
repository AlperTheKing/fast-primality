"""Lists (a) and (b): primes below 2 000 000 (sieve) and primes below 2^64
(trial division below 4e12, deterministic Miller-Rabin with 12 bases above)."""
import os
import random
import sys

import plib
from plib import SMALL, prove, jacobi

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "lists")
os.makedirs(OUT, exist_ok=True)
rng = random.Random(20261128)
LIM = 1 << 64


def write(name, xs):
    xs = sorted(set(xs))
    for x in xs:
        assert prove(x) is True, x
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(map(str, xs)) + "\n")
    print("%-28s %7d primes  [%d .. %d]" % (name, len(xs), xs[0], xs[-1]))


def next_prime(n):
    n += 1
    while not prove(n):
        n += 1
    return n


def prev_prime(n):
    if n <= 3:
        return 3
    n -= 1
    while not prove(n):
        n -= 1
    return n


# ---- (a)
write("a_sieve.txt", SMALL)

# ---- (b1) random primes of 30..64 bits
b1 = []
for bits in range(30, 65):
    got = 0
    while got < 300:
        n = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if prove(n):
            b1.append(n)
            got += 1
write("b_random_30_64.txt", b1)

# ---- (b2) next to powers of two, and next to the shortcut thresholds bound^2
b2 = []
for e in range(3, 65):
    n = 1 << e
    for _ in range(6):
        n = prev_prime(n)
        b2.append(n)
    if e < 64:
        n = 1 << e
        for _ in range(6):
            n = next_prime(n)
            b2.append(n)
for center in (4096, 2048 * 2048, 4096 * 4096, 10**12, 64 * 64, 1 << 62, 1 << 63, 200, 2 * 10**6, 4 * 10**12, 61 * 61, 67 * 67):
    n = center
    for _ in range(8):
        n = prev_prime(n)
        b2.append(n)
    n = center
    for _ in range(8):
        n = next_prime(n)
        b2.append(n)
write("b_near_powers.txt", b2)

# ---- (b3) structured primes below 2^64
b3 = []
tags = {}


def add(n, tag):
    if 2 < n < LIM and prove(n):
        b3.append(n)
        tags.setdefault(tag, 0)
        tags[tag] += 1
        return True
    return False


# Mersenne, Fermat
for p in (3, 5, 7, 13, 17, 19, 31, 61):
    add((1 << p) - 1, "mersenne")
for e in (1, 2, 4, 8, 16):
    add((1 << e) + 1, "fermat")
# Proth k 2^m + 1 and Riesel k 2^m - 1, small k
for m in range(8, 63):
    c = 0
    for k in range(1, 400, 2):
        if c >= 3:
            break
        if k < (1 << m) and add(k * (1 << m) + 1, "proth"):
            c += 1
    c = 0
    for k in range(1, 400, 2):
        if c >= 3:
            break
        if add(k * (1 << m) - 1, "riesel"):
            c += 1
# high powers of one odd prime in n -+ 1
for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 1021, 1031, 2039, 2053):
    e = 1
    while q ** (e + 1) < (1 << 62):
        e += 1
    for ee in sorted(set([e, e - 1, max(1, e // 2), 3, 2])):
        if ee < 1 or q ** ee >= (1 << 62):
            continue
        for sign in (1, -1):
            c = 0
            for j in range(1, 4000):
                if c >= 3:
                    break
                n = 2 * q ** ee * j + sign
                if n >= LIM:
                    break
                if add(n, "qpow"):
                    c += 1
# cubes / squares of hashed primes with n of 28..40 bits (many rounds at high targets)
for q in (53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101):
    for sign in (1, -1):
        c = 0
        j = rng.randrange(700, 3000)
        while c < 6:
            j += 1
            if add(2 * q ** 3 * j + sign, "cube"):
                c += 1
        c = 0
        j = 1 << 40
        while c < 3:
            j += 1
            if add(2 * q ** 3 * j + sign, "cube"):
                c += 1
for q in (103, 211, 509, 1019, 1021):
    for sign in (1, -1):
        c = 0
        j = rng.randrange(100, 3000)
        while c < 6:
            j += 1
            if add(2 * q * q * j + sign, "square"):
                c += 1
# primorial j P# +- 1
P = 1
for p in SMALL[:15]:
    P *= p
    for sign in (1, -1):
        c = 0
        for j in range(1, 3000):
            if c >= 4:
                break
            n = P * j + sign
            if n >= LIM:
                break
            if add(n, "primorial"):
                c += 1
# both sides rich: n = 1 mod A, n = -1 mod B
for A, B in ((2 * 3 * 5 * 7 * 11 * 13, 17 * 19 * 23 * 29 * 31), (2 * 3**5 * 7**3, 4 * 5**4 * 11**2), (2 * 53**2 * 59, 4 * 61**2 * 67),
             (2 * 1009 * 1013, 4 * 1019 * 1021), (2 * 999983, 4 * 999979), (2 * 999983 * 3, 4 * 999979 * 5), (2 * 2039 * 2053, 4 * 2063 * 2069)):
    # n = A x + 1 = -1 mod B
    x0 = (-2) * pow(A, -1, B // 4 if B % 4 == 0 else B) % (B // 4 if B % 4 == 0 else B)
    mod = B // 4 if B % 4 == 0 else B
    c = 0
    for j in range(0, 200000):
        if c >= 6:
            break
        x = x0 + mod * j
        n = A * x + 1
        if n >= LIM:
            break
        if (n + 1) % B == 0 and add(n, "bothsides"):
            c += 1
# safe primes and doubly poor primes
for bits in range(12, 64):
    c = 0
    t = 0
    while c < 6 and t < 200000:
        t += 1
        q = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if prove(q) and prove(2 * q + 1):
            add(2 * q + 1, "safe")
            c += 1
for bits in range(24, 64):
    c = 0
    t = 0
    while c < 3 and t < 400000:
        t += 1
        q = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        n = 2 * q + 1
        if n % 12 == 11 and prove(q) and prove(n) and prove((n + 1) // 12):
            add(n, "doublypoor")
            c += 1
# large least quadratic non-residue: n = 1 mod 8, and every odd prime <= 29 a residue
M1 = 8 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29
best = []
for j in range(1, 400000):
    n = M1 * j + 1
    if n >= LIM:
        break
    # least non-residue
    lnr = next((p for p in SMALL[:200] if jacobi(p, n) != 1), None)
    if lnr is None:
        continue
    if lnr >= 53 and prove(n):
        best.append((lnr, n))
best.sort(reverse=True)
for lnr, n in best[:150]:
    add(n, "lnr")
print("largest least non-residues (n = 1 mod 8.3.5...29):", [b[0] for b in best[:10]])
# the same without making n-1 smooth: n = 4 mod p for the odd primes <= 29 (4 is a square)
M2 = 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29
n0 = None
for x in range(4, 8 * M2, M2):
    if x % 8 == 1:
        n0 = x
        break
best2 = []
for j in range(0, 400000):
    n = n0 + 8 * M2 * j
    if n >= LIM:
        break
    lnr = next((p for p in SMALL[:200] if jacobi(p, n) != 1), None)
    if lnr is None:
        continue
    if lnr >= 47 and prove(n):
        best2.append((lnr, n))
best2.sort(reverse=True)
for lnr, n in best2[:150]:
    add(n, "lnr4")
print("largest least non-residues (n = 4 mod p):", [b[0] for b in best2[:10]])
# below 2e6: the primes with the largest least non-residue
small_lnr = sorted(((next(p for p in SMALL if jacobi(p, n) != 1), n) for n in SMALL[2:] if n % 8 == 1), reverse=True)[:40]
for lnr, n in small_lnr:
    add(n, "lnr_small")
print("largest least non-residues below 2e6:", small_lnr[:5])
write("b_structured.txt", b3)
print(tags)
