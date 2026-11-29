#!/usr/bin/env python3
"""Generate labelled inputs for the large-n battery.  Output lines: 'P|C tag n'.
Candidates of each family are screened with the plain a4 binary (fast) and every label is
then established independently in Python (Miller-Rabin with random bases / a witness)."""
import random
import subprocess
import sys

import rv

sys.set_int_max_str_digits(0)
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 20261128)
fam = []  # (tag, generator, tries, want_primes, want_composites)


def add(tag, g, tries=400, wp=1, wc=1):
    fam.append((tag, g, tries, wp, wc))


for bits in (63, 64, 65, 96, 127, 128, 129, 192, 256, 384, 512, 1024, 2048, 4096):
    add("rand%d" % bits, (lambda b: lambda: rng.getrandbits(b) | (1 << (b - 1)) | 1)(bits),
        tries=6 * bits if bits <= 1024 else 2500, wp=3 if bits <= 1024 else 1, wc=3)

for e in (61, 62, 63, 64, 65, 100, 127, 128, 200, 500, 1000, 2000, 3000):
    for sign in (1, -1):
        for sbits in (8, 40, 300):
            add("pow2e%d_s%d%+d" % (e, sbits, sign),
                (lambda e, s, sb: lambda: (rng.getrandbits(sb) | 1) * (1 << e) + s)(e, sign, sbits),
                tries=min(3000, 3 * (e + sbits)) if e <= 1000 else 1200)

for q, e in ((3, 40), (3, 41), (3, 100), (5, 27), (5, 60), (7, 23), (47, 12), (53, 11), (1021, 7), (2039, 6), (3, 700)):
    for sign in (1, -1):
        add("oddpow%d^%d%+d" % (q, e, sign),
            (lambda q, e, s: lambda: 2 * (rng.getrandbits(40) | 1) * q ** e + s)(q, e, sign), tries=1500)
for sign in (1, -1):
    add("bigpowers%+d" % sign, (lambda s: lambda: 2 ** 70 * 3 ** 45 * 5 ** 30 * (rng.getrandbits(64) | 1) + s)(sign),
        tries=1500)

PR = rv._PR
for cnt in (10, 30, 46, 47, 48, 49, 60, 100, 200):
    for sign in (1, -1):
        for lo_idx in (1, 15, 60):
            for powers in (False, True):
                base = 2
                for p in PR[lo_idx:lo_idx + cnt]:
                    base *= p ** (rng.choice((1, 1, 2, 3)) if powers else 1)
                add("many%d@%d%s%+d" % (cnt, lo_idx, "pw" if powers else "", sign),
                    (lambda b, s: lambda: b * (rng.getrandbits(64) | 1) + s)(base, sign),
                    tries=min(2500, 2 * base.bit_length() + 200))

for cnt in (20, 48, 60):
    M1, M2 = 4, 1
    for i, p in enumerate(PR[1:1 + 2 * cnt]):
        if i % 2 == 0:
            M1 *= p
        else:
            M2 *= p
    r = (M2 * pow(M2, -1, M1) - M1 * pow(M1, -1, M2)) % (M1 * M2)
    add("bothsides%d" % cnt, (lambda r, M: lambda: r + M * rng.getrandbits(48))(r, M1 * M2), tries=2500)
    M1b, M2b = M1 // 4, M2 * 8
    r = (M2b * pow(M2b, -1, M1b) - M1b * pow(M1b, -1, M2b)) % (M1b * M2b)
    add("bothsides3mod4_%d" % cnt, (lambda r, M: lambda: r + M * rng.getrandbits(48))(r, M1b * M2b), tries=2500)

out = []
# screen
for tag, g, tries, wp, wc in fam:
    cands = []
    for _ in range(tries):
        n = g()
        if n > 2 and n % 2:
            cands.append(n)
    p = subprocess.run([rv.A4], input="\n".join(map(str, cands)) + "\n", capture_output=True, text=True)
    verd = p.stdout.strip().split("\n")
    gp = gc = 0
    for n, v in zip(cands, verd):
        if v.startswith("composite"):
            if gc < wc:
                # independent label: must have a Miller-Rabin witness
                if not rv.is_prime(n):
                    out.append(("C", tag, n))
                    gc += 1
                else:
                    out.append(("P", tag + "!a4-said-composite", n))
        else:
            if gp < wp:
                if rv.is_prime(n):
                    out.append(("P", tag, n))
                    gp += 1
                else:
                    out.append(("C", tag + "!a4-said-prime", n))
        if gp >= wp and gc >= wc:
            break

# fixed composites
for bits in (64, 128, 256, 512, 1024, 2048):
    p, q = rv.rand_prime(bits // 2, rng), rv.rand_prime(bits - bits // 2, rng)
    out.append(("C", "semiprime%d" % bits, p * q))
k = 1
found = 0
while found < 6:
    k += 1
    a, b, c = 6 * k + 1, 12 * k + 1, 18 * k + 1
    if rv.is_prime(a) and rv.is_prime(b) and rv.is_prime(c):
        out.append(("C", "chernick", a * b * c))
        found += 1
for bits in (100, 300):
    m = rng.getrandbits(bits)
    while True:
        m += 1
        a, b, c = 6 * m + 1, 12 * m + 1, 18 * m + 1
        if all(x % p for x in (a, b, c) for p in PR[:200]) and rv.is_prime(a) and rv.is_prime(b) and rv.is_prime(c):
            out.append(("C", "chernick%d" % bits, a * b * c))
            break
for bits in (64, 256, 1024):
    p = rv.rand_prime(bits // 2, rng)
    out.append(("C", "square%d" % bits, p * p))
    out.append(("C", "cube%d" % bits, rv.rand_prime(bits // 3, rng) ** 3))
    out.append(("C", "p2q%d" % bits, rv.rand_prime(bits // 3, rng) ** 2 * rv.rand_prime(bits // 3, rng)))
    out.append(("C", "smallfactor%d" % bits, 1048573 * rv.rand_prime(bits - 20, rng)))
    out.append(("C", "smallfactor3_%d" % bits, 3 * rv.rand_prime(bits - 2, rng)))

for kind, tag, n in out:
    print(kind, tag, n)
