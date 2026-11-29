#!/usr/bin/env python3
"""Second batch: the special shapes of gen_primes.py at 500..1100 bits (the sizes of the author's
random corpus), and random primes of sizes between the boundary sizes.
usage: gen_primes2.py PART   PART in 0..3 (run the four in parallel); writes inputs/primes_M<PART>.txt"""
import math, os, random, sys, time
from pf_common import ODD_PRIMES, PRIMES, a4_base, anchor_bound, crt, is_prime, is_prime_fast, jacobi, prev_prime, val
from gen_primes import Gen, SEEDS, search, rand_prime_bits, rand_with_bits, qr_class

part = int(sys.argv[1])
SEEDS["M%d" % part] = 5000 + part
G = Gen("M%d" % part)
rng = G.rng
jobs = []


def job(f):
    jobs.append(f)
    return f


# n -/+ 1 = 2^k m at 512 and 1024 bits
for k in (1, 2, 3, 8, 15, 16, 17, 32, 63, 64, 65, 100, 200, 300, 500, 1000):
    for bits in (512, 1024):
        for sign, letter in ((1, "b"), (-1, "c")):
            if bits - k >= 8:
                def f(k=k, bits=bits, sign=sign, letter=letter):
                    n = search(rng, bits - k - 1, lambda h: ((2 * h + 1) << k) + sign)
                    if n:
                        G.add("%s:k=%d,bits=%d" % (letter, k, n.bit_length()), n)
                job(f)
# prime powers
for q, v in ((3, 12), (3, 13), (3, 40), (3, 41), (3, 200), (5, 8), (5, 9), (5, 27), (5, 100), (7, 7), (7, 8), (7, 23),
             (11, 5), (11, 6), (11, 18), (13, 5), (13, 6), (13, 17), (53, 3), (101, 3), (1021, 2), (2039, 2), (5449, 1),
             (10007, 1), (10007, 2), (21841, 1)):
    for bits in (512, 1024):
        for sign, side in ((1, "-"), (-1, "+")):
            def f(q=q, v=v, bits=bits, sign=sign, side=side):
                Q = q ** v
                mb = bits - Q.bit_length()
                if mb < 8:
                    return
                n = search(rng, mb - 1, lambda h: None if (2 * h) % q == 0 else Q * 2 * h + sign)
                if n:
                    G.add("d:%d^%d|n%s1,bits=%d" % (q, v, side, n.bit_length()), n)
            job(f)
for (q1, v1, q2, v2) in ((3, 41, 5, 28), (3, 12, 5, 8), (7, 23, 3, 40), (1021, 2, 2039, 2), (3, 100, 5, 60), (13, 17, 11, 18)):
    for r4 in (1, 3):
        for bits in (512, 1024):
            def f(q1=q1, v1=v1, q2=q2, v2=v2, r4=r4, bits=bits):
                r, M = crt([r4, 1, q2 ** v2 - 1], [4, q1 ** v1, q2 ** v2])
                n = search(rng, bits - M.bit_length(), lambda k: r + k * M,
                           accept=lambda n: val(n - 1, q1) == v1 and val(n + 1, q2) == v2)
                if n:
                    G.add("d:both %d^%d|n-1,%d^%d|n+1,bits=%d" % (q1, v1, q2, v2, n.bit_length()), n)
            job(f)
# only the prime 2 below the bound on n-1
for s in (2, 3, 4, 8, 16, 17, 64):
    for bits in (512, 1024):
        def f(s=s, bits=bits):
            qs = [p for p in ODD_PRIMES if p <= anchor_bound(bits)]

            def make(h):
                m = 2 * h + 1
                for q in qs:
                    if m % q == 0:
                        return None
                return (m << s) + 1
            n = search(rng, bits - s - 1, make, tries=2000000)
            if n:
                G.add("i:only 2 on n-1,s=%d,bits=%d" % (s, n.bit_length()), n)
        job(f)
# few small factors on both sides
for bits in (768, 1024):
    for r8 in (1, 3, 5, 7):
        def f(bits=bits, r8=r8):
            qs = [p for p in PRIMES if 5 <= p <= anchor_bound(bits)]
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
                    G.add("f:few small factors,bits=%d,n=%dmod8" % (bits, r8), n)
                    return
        job(f)
# large least non-residue at 1024 bits
for mode, Y in (("one", 251), ("qr", 499), ("qr7", 499), ("m1", 199), ("qr", 251), ("qr7", 251)):
    def f(mode=mode, Y=Y):
        r, M = qr_class(rng, Y, mode)
        n = search(rng, max(20, 1024 - M.bit_length()), lambda k: r + k * M, tries=200000)
        if n:
            a = a4_base(n)
            assert a == 0 or a > Y
            G.add("h:%s,all primes<=%d residues,a=%d,n=%dmod8,bits=%d" % (mode, Y, a, n % 8, n.bit_length()), n)
    job(f)
# anchors of partial order and learning at 512 bits (found by search)
for q, v in ((3, 12), (5, 8), (7, 7), (11, 5), (13, 5), (53, 3), (1021, 2)):
    for sign, side in ((1, "-"), (-1, "+")):
        for _ in range(3):
            def f(q=q, v=v, sign=sign, side=side):
                Q = q ** v
                n = search(rng, 512 - Q.bit_length() - 1, lambda h: None if (2 * h) % q == 0 else Q * 2 * h + sign)
                if n:
                    G.add("j:random order at %d^%d|n%s1,bits=%d" % (q, v, side, n.bit_length()), n)
            job(f)
for q in (3, 5, 7, 11, 23, 47):
    for s in (1, 2, 8):
        def f(q=q, s=s):
            def power(n):
                a = a4_base(n)
                return a and pow(a, (n - 1) // q, n) == 1
            n = search(rng, 500, lambda h: None if (2 * h + 1) % q == 0 else ((q * (2 * h + 1)) << s) + 1, tries=2000000, accept=power)
            if n:
                G.add("k:learn q=%d,s=%d,bits=%d" % (q, s, n.bit_length()), n)
        job(f)
# random sizes between the boundary sizes
for i in range(160):
    def f(i=i):
        bits = random.Random(777 + i).choice(list(range(141, 190)) + list(range(202, 254)) + list(range(259, 312)) + list(range(317, 398))
                                              + list(range(403, 500)) + list(range(521, 1023)))
        G.add("a:random size,bits=%d" % bits, rand_prime_bits(rng, bits))
    job(f)

for i, f in enumerate(jobs):
    if i % 4 == part:
        f()
G.save()
