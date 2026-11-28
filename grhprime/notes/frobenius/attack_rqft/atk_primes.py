#!/usr/bin/env python3
"""Try to make the specified RQFT reject a prime (task item 3a).

  python3 atk_primes.py range LO HI PAIRS SEED    every prime in (LO, HI]
  python3 atk_primes.py special PAIRS SEED        special primes (Mersenne, Fermat, k 2^e +- 1, small s')
  python3 atk_primes.py many P COUNT SEED         one prime, COUNT qualifying pairs
For each prime: random pairs (b, c) in [1, n-1]^2 are drawn until PAIRS of them qualify (P3);
every qualifying pair goes through the ladder (5.10) and the triple evaluation (4.8), every
fourth also through the plain definition; one complete iteration (S1, S2, search, ladder) per prime.
Any gcd exit, skip of a full iteration, or rejection is printed.
"""
import math
import os
import random
import sys
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A
from sympy import isprime, primerange


def check_prime(n, pairs, rng, stats, plain_every=4):
    got = 0
    while got < pairs:
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        stats['drawn'] += 1
        st = A.pair_stage(n, b, c)
        if st == 'gcd':
            stats['gcd'] += 1
            print('GCD EXIT FOR PRIME', n, b, c, flush=True)
            continue
        if st == 'symbols':
            continue
        got += 1
        stats['qual'] += 1
        for m in ('ladder', 'triple') + (('plain',) if stats['qual'] % plain_every == 0 else ()):
            stage, j, w, y = A.STEPS[m](n, b, c)
            stats['eval_' + m] += 1
            if stage != 'pass':
                stats['rejected'] += 1
                print('PRIME REJECTED', m, n, b, c, stage, flush=True)
            else:
                stats['j%d' % min(j, 9)] += 0 if m != 'ladder' else 1
    v, stage, d = A.rqft(n, rng, method='ladder')
    stats['iterations'] += 1
    if v != 'probable_prime' or stage != 'pass':
        stats['iter_bad'] += 1
        print('ITERATION NOT PASSED', n, v, stage, d, flush=True)


def report(stats, t0, label):
    s = dict(stats)
    s['seconds'] = round(time.time() - t0)
    print(label, s, flush=True)


def new_stats():
    from collections import Counter
    return Counter()


def special_primes():
    out = []
    for e in (17, 19, 31, 61, 89, 107, 127, 521, 607, 1279):
        out.append(((1 << e) - 1, 'M%d' % e))
    for f in (65537,):
        out.append((f, 'F16'))
    for e in (17, 18, 19, 20, 24, 32, 40, 48, 63, 64, 100, 128, 256, 511, 512, 1000):
        for sgn in (1, -1):
            k = 1
            while not isprime(k * (1 << e) + sgn) or k * (1 << e) + sgn <= 50000:
                k += 2
            out.append((k * (1 << e) + sgn, '%d*2^%d%+d' % (k, e, sgn)))
    # small s' (t small) and all-ones / one-then-zeros t, with r' = 2, 3 and larger
    for rp in (2, 3, 5, 12):
        for a in range(8, 120, 9):
            for sp in ((1 << a) - 1, (1 << a) + 1, 3, 5, 7, 9):
                for cls in (1, 3):
                    n = (sp << rp) + 1 if cls == 1 else (sp << rp) - 1
                    if n > 50000 and isprime(n) and n.bit_length() <= 140:
                        out.append((n, "s'=%s r'=%d class%d" % (sp if sp < 10 else '2^%d%+d' % (a, sp - (1 << a)), rp, cls)))
    seen = set()
    res = []
    for n, k in out:
        if n not in seen:
            seen.add(n)
            res.append((n, k))
    return res


if __name__ == '__main__':
    mode = sys.argv[1]
    t0 = time.time()
    if mode == 'range':
        lo, hi, pairs, seed = (int(v) for v in sys.argv[2:6])
        rng = random.Random(seed)
        st = new_stats()
        for p in primerange(lo + 1, hi + 1):
            st['primes'] += 1
            check_prime(p, pairs, rng, st)
            if st['primes'] % 20000 == 0:
                report(st, t0, 'progress')
        report(st, t0, 'range (%d, %d] pairs %d seed %d:' % (lo, hi, pairs, seed))
    elif mode == 'special':
        pairs, seed = int(sys.argv[2]), int(sys.argv[3])
        rng = random.Random(seed)
        st = new_stats()
        sp = special_primes()
        for n, kind in sp:
            st['primes'] += 1
            check_prime(n, pairs if n.bit_length() < 200 else max(20, pairs // 20), rng, st, plain_every=4 if n.bit_length() < 200 else 50)
        report(st, t0, 'special primes (%d of them, %d..%d bits) seed %d:' % (len(sp), min(n.bit_length() for n, _ in sp), max(n.bit_length() for n, _ in sp), seed))
    elif mode == 'many':
        n, count, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        rng = random.Random(seed)
        st = new_stats()
        st['primes'] = 1
        check_prime(n, count, rng, st)
        report(st, t0, 'prime %d, %d pairs, seed %d:' % (n, count, seed))
