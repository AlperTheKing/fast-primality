#!/usr/bin/env python3
"""Generate cases (N B C) for the differential test of atk_rqft.py against ../rqft_ref.py.

python3 atk_gen.py SEED OUTDIR  writes OUTDIR/diff_full.txt (S1, S2 on), OUTDIR/diff_core.txt
(S1, S2 omitted) and the kinds of the cases in OUTDIR/diff_full.kind, OUTDIR/diff_core.kind.
"""
import math
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A
import atk_nt as T
from sympy import isprime, nextprime, randprime

seed = int(sys.argv[1])
outdir = sys.argv[2]
rng = random.Random(seed)
full, core = [], []


def add(lst, n, b, c, kind):
    assert 1 <= b < n and 1 <= c < n
    lst.append((n, b, c, kind))


def qualifying_pair(n, maxtries=400):
    for _ in range(maxtries):
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        st = A.pair_stage(n, b, c)
        if st != 'symbols':
            return b, c
    return rng.randrange(1, n), rng.randrange(1, n)


def pairs_for(lst, n, kind, nrand, nqual):
    for _ in range(nrand):
        add(lst, n, rng.randrange(1, n), rng.randrange(1, n), kind + '/random')
    for _ in range(nqual):
        b, c = qualifying_pair(n)
        add(lst, n, b, c, kind + '/qual')


def rbits():
    u = rng.random()
    if u < 0.5:
        return rng.randrange(17, 65)
    if u < 0.8:
        return rng.randrange(65, 257)
    return rng.randrange(257, 601)


def rprime(bits, lo=50001):
    lo = max(lo, 1 << (bits - 1))
    return randprime(lo, 1 << bits)


# 1. random primes
for _ in range(3100):
    pairs_for(full, rprime(rbits()), 'prime', 4, 4)

# 2. special primes
special = []
for e in (17, 19, 31, 61, 89, 107, 127, 521, 607):
    special.append(((1 << e) - 1, 'mersenne%d' % e))
for f in (5, 17, 257, 65537):
    special.append((f, 'fermat%d' % f))
for e in (20, 32, 50, 64, 100, 128, 200, 256, 300, 400):
    for sgn in (1, -1):
        k = 1
        while not isprime(k * (1 << e) + sgn):
            k += 2
        special.append((k * (1 << e) + sgn, 'k2e%+d_e%d' % (sgn, e)))
        if isprime(3 * (1 << e) + sgn):
            special.append((3 * (1 << e) + sgn, '3_2e%+d_e%d' % (sgn, e)))
for e in range(17, 120, 7):         # small s' (t = 0, 1, 2, 3): s' 2^e +- 1 with s' = 3, 5, 7
    for sp in (3, 5, 7):
        for sgn in (1, -1):
            v = sp * (1 << e) + sgn
            if isprime(v):
                special.append((v, 'sp%d_2e%+d' % (sp, sgn)))
for n, kind in special:
    pairs_for(full, n, 'special:' + kind, 20, 20)

# 3. composites with all prime factors above 50000
def rcomposite_parts(k):
    tot = rbits()
    per = max(17, tot // k)
    return [rprime(rng.randrange(17, per + 2)) for _ in range(k)]

for _ in range(1600):
    k = rng.choice((2, 2, 2, 3, 3, 4, 5))
    ps = rcomposite_parts(k)
    n = 1
    for p in ps:
        n *= p
    pairs_for(full, n, 'comp%d' % k, 2, 2)
for _ in range(300):
    p = rprime(rng.randrange(17, 120))
    q = rprime(rng.randrange(17, 120))
    for n, kind in ((p ** 3, 'p3'), (p * p * q if p != q else p ** 3, 'p2q'), (p * p, 'p2')):
        pairs_for(full, n, kind, 2, 2)
m, cnt = 8334, 0                    # Chernick (6m+1)(12m+1)(18m+1) with 6m+1 > 50000
while cnt < 150:
    m += rng.randrange(1, 3000)
    if isprime(6 * m + 1) and isprime(12 * m + 1) and isprime(18 * m + 1):
        pairs_for(full, (6 * m + 1) * (12 * m + 1) * (18 * m + 1), 'chernick', 4, 4)
        cnt += 1
for _ in range(1500):
    n = rng.randrange(1 << 29, 1 << rng.randrange(30, 500)) | 1
    pairs_for(full, n, 'randodd', 1, 1)

# 4. constructed composites with prescribed outcomes
def structured_pq(p):
    forms = []
    for mm in range(1, 60):
        for kind, q in (('q=m(p-1)-1', mm * (p - 1) - 1), ('q=m(p+1)+1', mm * (p + 1) + 1),
                        ('q=m(p-1)+1', mm * (p - 1) + 1), ('q=m(p+1)-1', mm * (p + 1) - 1),
                        ('q=m(p^2-1)+1', mm * (p * p - 1) + 1), ('q=m(p^2-1)-1', mm * (p * p - 1) - 1)):
            if q > 50000 and q != p and isprime(q):
                forms.append((kind, q))
    return forms

made = {'pass': 0, 'fail4': 0, 'fail5': 0}
for _ in range(700):
    p = rprime(rng.randrange(17, 48))
    forms = structured_pq(p)
    rng.shuffle(forms)
    for kind, q in forms[:3]:
        for want in ('pass', 'fail4', 'fail5'):
            cs = T.construct([p, q], want, rng)
            if cs:
                add(full, cs[0], cs[1], cs[2], 'built-' + want + ':' + kind)
                made[want] += 1
# three primes, Chernick shape (the constructor finds what the local groups allow)
for _ in range(120):
    while True:
        m = rng.randrange(8334, 10 ** 6)
        if isprime(6 * m + 1) and isprime(12 * m + 1) and isprime(18 * m + 1):
            break
    for want in ('pass', 'fail4', 'fail5'):
        cs = T.construct([6 * m + 1, 12 * m + 1, 18 * m + 1], want, rng)
        if cs:
            add(full, cs[0], cs[1], cs[2], 'built-' + want + ':chernick')
            made[want] += 1
print('constructed (full):', made)

# 5. core mode: small composites, products of small primes, constructions with small primes
small_primes = [p for p in A.primes_upto(3000) if p > 2]
for _ in range(9000):
    n = rng.randrange(9, 10 ** 6) | 1
    if isprime(n):
        continue
    pairs_for(core, n, 'smallodd', 1, 1)
for _ in range(4000):
    k = rng.choice((2, 2, 3, 3, 4, 5))
    ps = sorted(rng.sample(small_primes, k))
    n = 1
    for p in ps:
        n *= p
    pairs_for(core, n, 'smallsqfree%d' % k, 1, 2)
made = {'pass': 0, 'fail4': 0, 'fail5': 0}
for _ in range(3000):
    k = rng.choice((2, 2, 3, 3, 5))
    ps = sorted(rng.sample(small_primes[1:], k))
    for want in ('pass', 'fail4', 'fail5'):
        cs = T.construct(ps, want, rng)
        if cs:
            add(core, cs[0], cs[1], cs[2], 'built-small-' + want)
            made[want] += 1
print('constructed (core):', made)

# 6. edge pairs
for _ in range(500):
    isp = rng.random() < 0.5
    n = rprime(rbits()) if isp else rng.randrange(1 << 20, 1 << max(21, rbits())) | 1
    vals = sorted({1, 2, n - 1, n - 2, (n - 1) // 2, (n + 1) // 2})
    for b in vals:
        for c in vals:
            add(full if isp else core, n, b, c, 'edge-' + ('prime' if isp else 'odd'))

# 7. forced gcd exits for composites with large factors
for _ in range(700):
    p, q = rprime(rng.randrange(17, 100)), rprime(rng.randrange(17, 100))
    if p == q:
        continue
    n = p * q
    b = p * rng.randrange(1, q)
    add(full, n, b, rng.randrange(1, n), 'gcd-b')
    add(full, n, rng.randrange(1, n), p * rng.randrange(1, q), 'gcd-c')
    b = rng.randrange(1, n)
    cp = (-b * b * pow(4, -1, p)) % p          # D = 0 mod p
    c = T.crt([cp, rng.randrange(1, q)], [p, q])
    if c:
        add(full, n, b, c, 'gcd-D')

for name, lst in (('diff_full', full), ('diff_core', core)):
    with open(os.path.join(outdir, name + '.txt'), 'w') as f, open(os.path.join(outdir, name + '.kind'), 'w') as g:
        for n, b, c, kind in lst:
            f.write('%d %d %d\n' % (n, b, c))
            g.write(kind + '\n')
    print(name, len(lst))
