#!/usr/bin/env python3
"""Large cases (2800..4200 bits) for the comparison with the C program's block-reduction path.

  python3 atk_big.py SEED OUT P1 P2 P3 P4   writes OUT.txt (lines "N B C"), OUT.kind and OUT.mine (my results,
                                  ladder and triple compared; plain on every fourth case)
Kinds: random primes (qualifying pairs), products of 2 or 3 random primes (qualifying pairs), and
constructed n = p q with p - 1 = 2 l R (l small, R prime) and q = m (p - 1) - 1 (pass, fail4, fail5 pairs).
"""
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A
import atk_nt as T
from sympy import isprime, randprime

seed, out = int(sys.argv[1]), sys.argv[2]
rng = random.Random(seed)
cases = []


def qual(n):
    while True:
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        if A.pair_stage(n, b, c) is None:
            return b, c


# primes from GMP (rqft_fast genprimes, files given on the command line), sympy is too slow here
big_primes = [int(v) for v in open(sys.argv[3]).read().split()]      # 2800..4200 bits
half_primes = [int(v) for v in open(sys.argv[4]).read().split()]     # 1400..2100 bits
third_primes = [int(v) for v in open(sys.argv[5]).read().split()]    # 940..1400 bits
for n in big_primes:
    b, c = qual(n)
    cases.append((n, b, c, 'prime'))
for i in range(0, 8, 2):
    n = half_primes[i] * half_primes[i + 1]
    b, c = qual(n)
    cases.append((n, b, c, 'comp2'))
for i in range(0, 12, 3):
    n = third_primes[i] * third_primes[i + 1] * third_primes[i + 2]
    b, c = qual(n)
    cases.append((n, b, c, 'comp3'))

small = [q for q in A.primes_upto(2000) if q > 2]
R_primes = [int(v) for v in open(sys.argv[6]).read().split()]       # about 1440 bits
made = 0
used = set()
while made < 3:
    while True:                                   # p = 2 l R + 1: p - 1 has only 8 divisors
        l, R = rng.choice(small), rng.choice(R_primes)
        if (l, R) not in used and isprime(2 * l * R + 1):
            used.add((l, R))
            p = 2 * l * R + 1
            break
        used.add((l, R))
    for mm in range(2, 4000):
        q = mm * (p - 1) - 1
        if isprime(q):
            break
    else:
        continue
    got = []
    for want in ('pass', 'fail4', 'fail5'):
        cs = T.construct([p, q], want, rng)
        if cs:
            got.append((cs[0], cs[1], cs[2], 'built-' + want))
    if len(got) == 3:
        cases += got
        made += 1

with open(out + '.txt', 'w') as f, open(out + '.kind', 'w') as g, open(out + '.mine', 'w') as h:
    for i, (n, b, c, kind) in enumerate(cases):
        r1 = A.rqft_pair(n, b, c, 'ladder')
        r2 = A.rqft_pair(n, b, c, 'triple')
        assert r1 == r2, ('ladder/triple differ', kind)
        if i % 4 == 0 or kind.startswith('built'):
            assert A.rqft_pair(n, b, c, 'plain') == r1, ('plain differs', kind)
        f.write('%d %d %d\n' % (n, b, c))
        g.write('%s %d\n' % (kind, n.bit_length()))
        h.write(A.fmt(r1) + '\n')
        print(kind, n.bit_length(), r1[1], r1[2], flush=True)
