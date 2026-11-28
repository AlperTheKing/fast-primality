#!/usr/bin/env python3
"""Operation counts of the two fast evaluations in atk_rqft.py (task item 4).

  python3 atk_ops.py SEED
For random primes of several sizes and both classes mod 4, one qualifying pair each:
counts S (squarings), M (products of two different residues or with a constant),
R (reductions), H (halvings), I (inverses) by phase, divided by the bit length of n.
The ladder's power of Q is counted with a binary method (width 1) and with sliding windows.
"""
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A
from sympy import randprime

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
rng = random.Random(seed)


def qual(n):
    while True:
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        if A.pair_stage(n, b, c) is None:
            return b, c


def fmt(v, L):
    S, M, R, H, I = v
    return 'S %.3f M %.3f R %.3f (H %d, I %d)' % (S / L, M / L, R / L, H, I)


print('per bit of n; S = squarings, M = other products, R = reductions')
for bits in (256, 512, 1024, 2048, 4096):
    for cls in (1, 3):
        while True:
            n = randprime(1 << (bits - 1), 1 << bits)
            if n % 4 == cls:
                break
        b, c = qual(n)
        L = n.bit_length()
        rows = []
        for width in (1, 4, 5, 6):
            o = A.Ops()
            st = A.steps_ladder(n, b, c, ops=o, width=width, full=False)
            assert st[0] == 'pass'
            ch, pw = o.total(['chain']), o.total(['power'])
            tot = o.total()
            rows.append((width, ch, pw, tot, o.total(['setup', 'final'])))
        o = A.Ops()
        st = A.steps_triple(n, b, c, ops=o)
        assert st[0] == 'pass'
        tri_chain, tri_tot = o.total(['chain']), o.total()
        base = n + 1 if cls == 3 else n - 1
        rp = A.v2(base)
        t = ((base >> rp) - 1) // 2
        k = (base >> rp) << (rp - 2)
        print('bits %d class %d  (bit length of k %d, of t %d, popcount(t) %d, r\' %d)' % (
            L, cls, k.bit_length(), t.bit_length(), bin(t).count('1'), rp))
        for width, ch, pw, tot, fixed in rows:
            if width == 1:
                print('   ladder chain        ', fmt(ch, L))
            print('   power of Q, width %d ' % width, fmt(pw, L), '  total S+M per bit %.3f' % ((tot[0] + tot[1]) / L),
                  ' R per bit %.3f' % (tot[2] / L), ' fixed (setup+final): S %d M %d R %d I %d' % (fixed[0], fixed[1], fixed[2], fixed[4]))
        print('   triples (4.8), binary chain', fmt(tri_chain, L), '  total S+M per bit %.3f' % ((tri_tot[0] + tri_tot[1]) / L),
              ' R per bit %.3f' % (tri_tot[2] / L))
