#!/usr/bin/env python3
"""Two edge checks of the specification (task items 2 and 3).

  python3 atk_edge.py squares SEED ITER   the source's literal order (pair search first, then the QFT
                                          with S1, S2) on n = p^2: acceptance frequency
  python3 atk_edge.py gcdb NMAX           pairs with a proper gcd(b, n) and good symbols: does the
                                          section-5 ladder (which assumes b is a unit) still agree
                                          with the plain definition? (S1, S2 and P2 bypassed)
"""
import math
import os
import random
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A


def literal_source_order(n, rng, B=A.B_TRIAL):
    """RQFT as the source writes it: step 1 pair search (at most B draws; gcd exits; B failures ->
    probable prime), step 2 QFT(b, c) = S1, S2, S3, S4, S5."""
    for _ in range(B):
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        st = A.pair_stage(n, b, c)
        if st == 'gcd':
            return 'composite', 'gcd'
        if st is None:
            pre = A.prescreen(n, B)
            if pre:
                return 'composite', pre
            stage = A.steps_plain(n, b, c)[0]
            return ('probable_prime' if stage == 'pass' else 'composite'), stage
    return 'probable_prime', 'search failed B times'


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'squares':
        rng = random.Random(int(sys.argv[2]))
        iters = int(sys.argv[3])
        for p in (49999, 50021, 100003, 1000003, 2147483647):
            n = p * p
            acc = sum(1 for _ in range(iters) if literal_source_order(n, rng)[0] == 'probable_prime')
            spec = A.rqft(n, rng)[0]
            print('n = %d^2: literal source order accepted %d of %d (expected about exp(-3B/p) = %.4f);'
                  ' spec order: %s' % (p, acc, iters, math.exp(-3 * A.B_TRIAL / p), spec), flush=True)
    elif mode == 'gcdb':
        nmax = int(sys.argv[2])
        tot = agree = fast_acc_plain_rej = fast_rej_plain_acc = other = errors = 0
        for n in range(9, nmax + 1, 2):
            for b in range(1, n):
                g = math.gcd(b, n)
                if g == 1:
                    continue
                for c in range(1, n):
                    D = b * b + 4 * c
                    if math.gcd(D, n) != 1 or math.gcd(c, n) != 1:
                        continue
                    if A.jacobi(D, n) != -1 or A.jacobi(-c, n) != 1:
                        continue
                    tot += 1
                    pl = A.steps_plain(n, b, c)
                    try:
                        la = A.steps_ladder(n, b, c, full=False)
                    except (ValueError, AssertionError, ZeroDivisionError):
                        errors += 1
                        continue
                    if pl[:2] == la[:2]:
                        agree += 1
                    elif la[0] == 'pass' and pl[0] != 'pass':
                        fast_acc_plain_rej += 1
                        if fast_acc_plain_rej <= 5:
                            print('ladder accepts, definition rejects:', n, b, c, pl[0], la[:2])
                    elif la[0] != 'pass' and pl[0] == 'pass':
                        fast_rej_plain_acc += 1
                    else:
                        other += 1
        print('pairs with proper gcd(b, n) and good symbols, odd n <= %d: %d; ladder = definition %d; '
              'ladder accepts but definition rejects %d; ladder rejects but definition accepts %d; '
              'other stage differences %d; exceptions %d' % (nmax, tot, agree, fast_acc_plain_rej,
                                                              fast_rej_plain_acc, other, errors))
