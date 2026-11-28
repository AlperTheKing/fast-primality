"""Edge cases of the start-up rule 'random' (spec 3.2).

1. SQFT on the prime n = 41 with rule 'random': C = max(64, L^2) = 64 > n, so the draw
   c = 41 has symbol (41/41) = 0 and the specification returns 'composite' (cgcd).
   Exact probability per decision and a run of both implementations.
2. The fall-back to rule 'least' after 100 draws with symbol +1 (forced with a source
   whose first 100 answers give c = 4, a square): mine against the reference."""
import os
import sys
from collections import Counter
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import sqft3_ref as R  # noqa: E402

import mine  # noqa: E402


def exact_reject_probability(n):
    """P(rule 'random' meets c with (c/n) = 0 before c with (c/n) = -1), n prime,
    ignoring the cap of 100 draws (its effect is below 2^-100 here)."""
    L = n.bit_length()
    C = max(64, L * L)
    vals = range(3, C + 1)
    zero = sum(1 for c in vals if c % n == 0)
    nr = sum(1 for c in vals if mine.jacobi(c, n) == -1)
    return F(zero, zero + nr), C, zero, nr


def main():
    print("primes n = 1 mod 8 with 20 < n <= max(64, bitlen(n)^2):",
          [n for n in range(21, 4096) if n % 8 == 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))
           and n <= max(64, n.bit_length() ** 2)])
    p, C, zero, nr = exact_reject_probability(41)
    print(f"n = 41: C = {C}, draws with symbol 0: {zero}, with symbol -1: {nr}; "
          f"P(reject the prime 41) = {p} = {float(p):.5f} per SQFT decision with rule 'random'")
    for name, f in (('mine', mine.sqft), ('ref', R.sqft)):
        cnt = Counter()
        for seed in range(20000):
            v = f(41, 1, mine.SplitMix64(seed), 'random')
            cnt[(v[0], v[1])] += 1
        print(f"  {name}: 20000 decisions, outcomes {dict(cnt)}")
    # SQFT3 is not affected: C < n for every n > 200
    bad = [n for n in range(201, 1 << 16, 2) if max(64, n.bit_length() ** 2) >= n]
    print("odd n > 200 with C >= n:", bad[:5], "(none)" if not bad else "")

    # 2. fall-back after 100 draws with symbol +1
    class Forced:
        def __init__(self, seed):
            self.k = 0
            self.src = mine.SplitMix64(seed)
            self.log = []

        def randbelow(self, m):
            self.k += 1
            v = 1 if self.k <= 100 else self.src.randbelow(m)   # c = 3 + 1 = 4 (a square)
            self.log.append((m, v))
            return v

    agree = 0
    tests = 0
    for n in [65537, 1000033, 2 ** 61 + 2 ** 33 + 1, 3818929]:
        import sympy
        if not sympy.isprime(n) or n % 8 != 1:
            continue
        for seed in range(25):
            a, b = Forced(seed), Forced(seed)
            ta, tb = [], []
            va = mine.sqft3(n, 2, a, 'random', trace=ta)
            vb = R.sqft3(n, 2, b, 'random', trace=tb)
            ca = [x for x in ta if x[0] == 'mr2'][0][3]
            cb = [x for x in tb if x[0] == 'mr2'][0][1].get('c')
            tests += 1
            if a.log == b.log and ca == cb == mine.choose_c(n, 'least', None)[1] and \
                    ('prime' if va[0] == 'probably prime' else 'composite') == vb[0]:
                agree += 1
    print(f"fall-back to 'least' after 100 square draws: {agree}/{tests} decisions identical "
          f"(same c = least c, same draws, same verdict)")


if __name__ == '__main__':
    main()
