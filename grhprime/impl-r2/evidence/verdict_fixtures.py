"""Rebuild and check the regression inputs with Python integer arithmetic."""
from math import isqrt, prod
from pathlib import Path
import sys


def small_prime(n):
    return n == 2 or (n > 2 and n % 2 == 1 and all(n % t for t in range(3, isqrt(n) + 1, 2)))


def fixture_lines():
    rows = []
    def add(label, n, branch):
        rows.append(f'{label}\t{branch}\t{n}')

    for p in (3, 7, 997, 18446744073709551557):
        if p < 1000:
            assert small_prime(p)
        else:
            # (p−1)/4 is odd. The twelve-prime-base theorem covers this word.
            assert (p-1) % 8 == 4
            for b in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]:
                x = pow(b, (p-1)//4, p)
                assert x in (1, p-1) or x*x % p == p-1
        add('exact_prime', p, 'exact')
    for n in (1, 561, 1105, 1729, 2465, 2821, 6601, (1 << 64)-1, 1 << 64):
        assert n == 1 or any(n % p == 0 for p in [2, 3, 5, 7])
        add('exact_composite', n, 'exact')

    # Both signs of the second discriminant, and the triangular family.
    for label, m, c, r, branch in [('triangular', 2, -1, 1, 'triangular'),
                                   ('square16_minus', 4, -3, 1, 'discriminant16'),
                                   ('square16_plus', 4, 3, 7, 'discriminant16')]:
        p = next(x for x in range(2**32+r, 2**32+65536, 8)
                 if small_prime(x) and small_prime(m*x+c))
        n = p*(m*p+c)
        assert n>2**64 and n % 8 == 1
        discriminant = 8*n+1 if m == 2 else 16*n+9
        assert isqrt(discriminant)**2 == discriminant
        add(label, n, branch)

    p = 4294967311
    assert small_prime(p)
    for e, branch in [(2, 'square'), (3, 'S7'), (4, 'square')]:
        add('power', p**e, branch)

    # Three prime factors with matching 2-adic valuations and (p−1) | (N−1).
    # Their first-pass and later-pass densities attain the uniform r=3 values.
    for valuation, branch in [(2, 'Phi4'), (3, 'Phi8')]:
        stride = 2**(valuation+1)
        start = 2**22 + stride//2
        for k in range(start, start+2**20, stride):
            if k % 3 != 0 or k % 5 != 2:
                continue
            factors = [k+1, 3*k+1, 5*k+1]
            if all(small_prime(p) for p in factors):
                n = prod(factors)
                assert n > 2**64 and all((n-1) % (p-1) == 0 for p in factors)
                assert all(isqrt(d)**2 != d for d in [8*n+1, 16*n+9])
                add('three_primes', n, branch)
                break
        else:
            raise RuntimeError('failed to find three-prime input')

    # Modulo 1019 the unit group has only one factor of two, so the first
    # anchored equation cannot pass on either branch for any retained unit.
    for residue, branch in [(1, 'Phi8'), (5, 'Phi4')]:
        for k in range(2**55+1, 2**55+65536, 2):
            n = 1019*k
            if n % 8 == residue and all(n % p for p in range(3, 998, 2)):
                if all(isqrt(t)**2 != t for t in [n, 8*n+1, 16*n+9]):
                    add('first_fails', n, branch)
                    break
        else:
            raise RuntimeError('missing forced first-round failure')

    # Published 397-digit strong pseudoprime, J. Symbolic Computation 20 (1995),
    # pp. 151–161, https://doi.org/10.1006/jsco.1995.1042 . The factorization
    # certifies compositeness and the loop independently checks its base list.
    p = int('2' + ''.join('9674495668 6855105501 5417464290 5332730771 9917998530 '
                           '4335099507 5531276838 7531717701 9959423859 6428121188 '
                           '0336647542 1834556249 3168782883'.split()))
    factors = [p, 313*(p-1)+1, 353*(p-1)+1]
    n = prod(factors)
    assert len(str(n)) == 397 and n % 4 == 3
    for b in range(2, 307):
        if small_prime(b):
            assert pow(b, (n-1)//2, n) in (1, n-1)
    add('strong397', n, 'S7')
    for n in [318665857834031151167461, 3317044064679887385961981]:
        assert isqrt(8*n+1)**2 == 8*n+1
        add('strong_multibase', n, 'triangular')

    m = prod(p for p in range(3, 1005, 2) if small_prime(p))
    k = 653*m
    n = k * 2**1536 + 1
    assert k % 2 == 1 and k < 2**1536
    assert pow(1019, (n-1)//2, n) == n-1
    # Every prime divisor has p−1 divisible by 2^1536, so p > sqrt(n).
    add('certified_prime', n, 'Phi8')
    return '\n'.join(rows) + '\n'


if __name__ == '__main__':
    path = Path(__file__).with_name('verdict_fixtures.tsv')
    body = fixture_lines()
    if sys.argv[1:] == ['--write']:
        path.write_text(body)
    else:
        assert path.read_text() == body
        print(f'verified {len(body.splitlines())} fixture rows including the 397-digit factorization, '
              'all 62 prime-base congruences below 307, and the exponent-1536 prime certificate')
