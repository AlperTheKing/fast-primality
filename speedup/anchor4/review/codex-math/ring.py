"""Enumerate every pair (a,b) mod n for Lemma 3. Run with plain Python 3."""
from fractions import Fraction
from math import gcd, prod


# Each anchor is (signed prime, a, b) for g=a+bX: minus for n-1,
# plus for n+1. Each plan lists the tested orders in the same order, 0 to omit.
# These are fixed witnesses for the lemma, independent of the screening chain.
CASES = [
    (27, -1, (3, 3, 3), [(-2, -1, 0), (2, 0, 1)], [(2, 0), (2, 4)]),
    (51, -1, (3, 17), [(-2, -1, 0), (2, 0, 1)], [(2, 0), (2, 2), (2, 4)]),
    (85, 2, (5, 17), [(-2, 13, 0)], [(2,), (4,)]),
    (99, -1, (3, 3, 11), [(-2, -1, 0), (2, 0, 1)], [(2, 4)]),
    (243, -1, (3, 3, 3, 3, 3), [(-2, -1, 0)], [(2,)]),
    (315, -1, (3, 3, 5, 7), [(-2, -1, 0), (2, 0, 1)], [(2, 4)]),
    (365, 2, (5, 73), [(-2, 27, 0), (3, 182, 63)], [(4, 3)]),
    (627, -1, (3, 11, 19), [(-2, -1, 0), (2, 0, 1)], [(2, 4)]),
    (671, -1, (11, 61), [(-2, -1, 0), (-5, 9, 0), (3, 335, 118)], [(2, 5, 3)]),
    (1387, -1, (19, 73), [(-2, -1, 0), (-3, 4, 0), (2, 0, 1)],
     [(2, 3, 4), (2, 9, 4)]),
    (1683, -1, (3, 3, 11, 17), [(-2, -1, 0), (2, 0, 1)], [(2, 4)]),
    (3869, 2, (53, 73), [(-2, 1560, 0), (3, 97, 821)], [(4, 3), (4, 9)]),
    (4381, 2, (13, 337), [(-2, 148, 0), (-3, 802, 0), (7, 577, 408)], [(4, 3, 7)]),
]


def power(z, exponent, n, c):
    """Binary powering in (Z/n)[X]/(X^2-c)."""
    a, b = z
    u, v = 1, 0
    while exponent:
        if exponent % 2:
            u, v = (u*a + c*v*b) % n, (u*b + v*a) % n
        a, b = (a*a + c*b*b) % n, 2*a*b % n
        exponent //= 2
    return u, v


def legendre(x, p):
    value = pow(x, (p-1)//2, p)
    return -1 if value == p-1 else value


def check(n, c, factors, anchors, plans):
    assert prod(factors) == n
    symbol = [prod(legendre(x, p) for p in factors) for x in range(n)]
    assert symbol[c % n] == -1
    # Cheap necessary Frobenius check at one prime; confirm each survivor mod n.
    p = max(factors)
    local_check = [[power((a, b), n, p, c) == (a, -b % p) for b in range(p)]
                   for a in range(p)]
    units = negative = terminal = kernel = 0
    candidates = []
    for a in range(n):
        row = local_check[a % p]
        for b in range(n):
            norm = (a*a - c*b*b) % n
            sign = symbol[norm]
            terminal += (a, b) != (0, 0) and sign != 1
            if sign == 0:
                continue
            units += 1
            negative += sign == -1
            if not row[b % p] or power((a, b), n, n, c) != (a, -b % n):
                continue
            kernel += 1
            if sign == -1:
                # bar(z)/z = bar(z)^2 / norm(z), computed by direct inversion.
                inv = pow(norm, -1, n)
                ratio = ((a*a + c*b*b)*inv % n, -2*a*b*inv % n)
                candidates.append((norm, ratio))
    assert 2*negative == units and terminal == n*n - 1 - units//2

    for orders in plans:
        assert len(orders) == len(anchors)
        tests = []
        odd_credit = two_credit = 1
        for (sq, a, b), order in zip(anchors, orders):
            if not order:
                continue
            q = abs(sq)
            side_order = n-1 if sq < 0 else n+1
            full = 1
            while side_order % (full*q) == 0:
                full *= q
            assert order > 1 and full % order == 0
            if sq < 0:
                assert b == 0
            else:
                assert (a*a - c*b*b) % n == 1
            g = (a % n, b % n)
            assert power(g, full, n, c) == (1, 0)
            assert gcd(power(g, full//q, n, c)[0] - 1, n) == 1
            h = power(g, full//order, n, c)
            labels = {power(h, j, n, c) for j in range(order) if q != 2 or j % 2}
            tests.append((sq, side_order//order, labels))
            if q != 2:
                odd_credit *= order
            elif sq > 0 or two_credit == 1:
                two_credit = order
        accepted = 0
        for norm, ratio in candidates:
            for sq, exponent, labels in tests:
                value = (pow(norm, exponent, n), 0) if sq < 0 else power(ratio, exponent, n, c)
                if value not in labels:
                    break
            else:
                accepted += 1

        D = odd_credit * two_credit
        bound1 = Fraction(kernel, units * D**(len(set(factors))-1))
        bound2 = Fraction(1, D**(len(factors)-1))
        probability = Fraction(accepted, terminal)
        assert probability <= bound1 and probability <= bound2
        print(n, orders, D, units, kernel, accepted, terminal, bound1, bound2, sep="\t")


if __name__ == "__main__":
    print("n\ttested orders\tD\tunits\tH\taccepted\tterminal\tbound1\tbound2")
    for case in CASES:
        check(*case)
