#!/usr/bin/env python3
"""Enumerate Lemma 2 and 3 local groups for an A4 scalar-chain plan with no torus anchors.

Supply n, fixed scalar base a, discriminant c, tested scalar order dm, R, r.
All six values must describe the plan after deterministic screening.
Pass them as arguments or give one whitespace-delimited case per stdin line.
An accepting input to sample_negative is returned as (x,y) representing x+yX.
"""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import gcd, prod
import sys


def factors(number):
    result = {}
    divisor = 2
    while divisor * divisor <= number:
        while number % divisor == 0:
            number //= divisor
            result[divisor] = result.get(divisor, 0) + 1
        divisor += 1 if divisor == 2 else 2
    if number > 1:
        result[number] = 1
    return result


def multiply(z, w, c, modulus):
    x, y = z
    u, v = w
    return ((x*u + c*y*v) % modulus, (x*v + y*u) % modulus)


def power(z, exponent, c, modulus):
    value = (1, 0)
    while exponent:
        if exponent & 1:
            value = multiply(value, z, c, modulus)
        z = multiply(z, z, c, modulus)
        exponent >>= 1
    return value


def legendre(x, p):
    value = pow(x % p, (p-1)//2, p)
    return -1 if value == p-1 else value


def scalar_generator(p, order):
    """Generate the unique subgroup of this order in F_p^*."""
    test = [order//q for q in factors(order)]
    for x in range(1, p):
        candidate = pow(x, (p-1)//order, p)
        if all(pow(candidate, exponent, p) != 1 for exponent in test):
            return candidate
    raise ArithmeticError("no scalar generator")


def lift_exponent(p, e, order):
    # p^(e-1) kills the principal units of the unramified odd local ring.
    # The second factor preserves the original field residue of the torsion unit.
    kill = p**(e-1)
    return kill * pow(kill, -1, order) if order > 1 else 0


def kernel_generator(n, p, e, c, chi):
    """A generator for all H_i, lifted from the residue algebra (PROOF section 1)."""
    modulus = p**e
    if chi == 1:
        # In split coordinates elements of H are exactly (u,u^n), u^(n^2-1)=1.
        order = gcd(n*n - 1, p-1)
        u = scalar_generator(p, order)
        v = pow(u, n, p)
        root = next(s for s in range(1, p) if (s*s-c) % p == 0)
        z = ((u+v)*pow(2, -1, p) % p, (u-v)*pow(2*root, -1, p) % p)
    else:
        # In the field F_(p^2), conjugation is the p-th power.
        order = gcd(n-p, p*p-1)
        test = [order//q for q in factors(order)]
        for y, x in product(range(1, p+1), range(p)):
            if x == y % p == 0:
                continue
            z = power((x, y % p), (p*p-1)//order, c, p)
            if all(power(z, exponent, c, p) != (1, 0) for exponent in test):
                break
        else:
            raise ArithmeticError("no ring generator")
    z = power(z, lift_exponent(p, e, order), c, modulus)
    assert power(z, order, c, modulus) == (1, 0)
    assert power(z, n, c, modulus) == (z[0], -z[1] % modulus)
    return z, order


def projection_labels(base, n, modulus, tables):
    return tuple(table[pow(base, (n-1)//order, modulus)] for order, table in tables)


def local_counts(n, a, c, p, e, levels):
    modulus = p**e
    chi = legendre(c, p)
    assert chi != 0
    tables = []
    for q, order in levels:
        h = pow(a, (n-1)//order, modulus)
        assert pow(h, order, modulus) == 1 and pow(h, order//q, modulus) != 1
        table = {pow(h, i, modulus): i for i in range(order)}
        tables.append((order, table))

    # Enumerate L_i, retaining the tuple of discrete logarithms at the tested q.
    scalar_counts = Counter()
    scalar_order = gcd(n-1, p-1)
    gen = pow(scalar_generator(p, scalar_order), lift_exponent(p, e, scalar_order), modulus)
    b = 1
    for _ in range(scalar_order):
        labels = projection_labels(b, n, modulus, tables)
        scalar_counts[labels] += 1
        b = b*gen % modulus
    assert b == 1

    # Enumerate each member of H_i exactly once. Retain its Jacobi contribution
    # and the discrete logs. For q=2, only odd log indices may pass a ring round.
    ring_counts = Counter()
    witnesses = {}
    gen, ring_order = kernel_generator(n, p, e, c, chi)
    z = (1, 0)
    for _ in range(ring_order):
        norm = (z[0]*z[0] - c*z[1]*z[1]) % modulus
        labels = projection_labels(norm, n, modulus, tables)
        if labels[0] % 2:
            sign = legendre(norm, p)**e
            ring_counts[labels, sign] += 1
            witnesses.setdefault((labels, sign), z)
        z = multiply(z, gen, c, modulus)
    assert z == (1, 0)
    units = p**(2*(e-1)) * (p-1) * (p-chi)
    return modulus, units, scalar_counts, ring_counts, witnesses


def crt_pair(local, moduli, n):
    weights = [(n//m)*pow(n//m, -1, m) for m in moduli]
    return tuple(sum(z[i]*w for z, w in zip(local, weights)) % n for i in (0, 1))


def evaluate(n, a, c, dm, R=1, r=0):
    """Return counts and Fractions for a deterministic scalar plan reaching R ring, r scalar rounds."""
    fs = factors(n)
    assert n > 2 and n % 2 and any(e % 2 for e in fs.values())
    assert dm % 2 == 0 and (n-1) % dm == 0 and R >= 1 and r >= 0
    assert prod(legendre(c, p)**e for p, e in fs.items()) == -1
    levels = [(q, q**k) for q, k in factors(dm).items()]
    assert levels[0][0] == 2
    comps = [local_counts(n, a, c, p, e, levels) for p, e in fs.items()]
    moduli, units, scalar_counts, ring_counts, witnesses = zip(*comps)
    # CRT tuples pass a projection precisely when their log indices are equal.
    scalar_good = sum(prod(counts[key] for counts in scalar_counts) for key in scalar_counts[0])
    assert scalar_good * dm**(len(fs)-1) == prod(gcd(n-1, p-1) for p in fs)

    ring_good = 0
    witness = None
    for labels in sorted({key for key, sign in ring_counts[0]}):
        for signs in product((1, -1), repeat=len(fs)):
            if prod(signs) == -1:
                multiplicity = prod(counts[labels, sign] for counts, sign in zip(ring_counts, signs))
                ring_good += multiplicity
                if multiplicity and witness is None:
                    local = [examples[labels, sign] for examples, sign in zip(witnesses, signs)]
                    witness = crt_pair(local, moduli, n)
    if witness:
        x, y = witness
        assert power(witness, n, c, n) == (x, -y % n)
        norm = x*x - c*y*y
        assert prod(legendre(norm, p)**e for p, e in fs.items()) == -1
        for q, order in levels:
            h = pow(a, (n-1)//order, n)
            indices = range(1, order, 2) if q == 2 else range(order)
            assert pow(norm, (n-1)//order, n) in {pow(h, i, n) for i in indices}
    # Zero and all positive-Jacobi units are retried. Nonzero nonunits terminate
    # the sample with a rejection, so they must be included in the denominator.
    ring_den = n*n - 1 - prod(units)//2
    scalar_den = n-1
    ring_probability = Fraction(ring_good, ring_den)
    scalar_probability = Fraction(scalar_good, scalar_den)
    return dict(ring_good=ring_good, ring_den=ring_den, scalar_good=scalar_good,
                scalar_den=scalar_den, ring_probability=ring_probability,
                scalar_probability=scalar_probability, probability=ring_probability**R * scalar_probability**r,
                witness=witness)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", nargs="*", type=int, metavar="INT")
    args = parser.parse_args()
    rows = [args.case] if args.case else (list(map(int, s.split())) for s in sys.stdin if s.strip())
    for row in rows:
        if len(row) != 6:
            parser.error("expected n a c dm R r")
        print(json.dumps(dict(n=row[0], **evaluate(*row)), default=str))
