"""Exact Section 3 parameter oracle for odd nonsquare n > 1."""

from itertools import count
from math import isqrt


def jacobi(a, n):
    """Return (a/n) by removing powers of two and quadratic reciprocity."""
    if n < 1 or n % 2 == 0:
        raise ValueError("Jacobi denominator must be positive and odd")
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0


def primes():
    yield 2
    for q in count(3, 2):
        if all(q % p for p in range(3, isqrt(q) + 1, 2)):
            yield q


def expected_parameters(n, *, torus):
    """Return the least eligible a, prescribed c and least t if requested."""
    if n <= 1 or n % 2 == 0 or isqrt(n) ** 2 == n:
        raise ValueError("parameter search requires an odd nonsquare n > 1")
    a = next(q for q in primes() if jacobi(q, n) == -1)
    if n % 4 == 3:
        c = -1
    elif n % 8 == 5:
        c = 2
    else:
        c = a
    if not torus:
        return a, c, None
    # The symbol is periodic in t modulo n, so one period is sufficient.
    for t in range(1, n + 1):
        if jacobi(t * t - c, n) == -1:
            return a, c, t
    raise ValueError("no eligible t in a complete residue system")


def check_parameters(n, a, c, t, *, torus):
    """Compare a,c on any A4 row and t on every row with a fixed ring chain.

    A scalar-only row can report a speculative t. If present, check it too.
    The zero sentinel on a scalar-only row does not qualify as a t check.
    """
    expected = expected_parameters(n, torus=torus or t != 0)
    return [
        f"{field}={observed}, expected {wanted}"
        for field, observed, wanted in zip(("a", "c", "t"), (a, c, t), expected)
        if wanted is not None and observed != wanted
    ]
