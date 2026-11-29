"""Enumerate all scalar bases, root subgroups and tested levels on the listed n."""

from collections import Counter
from itertools import product
from math import gcd, prod


def factor(n):
    factors = Counter()
    p = 2
    while p * p <= n:
        while n % p == 0:
            factors[p] += 1
            n //= p
        p += 1
    if n > 1:
        factors[n] = 1
    return factors


def choices(n, q, v):
    """Return every distinct test obtainable from a full anchor at q."""
    tests = set()
    for g in range(1, n):
        if pow(g, q**v, n) != 1 or gcd(pow(g, q**(v-1), n) - 1, n) != 1:
            continue
        for level in range(1, v + 1):
            order = q**level
            h = pow(g, q**(v-level), n)
            roots = frozenset(pow(h, j, n) for j in range(order))
            tests.add((order, roots))
    return list(tests)


def check(n):
    bases = range(1, n)
    primes = factor(n)
    omega, big_omega = len(primes), sum(primes.values())
    fermat = sum(pow(b, n - 1, n) == 1 for b in bases)
    assert fermat == prod(gcd(n - 1, p - 1) for p in primes)
    options = []
    for q, v in factor(n - 1).items():
        tests = choices(n, q, v)
        if q == 2:
            assert tests
        else:
            tests.append(None)  # An odd anchor may be omitted.
        options.append(tests)

    counts = {}
    plans = Counter()
    for chosen in product(*options):
        active = [test for test in chosen if test is not None]
        d = prod(order for order, roots in active)
        accepted = sum(all(pow(b, (n-1)//order, n) in roots
                           for order, roots in active) for b in bases)
        assert accepted * d**(omega-1) == fermat
        assert accepted * d**(big_omega-1) <= n - 1
        counts[d] = accepted
        plans[d] += 1
    detail = "  ".join(f"{d}/{counts[d]}/{plans[d]}" for d in sorted(plans))
    print(f"{n:4}  {omega}  {big_omega}  {fermat:4}  {detail}")


if __name__ == "__main__":
    print("   n  w  W   |L|  d/accepted/plans (denominator n-1)")
    for modulus in (27, 63, 85, 195, 247, 315, 325, 931, 949, 1387, 1885):
        check(modulus)

    # At level one for n=85, compare A4 to the ordinary strong test.
    assert pow(13, 2, 85) == 84
    endpoint = {b for b in range(1, 85) if pow(b, 42, 85) in (1, 84)}
    strong = {b for b in range(1, 85)
              if pow(b, 21, 85) in (1, 84) or pow(b, 42, 85) == 84}
    assert len(strong) == 6 and len(endpoint) == 8 and 16 in endpoint - strong
