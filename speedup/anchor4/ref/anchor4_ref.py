#!/usr/bin/env python3
"""Reference implementation of the anchored test A4 (plain Python integers).

This file is the executable specification.  It is written for clarity, not
speed; the C implementation in ../a4.c must give the same decisions on the
same coins.

Model.  One-sided error: a prime is never rejected.  For every fixed odd
composite n the probability (over the internal coins) of answering
"probable prime" is at most 2^-k, where k is the certified exponent that the
function returns together with the verdict.

Structure of a run on an odd n that survived trial division and is not a
perfect square:

  1. fixed-base chain.  a = least prime with Jacobi symbol (a/n) = -1.
     F = product of q^v over the selected primes q with q^v || n-1,
     m = (n-1)/F, w = a^m.  For every selected q the component
     w_q = w^(F/q^v) must satisfy w_q^(q^v) = 1.  If w_q^(q^(v-1)) = 1 the
     prime q is dropped (for q = 2 this proves n composite, because the
     Euler criterion forces a^((n-1)/2) = -1 for a prime n).  Otherwise
     gcd(w_q^(q^(v-1)) - 1, n) must be 1; then w_q has exact order q^v
     modulo every prime divisor of n.  It is the anchor at q.

  2. one ring round.  R = (Z/n)[X]/(X^2 - c) with (c/n) = -1, z uniform in
     R minus 0.  Require z to be a unit, z^n = conj(z), and for every
     anchored q:  Norm(z)^((n-1)/q^k) in <w_q^(q^(v-k))>  (k = tested level).

  3. r-1 scalar rounds.  b uniform in [1, n-1].  Require b^(n-1) = 1 and
     b^((n-1)/q^k) in <w_q^(q^(v-k))> for every anchored q.

Optionally the same construction is applied on the n+1 side (torus
anchors), see `joint_anchor` below.
"""
from __future__ import annotations

import secrets
from dataclasses import dataclass, field
from fractions import Fraction
from math import gcd, isqrt, prod


# ----------------------------------------------------------------- basics

def jacobi(a: int, n: int) -> int:
    """Jacobi symbol (a/n) for odd n > 0."""
    assert n > 0 and n % 2 == 1
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def primes_upto(bound: int) -> list[int]:
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, bound + 1, i)))
    return [i for i in range(bound + 1) if sieve[i]]


def valuation(m: int, q: int) -> int:
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v


def is_square(n: int) -> bool:
    r = isqrt(n)
    return r * r == n


# ------------------------------------------------------------------- ring

class Ring:
    """R = (Z/n)[X]/(X^2 - c); elements are pairs (x, y) = x + yX."""

    def __init__(self, n: int, c: int):
        self.n, self.c = n, c % n

    def mul(self, a, b):
        n, c = self.n, self.c
        return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)

    def pow(self, a, e):
        r = (1, 0)
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def conj(self, a):
        return (a[0], (-a[1]) % self.n)

    def norm(self, a):
        return (a[0] * a[0] - self.c * a[1] * a[1]) % self.n


# ---------------------------------------------------------------- anchors

@dataclass
class Anchor:
    q: int          # prime
    v: int          # q^v || n-1 (scalar side) or n+1 (torus side)
    g: object       # element of exact local order q^v at every prime of n
    k: int = 0      # tested level, 1 <= k <= v (set by the planner)


@dataclass
class State:
    n: int
    a: int = 0                       # fixed scalar base
    c: int = 0                       # ring discriminant
    F: int = 1                       # product of all selected q^v, scalar side
    m: int = 0                       # (n-1)/F
    scalar: list = field(default_factory=list)   # retained scalar anchors
    Fp: int = 1                      # same on the n+1 side (joint mode only)
    torus: list = field(default_factory=list)    # retained torus anchors
    note: str = ""


class Composite(Exception):
    """Raised when a deterministic step proves that n is composite."""


def choose_base(n: int, limit: int = 2000) -> int:
    """Least prime a with (a/n) = -1.  n must be odd and not a square."""
    for a in primes_upto(limit):
        j = jacobi(a, n)
        if j == 0 and n != a:
            raise Composite(f"factor {a}")
        if j == -1:
            return a
    raise LookupError("no small Jacobi-negative prime")


def choose_disc(n: int, a: int) -> int:
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    return a  # n = 1 mod 8: a is an odd prime with (a/n) = -1


def smooth_side(m: int, primes: list[int]) -> list[tuple[int, int]]:
    """[(q, v)] with q^v || m for the listed primes q dividing m."""
    out = []
    for q in primes:
        if m % q == 0:
            out.append((q, valuation(m, q)))
    return out


def scalar_anchor(n: int, a: int, side: list[tuple[int, int]], euler: bool = True) -> State:
    """Step 1.  Raises Composite when the fixed base proves compositeness.

    euler=True is the algorithm (a is Jacobi-negative, so the 2-part must be
    full).  euler=False treats 2 like the odd primes; it exists only so that
    the exhaustive checker can quantify over arbitrary bases."""
    st = State(n=n, a=a)
    st.F = prod(q ** v for q, v in side)
    st.m = (n - 1) // st.F
    w = pow(a, st.m, n)
    for q, v in side:
        wq = pow(w, st.F // q ** v, n)
        x = pow(wq, q ** (v - 1), n)
        if pow(x, q, n) != 1:
            raise Composite("a^(n-1) != 1")
        if q == 2 and euler:
            if x != n - 1:
                raise Composite("Euler criterion fails for the Jacobi-negative base")
            st.scalar.append(Anchor(q, v, wq))
            continue
        if x == 1:
            continue                      # a is a q-th power residue: no anchor at q
        if gcd(x - 1, n) != 1:
            raise Composite("order of the base differs among the prime factors")
        st.scalar.append(Anchor(q, v, wq))
    return st


def in_cyclic(n: int, t: int, h: int, order: int) -> bool:
    """t in <h> where h has order `order` (baby-step giant-step)."""
    if order <= 64:
        x = 1
        for _ in range(order):
            if x == t:
                return True
            x = x * h % n
        return False
    step = isqrt(order - 1) + 1
    baby = {}
    x = 1
    for i in range(step):
        baby.setdefault(x, i)
        x = x * h % n
    giant = pow(h, -step, n)
    y = t
    for _ in range(step + 1):
        if y in baby:
            return True
        y = y * giant % n
    return False


def scalar_membership(st: State, Y: int) -> bool:
    """Y = b^m.  Fermat condition and anchored membership at every anchor."""
    n = st.n
    if pow(Y, st.F, n) != 1:
        return False
    for an in st.scalar:
        if an.k == 0:
            continue
        t = pow(Y, st.F // an.q ** an.k, n)            # = b^((n-1)/q^k)
        h = pow(an.g, an.q ** (an.v - an.k), n)         # order q^k
        if not in_cyclic(n, t, h, an.q ** an.k):
            return False
    return True


def scalar_round(st: State, b: int) -> bool:
    return scalar_membership(st, pow(b, st.m, st.n))


def ring_round(st: State, z) -> bool:
    """Step 2 with scalar anchors only.  z != 0.  May raise Composite."""
    n = st.n
    R = Ring(n, st.c)
    nz = R.norm(z)
    if gcd(nz, n) != 1:
        raise Composite("non-unit ring element")
    v = R.pow(z, st.m)
    if R.mul(R.pow(v, st.F), z) != R.conj(z):          # z^n = conj(z)
        return False
    return scalar_membership(st, R.norm(v))             # Norm(z)^m


# ------------------------------------------------- joint (two-sided) mode

def torus_element_ok(R: Ring, x) -> bool:
    return R.norm(x) == 1


def ring_in_cyclic(R: Ring, t, h, order: int) -> bool:
    x = (1, 0)
    for _ in range(order):
        if x == t:
            return True
        x = R.mul(x, h)
    return False


def joint_anchor(n: int, c: int, z0, minus: list[tuple[int, int]], plus: list[tuple[int, int]]) -> State:
    """Anchors on both sides from one fixed ring element z0 (deterministic).

    The prime 2 must be listed only on the side divisible by 4.  Requires
    z0^n = conj(z0); the anchors are the projections z0^((n^2-1)/q^v).
    """
    st = State(n=n, c=c)
    R = Ring(n, c)
    if gcd(R.norm(z0), n) != 1:
        raise Composite("fixed ring element is not a unit")
    st.F = prod(q ** v for q, v in minus)
    st.Fp = prod(q ** v for q, v in plus)
    assert gcd(st.F, st.Fp) == 1
    if R.pow(z0, n) != R.conj(z0):
        raise Composite("fixed ring element fails the Frobenius identity")
    st.m = (n - 1) // st.F
    a = R.norm(z0)                                   # scalar part: Norm(z0)^((n-1)/q^v)
    w = pow(a, st.m, n)
    for q, v in minus:
        wq = pow(w, st.F // q ** v, n)
        x = pow(wq, q ** (v - 1), n)
        if pow(x, q, n) != 1:
            raise Composite("norm of the fixed element fails Fermat")
        if q == 2 and x != n - 1:
            raise Composite("Euler criterion fails for the norm of the fixed element")
        if x == 1:
            continue
        if gcd(x - 1, n) != 1:
            raise Composite("scalar order differs among the prime factors")
        st.scalar.append(Anchor(q, v, wq))
    # torus part: u0 = conj(z0)/z0, projection u0^((n+1)/q^v)
    inv = pow(a, -1, n)
    zc = R.conj(z0)
    u0 = R.mul(R.mul(zc, zc), (inv, 0))
    mp = (n + 1) // st.Fp
    wt = R.pow(u0, mp)
    for q, v in plus:
        wq = R.pow(wt, st.Fp // q ** v)
        x = R.pow(wq, q ** (v - 1))
        if R.pow(x, q) != (1, 0):
            raise Composite("torus part of the fixed element has wrong order")
        if q == 2 and x != (n - 1, 0):
            raise Composite("torus part of the fixed element fails the Euler criterion")
        if x == (1, 0):
            continue
        if gcd(gcd((x[0] - 1) % n, x[1]), n) != 1:
            raise Composite("torus order differs among the prime factors")
        st.torus.append(Anchor(q, v, wq))
    return st


def joint_ring_round(st: State, z) -> bool:
    """Ring round with anchors on both sides (all from one fixed element of H)."""
    n = st.n
    R = Ring(n, st.c)
    nz = R.norm(z)
    if gcd(nz, n) != 1:
        raise Composite("non-unit ring element")
    if R.pow(z, n) != R.conj(z):
        return False
    Y = pow(nz, st.m, n)
    if not scalar_membership(st, Y):
        return False
    zc = R.conj(z)
    u = R.mul(R.mul(zc, zc), (pow(nz, -1, n), 0))
    wt = R.pow(u, (n + 1) // st.Fp)
    for an in st.torus:
        if an.k == 0:
            continue
        t = R.pow(wt, st.Fp // an.q ** an.k)
        h = R.pow(an.g, an.q ** (an.v - an.k))
        if not ring_in_cyclic(R, t, h, an.q ** an.k):
            return False
    return True


# ------------------------------------------- independent two-sided anchors

def torus_anchor(n: int, c: int, u0, side: list[tuple[int, int]], euler: bool = True) -> list:
    """Torus anchors from a fixed norm-one element u0 of R (deterministic).

    side lists (q, v) with q^v || n+1.  Returns the retained anchors; each g has
    exact order q^v in the norm-one group modulo every prime divisor of n.
    euler=True: the entry q = 2 must give exactly -1 (u0 is a non-square of the
    norm-one group when n is prime)."""
    R = Ring(n, c)
    if R.norm(u0) != 1:
        raise ValueError("u0 must have norm one")
    Fp = prod(q ** v for q, v in side)
    wt = R.pow(u0, (n + 1) // Fp)
    out = []
    for q, v in side:
        wq = R.pow(wt, Fp // q ** v)
        x = R.pow(wq, q ** (v - 1))
        if R.pow(x, q) != (1, 0):
            raise Composite("u0^(n+1) != 1")
        if q == 2 and euler:
            if x != (n - 1, 0):
                raise Composite("torus Euler criterion fails")
            out.append(Anchor(q, v, wq))
            continue
        if x == (1, 0):
            continue
        if gcd(gcd((x[0] - 1) % n, x[1]), n) != 1:
            raise Composite("torus order differs among the prime factors")
        out.append(Anchor(q, v, wq))
    return out


def fixed_torus_element(n: int, c: int):
    """u0 = conj(z0)/z0 for z0 = t + X with the least t >= 1 such that the Jacobi
    symbol of Norm(z0) = t^2 - c is -1 (then u0 is a non-square of the torus)."""
    R = Ring(n, c)
    for t in range(2 if c % n == n - 1 else 1, 2000):
        nz = (t * t - c) % n
        j = jacobi(nz, n)
        if j == 0 and gcd(nz, n) not in (1, n):
            raise Composite("factor from the fixed ring element")
        if j == -1:
            z0 = (t, 1)
            zc = R.conj(z0)
            return R.mul(R.mul(zc, zc), (pow(nz, -1, n), 0))
    raise LookupError("no fixed ring element")


def two_sided_ring_round(st: State, z) -> bool:
    """Ring round with scalar anchors st.scalar (any source) and torus anchors
    st.torus (any source).  Uses st.F / st.Fp = products of the full prime powers
    selected on each side."""
    n = st.n
    R = Ring(n, st.c)
    nz = R.norm(z)
    if gcd(nz, n) != 1:
        raise Composite("non-unit ring element")
    if R.pow(z, n) != R.conj(z):
        return False
    if st.scalar and not scalar_membership(st, pow(nz, st.m, n)):
        return False
    if st.torus:
        zc = R.conj(z)
        u = R.mul(R.mul(zc, zc), (pow(nz, -1, n), 0))
        wt = R.pow(u, (n + 1) // st.Fp)
        for an in st.torus:
            if an.k == 0:
                continue
            t = R.pow(wt, st.Fp // an.q ** an.k)
            h = R.pow(an.g, an.q ** (an.v - an.k))
            if not ring_in_cyclic(R, t, h, an.q ** an.k):
                return False
    return True


def ring_credit(n: int, st: State) -> int:
    """Order credited to a two-sided ring round: odd parts of both tested orders
    times half of the 2-part on the side divisible by four."""
    d = 1
    for an in st.scalar:
        if an.q != 2:
            d *= an.q ** an.k
        elif n % 4 == 1:
            d *= 2 ** an.k // 2 if an.k else 1
    for an in st.torus:
        if an.q != 2:
            d *= an.q ** an.k
        elif n % 4 == 3:
            d *= 2 ** an.k // 2 if an.k else 1
    return d


# ---------------------------------------------------------------- bounds

DF_H = {2: 3, 3: 5, 4: 15}      # Damgard-Frandsen Lemma 36: F <= 2 n^(-2/h)


def certified_exponent(bits: int, log2_d_ring: Fraction, log2_d_scalar: Fraction, scalar_rounds: int) -> Fraction:
    """Lower bound e such that Pr[accept composite] <= 2^-e.

    bits            bit length of n (n >= 2^(bits-1)), n odd, not a square
    log2_d_ring     log2 of the anchored order credited in the ring round
                    (scalar-only mode: d/2; joint mode: d_minus * d_plus)
    log2_d_scalar   log2 of the tested scalar order d used in scalar rounds
    scalar_rounds   number of independent scalar rounds after the ring round

    For Omega = 2, 3, 4 the ring round is bounded by 2 n^(-2/h) d_ring^(1-w)
    (w = number of distinct primes; the rows with repeated factors of the
    Damgard-Frandsen table decay faster), each scalar round by d^(1-Omega).
    For Omega >= 5 the ring round is bounded by d_ring^(1-Omega) <= d_ring^-4.
    """
    L = bits - 1
    best = None
    for Om in (2, 3, 4):
        e = Fraction(2 * L, DF_H[Om]) - 1 + (Om - 1) * log2_d_ring + scalar_rounds * (Om - 1) * log2_d_scalar
        best = e if best is None else min(best, e)
    e5 = 4 * log2_d_ring + scalar_rounds * 4 * log2_d_scalar
    return min(best, e5)


# ------------------------------------------------------ complete decision

def a4(n: int, k: int = 128, anchor_bound: int = 1 << 16, trial_bound: int = 1 << 16, rng=None):
    """Complete decision with scalar anchors only.  Returns (verdict, info)."""
    rng = rng or secrets.SystemRandom()
    if n < 2:
        return "composite", "n < 2"
    for p in primes_upto(min(trial_bound, isqrt(n) + 1)):
        if n % p == 0:
            return ("prime", "trial") if n == p else ("composite", f"factor {p}")
    if n < trial_bound * trial_bound:
        return "prime", "trial"
    if is_square(n):
        return "composite", "square"
    try:
        a = choose_base(n)
        side = smooth_side(n - 1, primes_upto(anchor_bound))
        st = scalar_anchor(n, a, side)
        st.c = choose_disc(n, a)
        from math import log2
        d = 1
        for an in st.scalar:
            an.k = an.v
            d *= an.q ** an.k
        bits = n.bit_length()
        ld = Fraction(log2(d)).limit_denominator(1 << 20) - Fraction(1, 1 << 20)
        r = 0
        while certified_exponent(bits, ld - 1, ld, r) < k:
            r += 1
            if r > 4 * k:
                return "unsupported", "anchor too small"
        while True:
            z = (rng.randrange(n), rng.randrange(n))
            if z != (0, 0):
                break
        if not ring_round(st, z):
            return "composite", "ring round"
        for _ in range(r):
            if not scalar_round(st, rng.randrange(1, n)):
                return "composite", "scalar round"
        return "probable-prime", {"d": d, "scalar_rounds": r, "exponent": float(certified_exponent(bits, ld - 1, ld, r))}
    except Composite as exc:
        return "composite", str(exc)


if __name__ == "__main__":
    import sys
    for arg in sys.argv[1:]:
        print(arg, *a4(int(arg)))
