#!/usr/bin/env python3
"""Reference implementation of the random quadratic test RQFT, following rqft_spec.md line by line.

Clarity first: Python integers, schoolbook ring arithmetic, no shortcuts.

Ring.  R = (Z/nZ)[x] / (x^2 - b*x - c).  An element u1*x + u0 is the pair (u1, u0).

Per-pair interface (deterministic; the caller supplies the pair):

    rqft_pair(n, b, c, bound=50000, prescreen=True) -> dict with keys
        verdict : "composite" | "probable_prime" | "skip"
        stage   : "trial" | "square" | "gcd" | "symbols" | "step3" | "step4" | "step5" | "pass"
        j       : on "pass": -1 if x^s = 1, else the j >= 0 with x^(2^j s) = -1; otherwise None
        w       : (w1, w0) = x^((n+1)/2) if the ring computation was reached, else None
        y       : (y1, y0) = x^(n+1)     if the ring computation was reached, else None

"skip" means: this pair does not qualify, draw the next one (spec section 2, step P3).
prescreen=False omits steps S1 and S2 (trial division, square test); used to exercise the ring steps on
small n, and for later iterations as the source allows.

Command line:
    rqft_ref.py N B C            one pair, prints one result line
    rqft_ref.py [--core] < file  one "N B C" per line; prints one result line per input line
Result line:  verdict stage j w1 w0 y1 y0   ("-" where a field is absent).  --core sets prescreen=False.
"""
import sys
from math import gcd, isqrt

BOUND = 50000          # the trial-division bound B of the source; the theorem is stated for this value


def symbol(a, n):
    """Quadratic residue symbol (a/n) for odd n > 0: -1, 0 or 1 (binary reciprocity algorithm)."""
    assert n > 0 and n % 2 == 1
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


_primes_cache = {}


def primes_upto(limit):
    """All primes <= limit (sieve)."""
    if limit not in _primes_cache:
        flags = bytearray([1]) * (limit + 1)
        flags[0:2] = b"\x00\x00"
        for i in range(2, isqrt(limit) + 1):
            if flags[i]:
                flags[i * i::i] = bytearray(len(range(i * i, limit + 1, i)))
        _primes_cache[limit] = [i for i in range(limit + 1) if flags[i]]
    return _primes_cache[limit]


def ring_mul(u, v, n, b, c):
    """(u1 x + u0)(v1 x + v0) in R, using x^2 = b x + c."""
    u1, u0 = u
    v1, v0 = v
    h = u1 * v1                                   # coefficient of x^2
    return ((u1 * v0 + u0 * v1 + b * h) % n, (u0 * v0 + c * h) % n)


def ring_pow(u, e, n, b, c):
    """u^e in R by left-to-right square and multiply; e >= 0."""
    result = (0, 1 % n)
    for bit in bin(e)[2:]:
        result = ring_mul(result, result, n, b, c)
        if bit == "1":
            result = ring_mul(result, u, n, b, c)
    return result


def ring_steps(n, b, c):
    """Steps S3, S4, S5 of the spec for odd n >= 3 and any integers b, c.  No precondition is checked.

    Returns (verdict, stage, j, w, y).  y = w^2 is returned even when S3 fails (it is then not used by
    the test; it is reported for differential testing only).
    """
    b %= n
    c %= n
    x = (1, 0)
    one = (0, 1)
    minus_one = (0, n - 1)

    # S3: w = x^((n+1)/2) must lie in Z/nZ, i.e. its x-coefficient must vanish.
    w = ring_pow(x, (n + 1) // 2, n, b, c)
    y = ring_mul(w, w, n, b, c)                   # x^(n+1)
    if w[0] != 0:
        return ("composite", "step3", None, w, y)

    # S4: x^(n+1) must equal -c.
    if y != (0, (-c) % n):
        return ("composite", "step4", None, w, y)

    # S5: n^2 - 1 = 2^r s, s odd; accept iff x^s = 1 or x^(2^j s) = -1 for some 0 <= j <= r-2.
    r, s = 0, n * n - 1
    while s % 2 == 0:
        s //= 2
        r += 1
    u = ring_pow(x, s, n, b, c)
    if u == one:
        return ("probable_prime", "pass", -1, w, y)
    for j in range(0, r - 1):                     # j = 0, 1, ..., r-2
        if u == minus_one:
            return ("probable_prime", "pass", j, w, y)
        u = ring_mul(u, u, n, b, c)
    return ("composite", "step5", None, w, y)


def prescreen_stage(n, bound=BOUND):
    """Steps S1 and S2.  Returns None if n survives, else the stage name."""
    # S1: trial division by the primes p <= min(bound, sqrt(n)).
    for p in primes_upto(min(bound, isqrt(n))):
        if n % p == 0:
            return "trial"
    # S2: perfect square.
    root = isqrt(n)
    if root * root == n:
        return "square"
    return None


def pair_stage(n, b, c):
    """Step P2/P3 for one pair with 1 <= b, c < n.  Returns "gcd", "symbols" or None (pair qualifies)."""
    disc = b * b + 4 * c
    for value in (disc, b, c):
        d = gcd(value, n)
        if 1 < d < n:
            return "gcd"                          # a proper divisor of n is exhibited
    if symbol(disc, n) == -1 and symbol(-c, n) == 1:
        return None
    return "symbols"


def rqft_pair(n, b, c, bound=BOUND, prescreen=True):
    """One pair of the RQFT, in the order of the spec: S1, S2, P2, P3, S3, S4, S5."""
    if n < 3 or n % 2 == 0:
        raise ValueError("n must be an odd integer >= 3")
    if not (1 <= b < n and 1 <= c < n):
        raise ValueError("the pair must satisfy 1 <= b, c < n")
    out = {"verdict": None, "stage": None, "j": None, "w": None, "y": None}
    if prescreen:
        stage = prescreen_stage(n, bound)
        if stage is not None:
            out.update(verdict="composite", stage=stage)
            return out
    stage = pair_stage(n, b, c)
    if stage == "gcd":
        out.update(verdict="composite", stage="gcd")
        return out
    if stage == "symbols":
        out.update(verdict="skip", stage="symbols")
        return out
    verdict, stage, j, w, y = ring_steps(n, b, c)
    out.update(verdict=verdict, stage=stage, j=j, w=w, y=y)
    return out


def rqft(n, pairs, bound=BOUND):
    """One iteration of the RQFT.  pairs: an iterable of (b, c) with 1 <= b, c < n (the caller's random
    source).  At most `bound` pairs are consumed.  Returns (verdict, stage, pairs_used, detail)."""
    stage = prescreen_stage(n, bound)
    if stage is not None:
        return ("composite", stage, 0, None)
    used = 0
    for b, c in pairs:
        if used == bound:
            break
        used += 1
        res = rqft_pair(n, b, c, bound, prescreen=False)
        if res["verdict"] != "skip":
            return (res["verdict"], res["stage"], used, res)
    # no qualifying pair among `bound` draws (or the supplied pairs ran out): the source declares
    # "probable prime" here; see the spec for the probability of this event.
    return ("probable_prime", "exhausted", used, None)


def format_result(res):
    def show(v):
        return "-" if v is None else str(v)
    w = res["w"] or (None, None)
    y = res["y"] or (None, None)
    return " ".join([res["verdict"], res["stage"], show(res["j"]), show(w[0]), show(w[1]),
                     show(y[0]), show(y[1])])


def main(argv):
    args = [a for a in argv[1:] if a != "--core"]
    prescreen = "--core" not in argv[1:]
    if len(args) == 3:
        n, b, c = (int(a) for a in args)
        print(format_result(rqft_pair(n, b, c, prescreen=prescreen)))
        return 0
    for line in sys.stdin:
        parts = line.split()
        if len(parts) != 3:
            continue
        n, b, c = (int(a) for a in parts)
        print(format_result(rqft_pair(n, b, c, prescreen=prescreen)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
