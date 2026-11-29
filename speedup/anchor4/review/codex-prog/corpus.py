"""Reproducible, stratified decimal inputs. No primality library is used."""

from functools import cache
from math import gcd, isqrt, prod
from random import Random


SIZES = (
    # bits, Miller–Rabin probable primes, witnessed rough composites
    (64, 96, 12), (96, 112, 12), (128, 96, 12), (192, 80, 12),
    (256, 64, 12), (384, 56, 12), (512, 48, 12), (768, 24, 12),
    (1024, 12, 12), (1536, 8, 8), (2048, 4, 4),
)


def bound(bits):
    return min(2**20, max(2048, bits**2 // 48))


@cache
def small_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            count = (limit - p * p) // p + 1
            sieve[p * p :: p] = bytes(count)
    return tuple(i for i, flag in enumerate(sieve) if flag)


def mr_witness(n, bases):
    """Return a base proving compositeness, or zero after 24 passing rounds."""
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(24):
        a = bases.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return a
    return 0


def make_corpus():
    draws = Random(0xA4202601)
    bases = Random(0xA4202602)
    seen = set()
    small = prod(small_primes(2048))
    for bits, nprime, ncomposite in SIZES:
        large = prod(p for p in small_primes(bound(bits)) if p > 2048)
        for residue in (1, 3):
            left = {"mr": nprime // 2, "composite": ncomposite // 2}
            while any(left.values()):
                n = (1 << (bits - 1)) | draws.getrandbits(bits - 3) << 2 | residue
                if n in seen or gcd(n, small) != 1 or gcd(n, large) != 1:
                    continue
                witness = mr_witness(n, bases)
                kind = "composite" if witness else "mr"
                if left[kind]:
                    seen.add(n)
                    left[kind] -= 1
                    yield n, kind, witness


if __name__ == "__main__":
    for item in make_corpus():
        print(*item, sep="\t")
