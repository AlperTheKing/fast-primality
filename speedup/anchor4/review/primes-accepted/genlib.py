"""Search helpers for provable primes of prescribed shape (review of A4).

A candidate is first filtered with GMP's probable-prime routine (./pp, a filter only) and
then PROVED in Python with plib.pocklington / plib.lucas_np1 / plib.proth.  Every proof is
written to a certificate file that verify_certs.py re-checks in a fresh process.
"""
import json
import os
import subprocess
import sys
from math import gcd

import plib
from plib import SMALL, pocklington, lucas_np1, prove, is_certified, MR_LIMIT

HERE = os.path.dirname(os.path.abspath(__file__))
PP = os.path.join(HERE, "pp")
SIEVEP = [p for p in SMALL if p <= 50000]


def prod(xs):
    r = 1
    for x in xs:
        r *= x
    return r


def solve_lin(F, c, m):
    """F r = c (mod m)  ->  (r0, m') with r = r0 (mod m'), or None"""
    g = gcd(F, m)
    if c % g:
        return None
    m2 = m // g
    if m2 == 1:
        return (0, 1)
    return ((c // g) * pow(F // g, -1, m2) % m2, m2)


def crt(r1, m1, r2, m2):
    g = gcd(m1, m2)
    if (r2 - r1) % g:
        return None
    l = m1 // g * m2
    if m2 // g == 1:
        return (r1 % l, l)
    t = ((r2 - r1) // g * pow(m1 // g, -1, m2 // g)) % (m2 // g)
    return ((r1 + m1 * t) % l, l)


def window(A, B, j0, W, safe=False, rough=None, allowed=(), sieve=SIEVEP):
    """N = A j + B for j in [j0, j0 + W) without prime factor in `sieve`.
    safe: also 2N+1 without such a factor.
    rough = bound: also N-1 and N+1 without odd prime factor p <= bound, except the primes
    dividing A and the primes in `allowed`."""
    alive = bytearray(b"\x01") * W
    N0 = A * j0 + B
    allowed = set(allowed)
    plist = sieve
    if rough:
        plist = [p for p in SMALL if p <= max(rough, sieve[-1])]
    for p in plist:
        a = A % p
        b0 = N0 % p
        if a == 0:
            if b0 == 0:
                return []
            if safe and (2 * b0 + 1) % p == 0:
                return []
            continue
        inv = pow(a, -1, p)
        res = [(-b0) * inv % p]
        if safe and p > 2:
            # 2N + 1 = 2 a j + 2 b0 + 1
            res.append((-(2 * b0 + 1)) * pow(2 * a, -1, p) % p)
        if rough and 2 < p <= rough and p not in allowed:
            res.append((1 - b0) * inv % p)
            res.append((-1 - b0) * inv % p)
        for i0 in res:
            if i0 < W:
                alive[i0::p] = bytes(len(range(i0, W, p)))
    return [N0 + A * i for i in range(W) if alive[i]]


def run_pp(cands, safe=False):
    if not cands:
        return None
    args = [PP, "-1"] + (["-s"] if safe else [])
    out = subprocess.run(args, input="\n".join(map(str, cands)) + "\n", capture_output=True, text=True).stdout.split()
    return int(out[0]) if out else None


class Certs:
    """certificate log: one JSON object per proved prime, in dependency order"""

    def __init__(self, path):
        self.f = open(path, "w")
        self.seen = set()

    def add(self, n, kind, primes=(), tag=""):
        if n in self.seen:
            return
        self.seen.add(n)
        self.f.write(json.dumps({"n": str(n), "proof": kind, "F": [str(q) for q in primes], "tag": tag}) + "\n")
        self.f.flush()

    def close(self):
        self.f.close()


def find_prime(Ffac, bits, rng, certs, sign=1, cong=(), rough=None, allowed=(), safe=False, tag="", W=None, tries=400):
    """Prime N = F r + sign with exactly `bits` bits, F = prod q^e over Ffac (dict), proved by
    Pocklington (sign = +1) or the Lucas N+1 theorem (sign = -1) from the primes of Ffac.
    cong: congruences (m, a) imposed on N.  safe: 2N+1 is prime too (proved from N)."""
    F = prod(q ** e for q, e in Ffac.items())
    r0, M = 0, 1
    for m, a in cong:
        s = solve_lin(F, (a - sign) % m, m)
        if s is None:
            raise ValueError("incompatible congruence %s" % ((m, a),))
        c = crt(r0, M, s[0], s[1])
        if c is None:
            raise ValueError("incompatible congruences")
        r0, M = c
    A = F * M
    B = F * r0 + sign
    lo, hi = 1 << (bits - 1), (1 << bits) - 1
    jlo = max(0, -((B - lo) // A))  # ceil((lo - B) / A)
    jhi = (hi - B) // A
    if jhi < jlo:
        raise ValueError("no room: F M has %d bits, target %d" % (A.bit_length(), bits))
    if W is None:
        W = 8 * bits * (bits // 64 + 1 if safe else 1)
        if rough:
            W *= 12
    for _ in range(tries):
        span = jhi - jlo + 1
        w = min(W, span)
        j0 = jlo + (rng.randrange(span - w + 1) if span > w else 0)
        cands = window(A, B, j0, w, safe=safe, rough=rough, allowed=allowed)
        while cands:
            p = run_pp(cands, safe=safe)
            if p is None:
                break
            ok = pocklington(p, list(Ffac)) if sign == 1 else lucas_np1(p, list(Ffac))
            if ok and safe:
                ok = pocklington(2 * p + 1, [p])
            if ok:
                certs.add(p, "pocklington" if sign == 1 else "lucas", list(Ffac), tag)
                if safe:
                    certs.add(2 * p + 1, "pocklington", [p], tag + ":safe")
                return p
            # proof failed (F too small for the theorem, or pp let a composite through): next one
            cands = cands[cands.index(p) + 1 :]
        if span <= w:
            break
    return None


_QCACHE = {}


def cprime(bits, rng, certs, fresh=False):
    """a proved prime with exactly `bits` bits (random Maurer-style chain)"""
    if not fresh and bits in _QCACHE:
        return _QCACHE[bits]
    if bits <= 64:
        while True:
            n = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
            if prove(n):
                break
        certs.add(n, "small")
    else:
        Q = cprime(bits // 2 + 3, rng, certs)
        n = find_prime({2: 1, Q: 1}, bits, rng, certs, tag="chain")
        if n is None:
            raise RuntimeError("chain prime not found")
    _QCACHE[bits] = n
    return n
