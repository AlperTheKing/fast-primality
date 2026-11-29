#!/usr/bin/env python3
"""Part 1: the trace ladder of PROOF-v2.md, Section 4, against direct powers in R.

The ladder is implemented from the text of the note:

    z0 = t + X, d = t^2 - c, h = t^2 + c, u = conj(z0)/z0 = (h - 2tX)/d,
    V_i = u^i + u^-i, P = V_1 = 2h/d = p/q' in lowest terms with q' > 0,
    V_2i = V_i^2 - 2, V_2i+2 = V_i+1^2 - 2, V_2i+1 = (V_2i + V_2i+2)/P,
    (division by P = product by q', division by |p|, change of sign if p < 0)
    alpha = V_m/2, beta = (h V_m - d V_m+1)/(4ct)   (division by |4ct|, sign if 4ct < 0)

in two forms: "inv" (division by a word = product by its inverse modulo n) and "exact"
(division by a word b = (x + j n)/b with j = -x/n mod b, an exact integer division).
Both are compared with u^m computed by square and multiply in R, and with
conj(W)^2/Norm(W) for W = z0^m.

usage: part1_ladder.py [SEED] [CASES_PER_BLOCK]
"""
import random
import sys
import time
from math import gcd, isqrt

from common import jacobi, is_prime, rmul, rpow, rconj, rnorm

SMALL_C = [-1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
MORE_C = [6, 10, 15, 21, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 4093, 4091, 2053, 1021, 4, 9]


def words(c, t):
    """(d, h, p, q', 4ct) of the note; None when d = 0 or h = 0"""
    d, h = t * t - c, t * t + c
    if d == 0 or h == 0:
        return None
    g = gcd(abs(d), 2 * abs(h))
    p, q1 = (2 * h) // g, d // g
    if q1 < 0:
        p, q1 = -p, -q1
    assert q1 > 0 and gcd(abs(p), q1) == 1 and p * d == 2 * h * q1
    return d, h, p, q1, 4 * c * t


def wdiv(x, b, n, exact):
    """x / b modulo n for a positive word b that is a unit modulo n"""
    if b == 1:
        return x % n
    if not exact:
        return x * pow(b, -1, n) % n
    x %= n
    j = (-x * pow(n, -1, b)) % b
    y, rem = divmod(x + j * n, b)
    assert rem == 0 and 0 <= y < n
    return y


def ladder(n, c, t, m, exact=False):
    """the ladder of Section 4.  Returns ('degenerate',) | ('nonunit', [names]) |
    ('ok', alpha, beta, V_m, V_m+1)."""
    assert m >= 1
    w = words(c, t)
    if w is None:
        return ("degenerate",)
    d, h, p, q1, w4 = w
    bad = [name for name, x in (("q'", q1), ("p", abs(p)), ("4ct", abs(w4))) if gcd(x, n) != 1]
    if bad:
        return ("nonunit", bad)
    v_i = wdiv(p % n, q1, n, exact)               # V_1 = P = p/q'
    v_j = (v_i * v_i - 2) % n                     # V_2
    for bit in bin(m)[3:]:
        a = (v_i * v_i - 2) % n                   # V_2i
        b = (v_j * v_j - 2) % n                   # V_2i+2
        mid = wdiv((a + b) * q1, abs(p), n, exact)  # V_2i+1 = (V_2i + V_2i+2) q' / |p| ...
        if p < 0:
            mid = (-mid) % n                      # ... with a change of sign if p < 0
        if bit == "1":
            v_i, v_j = mid, b
        else:
            v_i, v_j = a, mid
    alpha = wdiv(v_i, 2, n, exact)
    beta = wdiv((h * v_i - d * v_j) % n, abs(w4), n, exact)
    if w4 < 0:
        beta = (-beta) % n
    return ("ok", alpha, beta, v_i, v_j)


def direct(n, c, t, m):
    """u^m in R with u = (h - 2tX)/d; None if d is not a unit"""
    d, h = t * t - c, t * t + c
    if gcd(d, n) != 1:
        return None
    di = pow(d, -1, n)
    u = (h * di % n, (-2 * t * di) % n)
    return rpow(u, m, c, n), u


def chain_in_R(n, c, t, m):
    """conj(W)^2 / Norm(W) for W = (t + X)^m, the chain of version 1; None if not a unit"""
    W = rpow((t % n, 1 % n), m, c, n)
    N = rnorm(W, c, n)
    if gcd(N, n) != 1:
        return None
    Wc = rconj(W, n)
    s = rmul(Wc, Wc, c, n)
    Ni = pow(N, -1, n)
    return (s[0] * Ni % n, s[1] * Ni % n)


def rand_prime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(x):
            return x


def rand_modulus(bits, kind, rng):
    if kind == "prime":
        return rand_prime(bits, rng)
    if kind == "odd":
        return rng.getrandbits(bits) | (1 << (bits - 1)) | 1
    if kind == "semiprime":
        b1 = rng.randrange(max(2, bits // 4), bits - max(2, bits // 4) + 1) if bits >= 8 else bits // 2
        while True:
            x = rand_prime(b1, rng) * rand_prime(bits - b1, rng)
            if x.bit_length() in (bits, bits - 1):
                return x
    if kind == "rough":  # no prime factor below min(2^13, 2^(bits/3)): prime or composite, units everywhere
        bound = min(1 << 13, 1 << (bits // 3))
        while True:
            x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
            if all(x % p for p in ROUGH if p < bound):
                return x
    if kind == "power":
        e = rng.choice((2, 3))
        pb = max(3, bits // e)
        x = rand_prime(pb, rng) ** e
        if rng.random() < 0.5 and bits - x.bit_length() >= 3:
            x *= rand_prime(bits - x.bit_length(), rng)
        return x
    raise ValueError(kind)


ROUGH = [p for p in range(3, 1 << 13, 2) if all(p % q for q in range(3, int(p ** 0.5) + 1, 2))]


def rand_exponent(n, rng):
    r = rng.random()
    nb = n.bit_length()
    if r < 0.05:
        return rng.choice((1, 2, 3, 4, 5, 6, 7, 8))
    if r < 0.10:
        return 1 << rng.randrange(1, nb + 8)
    if r < 0.15:
        return (1 << rng.randrange(1, nb + 8)) - 1
    if r < 0.30:
        # (n+1)/F for a random smooth-looking divisor: the shape the program uses
        m = n + 1
        for q in (2, 3, 5, 7, 11, 13):
            while m % q == 0:
                m //= q
        return max(1, m)
    return max(1, rng.getrandbits(rng.randrange(1, nb + 9)))


class Tally:
    def __init__(self):
        self.d = {}

    def add(self, key, k=1):
        self.d[key] = self.d.get(key, 0) + k

    def __getitem__(self, key):
        return self.d.get(key, 0)


def one_case(n, c, t, m, T, mism, label):
    """compare everything on one case; returns the classification"""
    T.add("cases")
    T.add("cases[%s]" % label)
    w = words(c, t)
    jc, jd = jacobi(c, n), (jacobi(t * t - c, n) if t * t != c else 0)
    hyp = jc == -1 and jd == -1          # the hypotheses the note states
    if hyp:
        T.add("note hypotheses hold ((c/n) = (d/n) = -1)")
    if w is None:
        T.add("degenerate d = 0 or h = 0")
        st = ladder(n, c, t, m)
        if st[0] != "degenerate":
            mism.append(("degenerate not detected", n, c, t, m))
        return "degenerate"
    d, h, p, q1, w4 = w
    units3 = gcd(q1, n) == 1 and gcd(abs(p), n) == 1 and gcd(abs(w4), n) == 1
    # claim A (derived): the three words are units  <=>  gcd(c t d h, n) = 1
    if units3 != (gcd(c * t * d * h, n) == 1):
        mism.append(("units3 <=> gcd(ctdh,n)=1 fails", n, c, t, m))
    # claim B (note): under the hypotheses q' is a unit, and p, 4ct are units exactly when gcd(ht, n) = 1
    if hyp:
        if gcd(q1, n) != 1:
            mism.append(("q' not a unit although (d/n) = -1", n, c, t, m))
        if (gcd(abs(p), n) == 1 and gcd(abs(w4), n) == 1) != (gcd(h * t, n) == 1):
            mism.append(("p,4ct units <=> gcd(ht,n)=1 fails", n, c, t, m))
    st = ladder(n, c, t, m, exact=False)
    st2 = ladder(n, c, t, m, exact=True)
    if st != st2:
        mism.append(("inverse form and exact-division form differ", n, c, t, m, st, st2))
    dr = direct(n, c, t, m)
    if st[0] == "nonunit":
        T.add("exit: a word is not a unit")
        T.add("exit by word: " + "+".join(st[1]))
        if hyp:
            T.add("exit under the note hypotheses")
        if is_prime_cached(n):
            T.add("exit for a prime n")
            T.d["largest prime n with a non-unit word"] = max(T["largest prime n with a non-unit word"], n)
            if n > 1 << 64:
                T.add("exit for a prime n > 2^64")
                mism.append(("non-unit word for a prime above 2^64", n, c, t, m))
        if units3:
            mism.append(("nonunit reported although all three are units", n, c, t, m))
        if dr is not None:
            T.add("exit although d is a unit (u^m exists, ladder cannot be run)")
        return "nonunit"
    assert st[0] == "ok"
    if not units3:
        mism.append(("ladder ran although a word is not a unit", n, c, t, m))
    if dr is None:
        mism.append(("ladder ran although d is not a unit", n, c, t, m))
        return "bad"
    (a0, b0), u = dr
    _, alpha, beta, vm, vm1 = st
    T.add("comparable")
    T.add("comparable[%s]" % label)
    if hyp:
        T.add("comparable under the note hypotheses")
    else:
        T.add("comparable outside the note hypotheses")
        if jc != -1:
            T.add("comparable with (c/n) != -1")
        if jd != -1:
            T.add("comparable with (d/n) != -1")
    T.add("comparable, n %s" % ("prime" if is_prime_cached(n) else "composite"))
    if d < 0:
        T.add("comparable with d < 0")
    if p < 0:
        T.add("comparable with p < 0")
    if c == -1:
        T.add("comparable with c = -1 (4ct < 0)")
    if q1 > 1:
        T.add("comparable with q' > 1")
    if (alpha, beta) != (a0, b0):
        mism.append(("ladder != u^m", n, c, t, m, (alpha, beta), (a0, b0)))
        T.add("MISMATCH ladder")
    # the two identities the recovery uses
    if vm != 2 * a0 % n:
        mism.append(("V_m != 2 alpha", n, c, t, m))
    u1 = rmul((a0, b0), u, c, n)
    if vm1 != 2 * u1[0] % n:
        mism.append(("V_m+1 != 2 * first coordinate of u^(m+1)", n, c, t, m))
    if (h * a0 - 2 * t * c * b0 - (t * t - c) * u1[0]) % n:
        mism.append(("coefficient identity (alpha h - 2tc beta)/d fails", n, c, t, m))
    # norm one
    if rnorm((alpha, beta), c, n) != 1 % n:
        mism.append(("ladder result not of norm one", n, c, t, m))
    ch = chain_in_R(n, c, t, m)
    if ch is None:
        T.add("chain in R not available (Norm(z0^m) not a unit)")
    else:
        T.add("chain in R compared")
        if ch != (a0, b0):
            mism.append(("conj(W)^2/N(W) != u^m", n, c, t, m))
    return "ok"


_pc = {}


def is_prime_cached(n):
    if n not in _pc:
        if len(_pc) > 200000:
            _pc.clear()
        _pc[n] = is_prime(n)
    return _pc[n]


def program_parameters(n):
    """c and t as the program chooses them (PROOF.md step 2); None if not found below 4096"""
    if n % 4 == 3:
        c = -1
    elif n % 8 == 5:
        c = 2
    else:
        c = next((a for a in range(2, 4096) if is_prime_cached(a) and jacobi(a, n) == -1), None)
        if c is None:
            return None
    for t in range(2 if c == -1 else 1, 4096):
        if jacobi(t * t - c, n) == -1:
            return c, t
    return None


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 20261129
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
    rng = random.Random(seed)
    T, mism = Tally(), []
    t0 = time.time()

    # block A: the task's range. n odd of 8..256 bits, five kinds of modulus, c from the list, t in 1..60
    kinds = ("prime", "odd", "semiprime", "rough", "power")
    for i in range(5 * per):
        kind = kinds[i % 5]
        bits = rng.randrange(8, 257)
        n = rand_modulus(bits, kind, rng)
        c = rng.choice(SMALL_C) if rng.random() < 0.8 else rng.choice(MORE_C)
        t = rng.randrange(1, 61)
        m = rand_exponent(n, rng)
        one_case(n, c, t, m, T, mism, "A:" + kind)
    print("block A done: %d cases, %.1f s" % (5 * per, time.time() - t0), flush=True)

    # block B: parameters chosen as the program does (so the note's hypotheses hold), prime and composite
    for i in range(per):
        kind = ("prime", "rough", "semiprime", "odd")[i % 4]
        bits = rng.randrange(8, 257)
        n = rand_modulus(bits, kind, rng)
        r = isqrt(n)
        if r * r == n:
            continue
        pr = program_parameters(n)
        if pr is None:
            T.add("B: no parameters below 4096")
            continue
        c, t = pr
        m = rand_exponent(n, rng)
        one_case(n, c, t, m, T, mism, "B:" + kind)
    print("block B done, %.1f s" % (time.time() - t0), flush=True)

    # block C: large words. c and t up to 4095, as the program allows
    for i in range(per // 2):
        kind = ("prime", "rough", "odd")[i % 3]
        bits = rng.randrange(8, 257)
        n = rand_modulus(bits, kind, rng)
        c = rng.choice([-1, 2] + [rng.randrange(3, 4096) for _ in range(6)])
        t = rng.randrange(1, 4096)
        m = rand_exponent(n, rng)
        one_case(n, c, t, m, T, mism, "C:" + kind)
    print("block C done, %.1f s" % (time.time() - t0), flush=True)

    # block D: tiny moduli, exhaustive in (c, t, m): the words are larger than n
    cnt = 0
    for n in range(3, 260, 2):
        for c in (-1, 2, 3, 5, 7, 11, 13):
            for t in range(1, 10):
                for m in (1, 2, 3, 4, 5, 6, 7, 11, 12, 13, 31, 32, 33, n - 1, n, n + 1, n * n - 1):
                    if m < 1:
                        continue
                    one_case(n, c, t, m, T, mism, "D:tiny")
                    cnt += 1
    print("block D done: %d cases, %.1f s" % (cnt, time.time() - t0), flush=True)

    # the words of the program's range: all nonzero and below 2^32
    primes = [a for a in range(3, 4096, 2) if is_prime(a)]
    wmax, zero = 0, []
    for c in [-1, 2] + primes:
        for t in range(1, 4096):
            w = words(c, t)
            if w is None:
                zero.append((c, t))
                continue
            wmax = max(wmax, w[3], abs(w[2]), abs(w[4]))
    print("words over c in {-1, 2, odd primes < 4096}, t in 1..4095: largest %d = 2^%.3f; d = 0 or h = 0 at %s"
          % (wmax, __import__("math").log2(wmax), zero))

    print()
    for key in sorted(T.d):
        print("%8d  %s" % (T.d[key], key))
    print("mismatches: %d" % len(mism))
    for x in mism[:30]:
        print("  MISMATCH", x)
    print("seed %d, %.1f s" % (seed, time.time() - t0))
    return 1 if mism else 0


if __name__ == "__main__":
    sys.exit(main())
