#!/usr/bin/env python3
"""Self-consistency checks of a4_indep.py (no use of the C program)."""
import sys, random, math, time
from fractions import Fraction
import a4_indep as A

rnd = random.Random(20261128)

def check_jacobi():
    # against Euler's criterion for small primes, and multiplicativity for composites
    ps = A.primes_upto(400)[1:]
    for p in ps:
        for a in range(0, p):
            e = pow(a, (p - 1) // 2, p)
            e = -1 if e == p - 1 else e
            assert A.jacobi(a, p) == e, (a, p)
    for _ in range(3000):
        p, q = rnd.choice(ps), rnd.choice(ps)
        a = rnd.randrange(-10**6, 10**6)
        assert A.jacobi(a, p * q) == A.jacobi(a, p) * A.jacobi(a, q)
    print("jacobi ok")

def check_dlog():
    for _ in range(2000):
        q = rnd.choice([2, 3, 5, 7, 11, 13, 67, 71, 101, 257])
        kappa = rnd.randrange(1, 5 if q < 20 else 3)
        # find a prime p = 1 mod q^kappa
        m = q ** kappa
        p = m + 1
        while not A.miller_rabin(p, 12, rnd):
            p += m
        # element of exact order m
        while True:
            g = pow(rnd.randrange(2, p), (p - 1) // m, p)
            if pow(g, m // q, p) != 1:
                break
        mul = lambda x, y: x * y % p
        j = rnd.randrange(m)
        y = pow(g, j, p)
        assert A.dlog_prime_power(y, g, q, kappa, mul, 1) == j
        # a non-member (if the group is bigger)
        if (p - 1) // m > 1:
            z = rnd.randrange(2, p)
            inside = pow(z, m, p) == 1
            r = A.dlog_prime_power(z, g, q, kappa, mul, 1)
            assert (r is not None) == inside
            if r is not None:
                assert pow(g, r, p) == z
    print("dlog ok")

def check_primes(limit):
    cnt = 0
    for n in A.primes_upto(limit):
        if n <= 200:
            continue
        for mode in ("S", "J"):
            v, info = A.a4_naive(n, k=20, mode=mode, trial=False, rand=rnd)
            assert v == "probable-prime", (n, mode, v, info.get("chain"))
        cnt += 1
    print("primes in (200, %d]: %d accepted in both modes" % (limit, cnt))

def check_big_primes():
    for bits in (64, 128, 256, 521):
        for _ in range(4):
            while True:
                n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
                if A.miller_rabin(n, 20, rnd):
                    break
            for mode in ("S", "J"):
                v, info = A.a4_naive(n, k=128, mode=mode, rand=rnd)
                assert v == "probable-prime", (n, mode, v)
    print("big primes ok")

def check_exponent():
    # compare the integer evaluation with a high-precision rational bracket
    for _ in range(2000):
        D = rnd.randrange(1, 1 << rnd.randrange(1, 80))
        d = rnd.randrange(1, 1 << rnd.randrange(1, 80))
        R = rnd.randrange(1, 6); r = rnd.randrange(0, 6)
        bits = rnd.randrange(8, 4100)
        e, why = A.certified_exponent(D, R, d, r, bits)
        assert A.exponent_claim_holds(e, D, R, d, r, bits)
        assert not A.exponent_claim_holds(e + 1, D, R, d, r, bits)
        # float cross-check (loose)
        vals = []
        for Om, om, tau, al in A.DF_ROWS:
            dl = max(0, math.floor(al * (bits - 1)) - tau)
            vals.append(R * dl + R * (om - 1) * math.log2(D) + r * (Om - 1) * math.log2(d))
        vals.append(4 * R * math.log2(D) + 4 * r * math.log2(d))
        assert abs(min(vals) - e) < 1.0 + 1e-6 and e <= min(vals) + 1e-6, (e, min(vals))
    assert A.sqft3_rounds(128) == 8 and A.sqft3_exponent(8) == 142, (A.sqft3_rounds(128), A.sqft3_exponent(8))
    for k in range(1, 400):
        t = A.sqft3_rounds(k)
        L = math.log2(331776)
        assert t == math.ceil((k + 4) / L) and A.sqft3_exponent(t) == math.floor(t * L - 4)
        assert A.sqft3_exponent(t) >= k
    print("exponent ok")

if __name__ == "__main__":
    t0 = time.time()
    check_jacobi(); check_dlog(); check_exponent()
    check_primes(int(sys.argv[1]) if len(sys.argv) > 1 else 6000)
    check_big_primes()
    print("done in %.1fs" % (time.time() - t0))
