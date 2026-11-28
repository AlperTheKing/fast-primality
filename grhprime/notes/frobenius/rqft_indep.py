"""Second, independent evaluation of one pair of the RQFT (rqft_spec.md section 2.1 and 2.3), written
from the source (arXiv 1903.06823, section 2) in the second session, without reusing code from
rqft_ref.py: powers of x are read off powers of the companion matrix of f(X) = X^2 - bX - c, and the
strong condition is evaluated as in the source (j <= r-2).

    x^m = U_m x + c U_{m-1}   with   [[U_{m+1}, c U_m], [U_m, c U_{m-1}]] = [[b, c], [1, 0]]^m.

Usage: python3 -I rqft_indep.py rqft_vectors.jsonl          compare verdict, stage, j, w, y of every vector
       python3 -I rqft_indep.py --random COUNT SEED DIR     compare with rqft_ref (in DIR) on random inputs
       RQFT_FAST=... python3 -I rqft_indep.py --cases COUNT SEED DIR
                                                  compare with rqft_ref on the inputs of rqft_test.py agree
"""
import json
import sys
import random
from math import gcd, isqrt


def qr_symbol(a, n):
    # textbook algorithm, written independently
    assert n > 0 and n & 1
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def matmul(A, Bm, n):
    return [[(A[0][0] * Bm[0][0] + A[0][1] * Bm[1][0]) % n, (A[0][0] * Bm[0][1] + A[0][1] * Bm[1][1]) % n],
            [(A[1][0] * Bm[0][0] + A[1][1] * Bm[1][0]) % n, (A[1][0] * Bm[0][1] + A[1][1] * Bm[1][1]) % n]]


def matpow(A, e, n):
    Rm = [[1 % n, 0], [0, 1 % n]]
    while e:
        if e & 1:
            Rm = matmul(Rm, A, n)
        A = matmul(A, A, n)
        e >>= 1
    return Rm


def xpow(m, n, b, c):
    """x^m in (Z/n)[x]/(x^2 - b x - c) as (coefficient of x, constant)."""
    M = matpow([[b % n, c % n], [1, 0]], m, n)
    # M = [[U_{m+1}, c U_m], [U_m, c U_{m-1}]]  ->  x^m = U_m x + c U_{m-1}
    return (M[1][0], M[1][1])


SMALL = None


def small_primes(limit=50000):
    global SMALL
    if SMALL is None:
        sieve = bytearray([1]) * (limit + 1)
        sieve[0] = sieve[1] = 0
        for i in range(2, isqrt(limit) + 1):
            if sieve[i]:
                sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
        SMALL = [i for i in range(limit + 1) if sieve[i]]
    return SMALL


def one_pair(n, b, c, B=50000, prescreen=True):
    """Returns (verdict, stage, j, w, y) with the conventions of rqft_spec.md section 2.3."""
    if prescreen:
        lim = min(B, isqrt(n))
        for p in small_primes():
            if p > lim:
                break
            if n % p == 0:
                return ("composite", "trial", None, None, None)
        if isqrt(n) ** 2 == n:
            return ("composite", "square", None, None, None)
    D = b * b + 4 * c
    for v in (D, b, c):
        g = gcd(v, n)
        if 1 < g < n:
            return ("composite", "gcd", None, None, None)
    if not (qr_symbol(D, n) == -1 and qr_symbol(-c, n) == 1):
        return ("skip", "symbols", None, None, None)
    w = xpow((n + 1) // 2, n, b, c)
    y = xpow(n + 1, n, b, c)
    if w[0] != 0:
        return ("composite", "step3", None, w, y)
    if y != (0, (-c) % n):
        return ("composite", "step4", None, w, y)
    s, r = n * n - 1, 0
    while s % 2 == 0:
        s //= 2
        r += 1
    M = matpow([[b % n, c % n], [1, 0]], s, n)          # M = companion matrix ^ (2^j s), j = 0, 1, ...
    if (M[1][0], M[1][1]) == (0, 1):
        return ("probable_prime", "pass", -1, w, y)
    for j in range(0, r - 1):
        if (M[1][0], M[1][1]) == (0, n - 1):
            return ("probable_prime", "pass", j, w, y)
        M = matmul(M, M, n)
    return ("composite", "step5", None, w, y)


def check_vectors(path):
    bad = 0
    count = 0
    for line in open(path):
        rec = json.loads(line)
        n, b, c = int(rec["n"]), int(rec["b"]), int(rec["c"])
        got = one_pair(n, b, c)
        exp_w = None if rec["w"] is None else (int(rec["w"][0]), int(rec["w"][1]))
        exp_y = None if rec["y"] is None else (int(rec["y"][0]), int(rec["y"][1]))
        exp = (rec["verdict"], rec["stage"], rec["j"], exp_w, exp_y)
        if got != exp:
            bad += 1
            print("MISMATCH id", rec["id"], rec["kind"], got[:3], exp[:3])
        count += 1
    print("vectors checked:", count, "mismatches:", bad)
    return bad


if __name__ == "__main__":
    if sys.argv[1] == "--cases":                      # inputs from the test driver's generator
        sys.path.insert(0, sys.argv[4])
        import rqft_ref as R
        import rqft_test as T
        cases, kinds = T.make_cases(int(sys.argv[2]), int(sys.argv[3]))
        bad = 0
        stages = {}
        for n, b, c in cases:
            ref = R.rqft_pair(n, b, c)
            got = one_pair(n, b, c)
            refv = (ref["verdict"], ref["stage"], ref["j"], ref["w"], ref["y"])
            stages[got[1]] = stages.get(got[1], 0) + 1
            if got != refv:
                bad += 1
                print("MISMATCH", n, b, c, got[:3], refv[:3])
        print("generated cases:", len(cases), "kinds", dict(sorted(kinds.items())))
        print("stages", dict(sorted(stages.items())), "mismatches:", bad)
        sys.exit(1 if bad else 0)
    if sys.argv[1] == "--random":
        sys.path.insert(0, sys.argv[4])
        import rqft_ref as R
        rng = random.Random(int(sys.argv[3]))
        cnt = int(sys.argv[2])
        bad = 0
        for i in range(cnt):
            bits = rng.randrange(6, 90)
            n = rng.getrandbits(bits) | 1 | (1 << (bits - 1))
            if n < 3:
                continue
            b, c = rng.randrange(1, n), rng.randrange(1, n)
            ref = R.rqft_pair(n, b, c, prescreen=(i % 2 == 0))
            got = one_pair(n, b, c, prescreen=(i % 2 == 0))
            refv = (ref["verdict"], ref["stage"], ref["j"], ref["w"], ref["y"])
            if got != refv:
                bad += 1
                print("MISMATCH", n, b, c, got, refv)
        print("random cases:", cnt, "mismatches:", bad)
    else:
        sys.exit(1 if check_vectors(sys.argv[1]) else 0)
