"""Independent primality proofs used to build the prime lists for the A4 review.

Nothing here calls A4.  Every prime that ends up in a list is established by one of
  - a sieve (n < 2 000 000)
  - trial division by the sieved primes (n < 4e12)
  - deterministic Miller-Rabin with the first 12 prime bases (n < 3.3e24)
  - Lucas-Lehmer (Mersenne numbers)
  - Proth's theorem
  - Pocklington's theorem with a fully factored F | N-1, F^2 > N, every prime of F certified
  - the Lucas N+1 theorem (Morrison) with a fully factored F | N+1, (F-1)^2 > N
"""
import sys
from math import gcd, isqrt

sys.set_int_max_str_digits(0)

SIEVE_LIMIT = 2_000_000


def sieve(limit):
    s = bytearray([1]) * (limit + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if s[i]:
            s[i * i :: i] = bytearray(len(s[i * i :: i]))
    return s


_FLAGS = sieve(SIEVE_LIMIT)
SMALL = [i for i in range(SIEVE_LIMIT + 1) if _FLAGS[i]]
FIRST12 = SMALL[:12]
MR_LIMIT = 3317044064679887385961981  # first 12 prime bases are a proof below this

# numbers proven prime by a certificate (above MR_LIMIT)
CERTIFIED = set()


def trial_prime(n):
    """proof by trial division, n < 4e12"""
    assert n < SIEVE_LIMIT * SIEVE_LIMIT
    if n < 2:
        return False
    if n <= SIEVE_LIMIT:
        return bool(_FLAGS[n])
    r = isqrt(n)
    for p in SMALL:
        if p > r:
            return True
        if n % p == 0:
            return False
    return True


def mr_det(n):
    """deterministic Miller-Rabin, a proof for n < 3.3e24"""
    assert n < MR_LIMIT
    if n < 2:
        return False
    for p in FIRST12:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in FIRST12:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_certified(q):
    if q <= SIEVE_LIMIT:
        return bool(_FLAGS[q])
    if q < MR_LIMIT:
        return mr_det(q)
    return q in CERTIFIED


def jacobi(a, n):
    assert n > 0 and n % 2 == 1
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


def _components(b, qs, N):
    """[b^(P/q) mod N for q in qs], P = prod qs"""
    if len(qs) == 1:
        return [b]
    mid = len(qs) // 2
    left, right = qs[:mid], qs[mid:]
    pl = 1
    for q in left:
        pl *= q
    pr = 1
    for q in right:
        pr *= q
    return _components(pow(b, pr, N), left, N) + _components(pow(b, pl, N), right, N)


BASES = SMALL[:60]


def pocklington(N, primes, register=True):
    """Pocklington: `primes` are distinct certified primes dividing N-1.  With
    F = prod q^v_q(N-1): if F^2 > N and for every q some a has a^(N-1) = 1 and
    gcd(a^((N-1)/q) - 1, N) = 1, then N is prime.  Returns True only on a proof."""
    if N < 3 or N % 2 == 0:
        return False
    primes = sorted(set(primes))
    F = 1
    M = N - 1
    for q in primes:
        if not is_certified(q):
            raise ValueError("uncertified prime in F: %d" % q)
        e = 0
        while M % q == 0:
            M //= q
            e += 1
        if e == 0:
            raise ValueError("q does not divide N-1")
        F *= q ** e
    if F * F <= N:
        return False
    todo = list(primes)
    # a base for q = 2 must be a quadratic non-residue: put the least such prime first
    # (N may have every small prime as a residue)
    first = next((p for p in SMALL[:20000] if jacobi(p, N) == -1), None)
    order = ([first] if first else []) + BASES
    for a in order:
        if not todo:
            break
        P = 1
        for q in todo:
            P *= q
        b = pow(a, (N - 1) // P, N)
        comps = _components(b, todo, N)
        if pow(comps[0], todo[0], N) != 1:
            return False  # a^(N-1) != 1: composite
        rest = []
        for q, c in zip(todo, comps):
            g = gcd(c - 1, N)
            if g == 1:
                continue
            if g != N:
                return False  # proper factor
            rest.append(q)
        todo = rest
    if todo:
        return False
    if register and N >= MR_LIMIT:
        CERTIFIED.add(N)
    return True


def _rmul(u, v, P, Q, N):
    """product in Z_N[x]/(x^2 - P x + Q)"""
    t = u[1] * v[1]
    return ((u[0] * v[0] - t * Q) % N, (u[0] * v[1] + u[1] * v[0] + t * P) % N)


def _rpow(u, k, P, Q, N):
    r = (1, 0)
    while k:
        if k & 1:
            r = _rmul(r, u, P, Q, N)
        u = _rmul(u, u, P, Q, N)
        k >>= 1
    return r


def _lucas_u(P, Q, k, N):
    """U_k of the Lucas sequence (P, Q) mod N: coefficient of x in x^k mod (x^2 - P x + Q)"""
    return _rpow((0, 1), k, P, Q, N)[1]


def _rcomponents(b, qs, P, Q, N):
    """[b^(prod(qs)/q) for q in qs] in the ring"""
    if len(qs) == 1:
        return [b]
    mid = len(qs) // 2
    left, right = qs[:mid], qs[mid:]
    pl = 1
    for q in left:
        pl *= q
    pr = 1
    for q in right:
        pr *= q
    return _rcomponents(_rpow(b, pr, P, Q, N), left, P, Q, N) + _rcomponents(_rpow(b, pl, P, Q, N), right, P, Q, N)


def lucas_np1(N, primes, register=True):
    """Morrison's N+1 theorem.  `primes`: distinct certified primes dividing N+1,
    F = prod q^v_q(N+1).  If (F-1)^2 > N and there are Lucas sequences with one fixed
    discriminant D, gcd(N, 2 Q D) = 1, N | U_(N+1) and gcd(U_((N+1)/q), N) = 1 for
    each q, then every prime factor p of N is = +-1 mod F, hence N is prime.
    (U_k is the x-coefficient of x^k in Z_N[x]/(x^2 - P x + Q); the values
    x^((N+1)/q) for all q come from one power x^((N+1)/prod q) and a product tree.)"""
    if N < 5 or N % 2 == 0:
        return False
    primes = sorted(set(primes))
    F = 1
    M = N + 1
    for q in primes:
        if not is_certified(q):
            raise ValueError("uncertified prime in F: %d" % q)
        e = 0
        while M % q == 0:
            M //= q
            e += 1
        if e == 0:
            raise ValueError("q does not divide N+1")
        F *= q ** e
    if (F - 1) * (F - 1) <= N:
        return False
    # discriminant with (D/N) = -1
    D = None
    for d in (5, -7, 9, -11, 13, -15, 17, -19, 21, -23, 25, -27, 29, -31, 33, -35, 37, -39, 41, -43, 45, -47, 53, -59, 61, -67, 73):
        j = jacobi(d, N)
        if j == -1:
            D = d
            break
        if j == 0 and gcd(abs(d), N) not in (1, N):
            return False
    if D is None:
        return False
    todo = list(primes)
    # P odd, Q = (P^2 - D)/4; successive (P, Q) -> (P + 2, P + Q + 1) keep D
    P = 1
    Q = (1 - D) // 4
    for _ in range(200):
        if not todo:
            break
        if gcd(N, 2 * Q * D) == 1:
            T = 1
            for q in todo:
                T *= q
            b = _rpow((0, 1), (N + 1) // T, P, Q, N)
            comps = _rcomponents(b, todo, P, Q, N)
            if _rpow(comps[0], todo[0], P, Q, N)[1] != 0:
                return False  # U_(N+1) != 0: for prime N with (D/N) = -1 it is always 0
            rest = []
            for q, c in zip(todo, comps):
                g = gcd(c[1], N)  # U_((N+1)/q)
                if g == 1:
                    continue
                if g != N:
                    return False
                rest.append(q)
            todo = rest
        P, Q = P + 2, P + Q + 1
    if todo:
        return False
    if register and N >= MR_LIMIT:
        CERTIFIED.add(N)
    return True


def proth(N):
    """Proth: N = k 2^m + 1, k < 2^m, and a^((N-1)/2) = -1 for some a  =>  N prime"""
    M = N - 1
    m = 0
    while M % 2 == 0:
        M //= 2
        m += 1
    if M >= (1 << m):
        return False
    for a in BASES:
        j = jacobi(a, N)
        if j == 0:
            return N == a
        if j == -1:
            ok = pow(a, (N - 1) // 2, N) == N - 1
            if ok and N >= MR_LIMIT:
                CERTIFIED.add(N)
            return ok
    return False


def lucas_lehmer(p):
    """2^p - 1 for an odd prime p"""
    M = (1 << p) - 1
    s = 4
    for _ in range(p - 2):
        s = (s * s - 2) % M
    if s == 0:
        CERTIFIED.add(M)
    return s == 0


def prove(n):
    """proof for n below the deterministic limits; None if out of range"""
    if n < SIEVE_LIMIT * SIEVE_LIMIT:
        return trial_prime(n)
    if n < MR_LIMIT:
        return mr_det(n)
    return None


if __name__ == "__main__":
    # self-check of the provers against each other on small numbers
    import random

    bad = 0
    for n in range(3, 20000, 2):
        t = trial_prime(n)
        if mr_det(n) != t:
            bad += 1
        fm = [p for p in SMALL[:40] if (n - 1) % p == 0]
        fp = [p for p in SMALL[:40] if (n + 1) % p == 0]
        a = pocklington(n, fm, register=False)
        b = lucas_np1(n, fp, register=False) if n >= 5 else False
        if (a and not t) or (b and not t):
            bad += 1
            print("FALSE PROOF", n, a, b)
    # completeness: both provers must succeed on primes whose n-1 / n+1 is smooth enough
    okm = okp = tot = 0
    for n in range(101, 20000, 2):
        if not trial_prime(n):
            continue
        tot += 1
        fm = [p for p in SMALL[:400] if (n - 1) % p == 0]
        fp = [p for p in SMALL[:400] if (n + 1) % p == 0]
        okm += pocklington(n, fm, register=False)
        okp += lucas_np1(n, fp, register=False)
    print("selfcheck bad=%d primes=%d pocklington_ok=%d lucas_ok=%d" % (bad, tot, okm, okp))
    print("LL 127:", lucas_lehmer(127), "LL 129(composite exponent irrelevant) 131:", lucas_lehmer(131))
    print("proth 3*2^189+1:", proth(3 * 2**189 + 1), " 3*2^190+1:", proth(3 * 2**190 + 1))
