#!/usr/bin/env python3
"""
sqft3_B_check.py -- reference implementation with plain Python integers, and numerical checks, of the
simplified quadratic Frobenius tests SQFT and SQFT3 exactly as written down in sqft3_reading_B.md,
section 3.

Source of the algorithm text: German patent application DE 10 2004 044 453 A1 (filed 14 Sep 2004,
published 30 Mar 2006), which describes the same tests under the same names (MR2, SQFT_RND, SQFT,
SQFT3_RND, SQFT3) as IACR ePrint 2005/462. It was read from its rendered pages and formula images on
patents.google.com. The ePrint paper itself could NOT be rendered (note, section 1). Where the two
documents may differ, see the note, section 9.

Parts (select with --only, default: all):
  tiny     every z of the sample space, for small composites: ground truth for the closed formulas,
           and agreement of the fast and the literal computation of every power
  formula  the round functions on every element of the Frobenius subgroup of three-prime composites
           whose primes all have a 3-part, compared with the closed formulas
  primes   >= 20000 random primes of 20..200 bits in all 8 residue classes mod 24: every round must pass
  random   random products of two and of three primes >= 211 (no prime factor below 200): acceptance rates
  exact    worst-case shaped composites with no prime factor below 20 (SQFT) or 200 (SQFT3): the round
           functions on every element of the Frobenius subgroup; exact 1- and 2-round probabilities
  sample   worst-case shaped composites: random z drawn from the whole sample space
  scan     closed formulas over all products of two and of three primes in a range; maxima vs the bounds

Usage: python3 sqft3_B_check.py [--only tiny,formula,...] [--seed N] [--per-cell 60] [--trials 300000]
"""
import argparse
import random
import sys
import time
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt

# ------------------------------------------------------------------------------------------------
# Arithmetic
# ------------------------------------------------------------------------------------------------


def jacobi(a, n):
    """Jacobi symbol (a/n), n odd and positive."""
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


# R(n, c) = Z_n[x]/(x^2 - c). The pair (a, b) stands for a + b x.
ONE = (1, 0)
ZERO = (0, 0)


def r_mul(u, v, c, n):
    """Product, by the source's three-multiplication formula: for z = A_z x + B_z, w = A_w x + B_w,
    z w = (m1 + m2) x + (c A_z + B_z)(A_w + B_w) - c m1 - m2, with m1 = A_z B_w and m2 = B_z A_w."""
    bz, az = u
    bw, aw = v
    m1 = az * bw
    m2 = bz * aw
    return (((c * az + bz) * (aw + bw) - c * m1 - m2) % n, (m1 + m2) % n)


def r_sqr(u, c, n):
    """Square: the same formula with m1 = m2 (two multiplications in Z_n)."""
    b, a = u
    m = a * b
    return (((c * a + b) * (a + b) - (c + 1) * m) % n, (2 * m) % n)


def r_pow(u, e, c, n):
    r = ONE
    for bit in bin(e)[2:]:
        r = r_sqr(r, c, n)
        if bit == '1':
            r = r_mul(r, u, c, n)
    return r


def r_conj(u, n):
    return (u[0], (-u[1]) % n)


def r_neg(u, n):
    return ((-u[0]) % n, (-u[1]) % n)


def r_norm(u, c, n):
    return (u[0] * u[0] - c * u[1] * u[1]) % n


def r_inv(u, c, n):
    d = pow(r_norm(u, c, n), -1, n)
    return (u[0] * d % n, (-u[1]) * d % n)


def r_phi3(w, c, n):
    """Phi_3(w) = w^2 + w + 1."""
    w2 = r_sqr(w, c, n)
    return ((w2[0] + w[0] + 1) % n, (w2[1] + w[1]) % n)


def val(x, p):
    k = 0
    while x % p == 0:
        x //= p
        k += 1
    return k


# ------------------------------------------------------------------------------------------------
# The tests as written down in the note (section 3)
# ------------------------------------------------------------------------------------------------

PRIMES_BELOW_200 = [p for p in range(2, 200) if all(p % q for q in range(2, isqrt(p) + 1))]


def trial_division(n, bound):
    """True if n is divisible by a prime p < bound."""
    return any(n % p == 0 for p in PRIMES_BELOW_200 if p < bound)


def mr2(n, rng, c=None, c_max=1 << 16):
    """Start-up MR2. n odd. Returns None ('n is composite') or (c, eps) with (c/n) = -1, eps^4 = -1.
    For n = 1 (mod 8) the source takes 'a small random c with (c/n) = -1'; here c is drawn uniformly
    from [2, min(n, c_max)) unless the caller fixes it."""
    if n % 4 == 3:                                       # step [1]
        alpha = pow(2, (n - 3) // 4, n)
        if 2 * alpha * alpha % n not in (1, n - 1):
            return None
        return (-1, (alpha, alpha))                      # eps = alpha + alpha x
    if n % 8 == 5:                                       # step [2]
        alpha = pow(2, (n - 1) // 4, n)
        if alpha * alpha % n != n - 1:
            return None
        return (2, (0, (1 + alpha) * ((n + 1) // 2) % n))   # eps = (1/2 + alpha/2) x
    if isqrt(n) ** 2 == n:                               # step [3], n = 1 (mod 8)
        return None
    if c is None:
        hi = min(n, c_max)
        while True:
            c = rng.randrange(2, hi)
            j = jacobi(c, n)
            if j == -1:
                break
            if j == 0:                                   # 1 < gcd(c, n) and c < n: n is composite
                return None
    elif jacobi(c, n) != -1:
        raise ValueError("c must satisfy (c/n) = -1")
    alpha = pow(c, (n - 1) // 8, n)
    if pow(alpha, 4, n) != n - 1:
        return None
    return (c, (alpha, 0))                               # eps = alpha


def eighth_root_set(eps, c, n):
    """{eps, -eps, eps^3, -eps^3}."""
    e3 = r_mul(r_sqr(eps, c, n), eps, c, n)
    return frozenset((eps, r_neg(eps, n), e3, r_neg(e3, n)))


def sample_z(n, c, rng):
    """Step [1] of the rounds: uniform z = a + b x with Jacobi(N(z)/n) = -1, N(z) = a^2 - c b^2."""
    while True:
        a = rng.randrange(n)
        b = rng.randrange(n)
        if jacobi(a * a - c * b * b, n) == -1:
            return (a, b)


def frob_eighth(z, c, n):
    """(z^n == conj(z), z^((n^2-1)/8)) from the single long power u = z^floor(n/8). With r = n mod 8:
    z^n = u^8 z^r and, once z^n = conj(z), z^((n^2-1)/8) = conj(u) u^r z^((r^2-1)/8)."""
    r = n % 8
    u = r_pow(z, n // 8, c, n)
    u8 = r_sqr(r_sqr(r_sqr(u, c, n), c, n), c, n)
    frob = r_mul(u8, r_pow(z, r, c, n), c, n) == r_conj(z, n)
    v = r_mul(r_mul(r_conj(u, n), r_pow(u, r, c, n), c, n), r_pow(z, (r * r - 1) // 8, c, n), c, n)
    return frob, v


def split3(n):
    """(u, r) with n^2 - 1 = 3^u r and 3 not dividing r."""
    m = n * n - 1
    u = val(m, 3)
    return u, m // 3 ** u


def z_power_r(z, c, n, u3):
    """z^r, r = (n^2-1)/3^u3, from the power z^s (source, section 8). Requires z^n = conj(z), z a unit.
    n = 1 (mod 3): n - 1 = 3^u s, r = (n+1) s, z^r = N(z^s).
    n = 2 (mod 3): n + 1 = 3^u s, r = (n-1) s, z^r = conj(z^s) / z^s."""
    if n % 3 == 1:
        w = r_pow(z, (n - 1) // 3 ** u3, c, n)
        return (r_norm(w, c, n), 0)
    w = r_pow(z, (n + 1) // 3 ** u3, c, n)
    return r_mul(r_conj(w, n), r_inv(w, c, n), c, n)


def sqft_rnd(n, c, E, z, literal=False):
    """One round SQFT_RND for a given z (its step [1] is sample_z). Returns 'ok', 'frobenius' or 'eighth'."""
    if literal:
        if r_pow(z, n, c, n) != r_conj(z, n):                         # step [2]
            return 'frobenius'
        v = r_pow(z, (n * n - 1) // 8, c, n)
    else:
        frob, v = frob_eighth(z, c, n)
        if not frob:
            return 'frobenius'
    return 'ok' if v in E else 'eighth'                                # step [3]


def sqft3_rnd(n, c, E, eps3, z, literal=False):
    """One round SQFT3_RND for a given z. eps3 is 1 or a root of Phi_3. Needs gcd(n, 6) = 1.
    Returns (status, eps3_out), status in 'ok', 'frobenius', 'eighth', 'third'."""
    if literal:
        if r_pow(z, n, c, n) != r_conj(z, n):                         # step [2]
            return ('frobenius', None)
        v = r_pow(z, (n * n - 1) // 8, c, n)
    else:
        frob, v = frob_eighth(z, c, n)
        if not frob:
            return ('frobenius', None)
    if v not in E:                                                    # step [3]
        return ('eighth', None)
    u3, r3 = split3(n)                                                # step [4]
    y = r_pow(z, r3, c, n) if literal else z_power_r(z, c, n, u3)     # y = z^r
    if y == ONE:                                                      # steps [5], [6]: i = 0
        return ('ok', eps3)
    prev = y
    for _ in range(u3):                                               # step [5]: least i with z^(3^i r) = 1
        cur = r_mul(r_sqr(prev, c, n), prev, c, n)
        if cur == ONE:
            break
        prev = cur
    else:
        raise AssertionError("z^(n^2-1) != 1 although z^n = conj(z)")
    e3p = prev                                                        # step [7]: z^(3^(i-1) r)
    if eps3 == ONE:
        if r_phi3(e3p, c, n) != ZERO:                                 # step [8]
            return ('third', None)
    elif e3p != eps3 and e3p != r_sqr(eps3, c, n):                    # step [9]: eps3^-1 = eps3^2
        return ('third', None)
    return ('ok', e3p)                                                # step [10]


def sqft(n, t, rng, c=None, literal=False):
    """SQFT with t rounds. Returns (verdict, detail); verdict True means 'probably prime'."""
    if n <= 20:
        raise ValueError("SQFT needs n > 20")
    if trial_division(n, 20):                                         # step [1]
        return (False, 'trial')
    st = mr2(n, rng, c)                                               # steps [2], [3]
    if st is None:
        return (False, 'mr2')
    c, eps = st
    E = eighth_root_set(eps, c, n)
    for _ in range(t):                                                # step [4]
        res = sqft_rnd(n, c, E, sample_z(n, c, rng), literal)
        if res != 'ok':
            return (False, res)
    return (True, 'ok')                                               # step [5]


def sqft3(n, t, rng, c=None, literal=False, trace=None):
    """SQFT3 with t rounds. Returns (verdict, detail)."""
    if n <= 200 or n % 2 == 0:
        raise ValueError("SQFT3 needs odd n > 200")
    if trial_division(n, 200):                                        # step [1]
        return (False, 'trial')
    st = mr2(n, rng, c)                                               # steps [2], [3]
    if st is None:
        return (False, 'mr2')
    c, eps = st
    E = eighth_root_set(eps, c, n)
    eps3 = ONE
    for _ in range(t):                                                # step [4]
        res, out = sqft3_rnd(n, c, E, eps3, sample_z(n, c, rng), literal)
        if trace is not None:
            trace.append((res, out))
        if res != 'ok':
            return (False, res)
        eps3 = out
    return (True, 'ok')                                               # step [5]


def choice_of_c(n):
    """The c that MR2 uses (n = 1 mod 8: the least prime non-residue, a fixed admissible choice)."""
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    c = 3
    while jacobi(c, n) != -1:
        c += 2
        while any(c % q == 0 for q in range(3, isqrt(c) + 1, 2)):
            c += 2
    return c


# ------------------------------------------------------------------------------------------------
# Closed formulas (note, section 6)
# ------------------------------------------------------------------------------------------------

def predict(n, fac, inert):
    """Exact acceptance probabilities of one round, for any anchor eps with eps^n = conj(eps) (true
    whenever MR2 accepts) and uniform z in Omega = {z : Jacobi(N(z)/n) = -1}.
    fac: {p: e}; inert: {p: True if c is a non-residue mod p}. gcd(n, 6) = 1 for the SQFT3 entries.
    Returns None if no round ever accepts, else a dict:
      P8  one SQFT_RND round accepts
      A0  one SQFT3_RND round accepts with i = 0
      F1  a round with eps3 = 1 accepts with i >= 1
      G1  a round with eps3 a fixed root of Phi_3 (found in an earlier round) accepts with i >= 1
      w, b (the list v_3(g_l)), g (the list g_l)."""
    e2 = val(n * n - 1, 2)
    parity = 0
    loc = []
    for p, e in sorted(fac.items()):
        if inert[p]:
            units = (p * p - 1) * p ** (2 * (e - 1))
            g = gcd(n - p, p * p - 1)
            if e % 2 == 1 and val(p * p - 1, 2) == e2:
                parity ^= 1
        else:
            units = (p - 1) ** 2 * p ** (2 * (e - 1))
            g = gcd(n * n - 1, p - 1)
        if val(g, 2) != e2:
            return None
        loc.append((g, units))
    if not parity:
        return None
    w = len(loc)
    P8 = Fraction(8)
    for g, units in loc:
        P8 *= Fraction(g, 8 * units)
    b = [val(g, 3) for g, _ in loc]
    B, bmin = sum(b), min(b)
    S = sum(3 ** (w * (k - 1)) for k in range(1, bmin + 1))
    A0 = P8 / 3 ** B
    return {'P8': P8, 'A0': A0, 'F1': A0 * 2 ** w * S, 'G1': A0 * 2 * S, 'w': w, 'b': b,
            'g': [g for g, _ in loc]}


def sqft3_t(d, t):
    """Exact probability that t SQFT3_RND rounds (starting from eps3 = 1) all accept."""
    A0, F1, G1 = d['A0'], d['F1'], d['G1']
    return A0 ** t + sum(A0 ** (m - 1) * F1 * (A0 + G1) ** (t - m) for m in range(1, t + 1))


def sqft3_rate(d):
    """Per-round factor that governs many rounds: A0 + G1 once a root of Phi_3 is known."""
    return d['A0'] + d['G1'] if d['F1'] > 0 else d['A0']


def factor_small(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def predict_c(n, c, fac=None):
    fac = fac or factor_small(n)
    return predict(n, fac, {p: jacobi(c % p, p) == -1 for p in fac})


# ------------------------------------------------------------------------------------------------
# The Frobenius subgroup H = {z unit : z^n = conj(z)} for squarefree n with known prime factors
# ------------------------------------------------------------------------------------------------

def cyclic(h, mul):
    out = [h]
    x = mul(h, h)
    while x != h:
        out.append(x)
        x = mul(x, h)
    return out


def local_frobenius(p, c, n):
    """All units z of Z_p[x]/(x^2 - c) with z^n = conj(z); p an odd prime not dividing c."""
    cp = c % p
    if jacobi(cp, p) == -1:
        order = p * p - 1
        g = gcd(n - p, order)
        mul = lambda u, v: r_mul(u, v, cp, p)
        for a in range(p):
            for b in range(1, p):
                elems = cyclic(r_pow((a, b), order // g, cp, p), mul)
                if len(elems) == g:
                    return elems
    s = next(s for s in range(1, p) if (s * s - cp) % p == 0)
    g = gcd(n * n - 1, p - 1)
    inv2, inv2s = (p + 1) // 2, pow(2 * s, -1, p)
    for t in range(2, p):
        cyc = cyclic(pow(t, (p - 1) // g, p), lambda u, v: u * v % p)
        if len(cyc) == g:
            return [((a + pow(a, n, p)) * inv2 % p, (a - pow(a, n, p)) * inv2s % p) for a in cyc]
    return [(1, 0)]


def frobenius_subgroup(n, c, primes):
    """Yields every z in R(n, c)^* with z^n = conj(z); n is the product of the distinct primes given."""
    locs = [local_frobenius(p, c, n) for p in primes]
    coef = [(n // p) * pow(n // p, -1, p) % n for p in primes]
    for p, loc in zip(primes, locs):
        for z in loc[:50]:
            assert r_pow(z, n, c % p, p) == r_conj(z, p)

    def rec(i, a, b):
        if i == len(primes):
            yield (a % n, b % n)
            return
        k = coef[i]
        for (la, lb) in locs[i]:
            yield from rec(i + 1, a + la * k, b + lb * k)
    yield from rec(0, 0, 0)


def units_half(primes, c):
    """|Omega| = number of z with Jacobi(N(z)/n) = -1, for squarefree n."""
    u = 1
    for p in primes:
        u *= (p * p - 1) if jacobi(c % p, p) == -1 else (p - 1) ** 2
    return u // 2


class Fixed:
    """Stands in for the random generator when MR2 gets a fixed c (it then draws nothing)."""
    def randrange(self, *a):
        raise AssertionError


def anchor_for(n, c, frob_elements):
    """MR2's eps if MR2 accepts n with this c; otherwise a compatible anchor (some v = z^((n^2-1)/8)
    with v^4 = -1, z in the Frobenius subgroup), which is the worst case for the rounds."""
    st = mr2(n, Fixed(), c)
    if st is not None:
        return st[1], 'MR2 accepts'
    minus1 = (n - 1, 0)
    for z in frob_elements:
        if jacobi(r_norm(z, c, n), n) != -1:
            continue
        v = frob_eighth(z, c, n)[1]
        if r_pow(v, 4, c, n) == minus1:
            return v, 'MR2 rejects; compatible anchor used'
    return None, 'no anchor exists'


def count_rounds(n, c, E, zs):
    """Runs one SQFT round and one SQFT3 round (eps3 = 1) on every z given (all in H).
    Returns (accepted SQFT, histogram of eps3 outputs of accepted SQFT3 rounds)."""
    acc8 = 0
    hist = {}
    third = n % 3 != 0
    for z in zs:
        res = sqft_rnd(n, c, E, z)
        assert res != 'frobenius'
        acc8 += res == 'ok'
        if third:
            res3, out = sqft3_rnd(n, c, E, ONE, z)
            if res3 == 'ok':
                hist[out] = hist.get(out, 0) + 1
    return acc8, hist


def two_round(hist, omega, c, n):
    """Exact probability that two SQFT3 rounds accept, from the outputs of the first round."""
    total = sum(hist.values())
    n0 = hist.get(ONE, 0)
    s = n0 * total
    for x, k in hist.items():
        if x != ONE:
            s += k * (n0 + k + hist.get(r_sqr(x, c, n), 0))
    return Fraction(s, omega * omega)


# ------------------------------------------------------------------------------------------------
# Checks
# ------------------------------------------------------------------------------------------------

BOUND_SQFT = Fraction(1, 2 ** 12)               # per round (claimed: 2^(-12 t))
BOUND3 = lambda t: Fraction(16, 24 ** (4 * t))  # claimed: 2^4 24^(-4t)
RATE3 = Fraction(1, 24 ** 4)                    # the per-round factor the claim needs for all t


def fr(x):
    return "0" if x == 0 else "1/%.1f (%.3e)" % (float(1 / x), float(x))


TINY = (85, 119, 125, 325, 365, 679, 845, 1127, 1387, 1885)


def part_tiny(rng):
    """For each n: every z of Omega; the Frobenius condition computed literally (z^n) for all z and by the
    fast route for all z of a sample; for every compatible anchor class: one SQFT round, one and two SQFT3
    rounds, by the fast and by the literal computation, against predict()."""
    ok = True
    print("== tiny: every z of the sample space Omega; every compatible anchor class")
    for n in TINY:
        t0 = time.time()
        c = choice_of_c(n)
        fac = factor_small(n)
        omega_list, frob = [], []
        for a in range(n):
            for b in range(n):
                if jacobi(a * a - c * b * b, n) == -1:
                    omega_list.append((a, b))
        omega = len(omega_list)
        for z in omega_list:
            if r_pow(z, n, c, n) == r_conj(z, n):
                frob.append(z)
        fset = set(frob)
        probe = omega_list if omega <= 40000 else rng.sample(omega_list, 40000)
        for z in probe:                                       # fast Frobenius test agrees with z^n
            assert frob_eighth(z, c, n)[0] == (z in fset)
        anchors = {}
        for z in frob:
            v = r_pow(z, (n * n - 1) // 8, c, n)
            if r_pow(v, 4, c, n) == (n - 1, 0):
                anchors.setdefault(eighth_root_set(v, c, n), v)
        d = predict_c(n, c, fac)
        third = n % 3 != 0
        lines, good = [], True
        for E in anchors:
            acc8 = acc8l = 0
            hist, histl = {}, {}
            for z in frob:
                r1 = sqft_rnd(n, c, E, z)
                good &= r1 == sqft_rnd(n, c, E, z, literal=True)
                acc8 += r1 == 'ok'
                if third:
                    s1 = sqft3_rnd(n, c, E, ONE, z)
                    good &= s1 == sqft3_rnd(n, c, E, ONE, z, literal=True)
                    if s1[0] == 'ok':
                        hist[s1[1]] = hist.get(s1[1], 0) + 1
            P8 = Fraction(acc8, omega)
            good &= d is not None and P8 == d['P8']
            if third and d is not None:
                P1 = Fraction(sum(hist.values()), omega)
                P2 = two_round(hist, omega, c, n)
                good &= P1 == sqft3_t(d, 1) and P2 == sqft3_t(d, 2)
                lines.append("SQFT %s | SQFT3 1 round %s, 2 rounds %.3e" % (P8, P1, float(P2)))
            else:
                lines.append("SQFT %s" % P8)
        if not anchors:
            good &= d is None
        pr = "none (no round can accept)" if d is None else (
            "P8 %s; SQFT3 1 round %s, 2 rounds %.3e; w=%d b=%s" % (
                d['P8'], sqft3_t(d, 1) if third else '-', float(sqft3_t(d, 2)) if third else 0, d['w'], d['b']))
        print("n=%d %s c=%d |Omega|=%d |Frobenius set|=%d anchor classes=%d  [%.0f s]" % (
            n, fac, c, omega, len(frob), len(anchors), time.time() - t0))
        for ln in sorted(set(lines)):
            print("   enumerated:", ln)
        print("   formula:   ", pr, "|", "MATCH" if good else "MISMATCH")
        ok &= good
    return ok


FORMULA_TARGETS = [(7685, (5, 29, 53)), (14645, (5, 29, 101)), (45845, (5, 53, 173)), (29341, (13, 37, 61))]


def part_formula():
    """Squarefree three-prime n with a 3-part in every component: rounds run on every z of H."""
    ok = True
    print("== formula: round functions on every element of H, three-prime n, all components with a 3-part")
    for n, primes in FORMULA_TARGETS:
        t0 = time.time()
        c = choice_of_c(n)
        H = list(frobenius_subgroup(n, c, list(primes)))
        HO = [z for z in H if jacobi(r_norm(z, c, n), n) == -1]
        omega = units_half(list(primes), c)
        eps, how = anchor_for(n, c, HO)
        d = predict_c(n, c, {p: 1 for p in primes})
        if eps is None:
            print("n=%d: %s; formula %s" % (n, how, d))
            ok &= d is None
            continue
        acc8, hist = count_rounds(n, c, eighth_root_set(eps, c, n), HO)
        P8, P1, P2 = Fraction(acc8, omega), Fraction(sum(hist.values()), omega), two_round(hist, omega, c, n)
        good = d is not None and P8 == d['P8'] and P1 == sqft3_t(d, 1) and P2 == sqft3_t(d, 2)
        ok &= good
        print("n=%d=%s c=%d |H|=%d anchor: %s; b=%s" % (n, "*".join(map(str, primes)), c, len(H), how, d['b']))
        print("   enumerated: SQFT %s, SQFT3 1 round %s, 2 rounds %s" % (fr(P8), fr(P1), fr(P2)))
        print("   formula:    SQFT %s, SQFT3 1 round %s, 2 rounds %s | %s  [%.0f s]" % (
            fr(d['P8']), fr(sqft3_t(d, 1)), fr(sqft3_t(d, 2)), "MATCH" if good else "MISMATCH", time.time() - t0))
    return ok


def random_prime(bits, residue, rng, isprime):
    lo, hi = 1 << (bits - 1), (1 << bits) - 1
    while True:
        n = rng.randrange(lo, hi + 1)
        n += (residue - n) % 24
        if n <= hi and isprime(n):
            return n


def part_primes(per_cell, rng):
    from sympy import isprime
    print("== primes: %d per (bit length, residue mod 24) cell; bit lengths 20, 24, ..., 200" % per_cell)
    classes = (1, 5, 7, 11, 13, 17, 19, 23)
    count = bad = rounds8 = rounds24 = literal_checks = 0
    no_root = 0
    per_class = {r: 0 for r in classes}
    t0 = time.time()
    for bits in range(20, 201, 4):
        for res in classes:
            for k in range(per_cell):
                p = random_prime(bits, res, rng, isprime)
                count += 1
                per_class[res] += 1
                v8 = sqft(p, 2, rng)
                trace = []
                v24 = sqft3(p, 3, rng, trace=trace)
                rounds8 += 2
                rounds24 += len(trace)
                if not (v8 == (True, 'ok') and v24 == (True, 'ok') and len(trace) == 3):
                    bad += 1
                    print("REJECTED PRIME", p, v8, v24, trace)
                if trace and trace[-1][1] == ONE:
                    no_root += 1
                if k % 25 == 0:                       # fast and literal computations agree (same ring, same z)
                    c, eps = mr2(p, rng)
                    E = eighth_root_set(eps, c, p)
                    e3 = ONE
                    for _ in range(3):
                        z = sample_z(p, c, rng)
                        a1, a2 = sqft3_rnd(p, c, E, e3, z), sqft3_rnd(p, c, E, e3, z, literal=True)
                        b1, b2 = sqft_rnd(p, c, E, z), sqft_rnd(p, c, E, z, literal=True)
                        literal_checks += 1
                        if not (a1 == a2 and b1 == b2 == 'ok' and a1[0] == 'ok'):
                            bad += 1
                            print("FAST/LITERAL DISAGREE", p, a1, a2, b1, b2)
                            break
                        e3 = a1[1]
    print("primes tested: %d (per class mod 24: %s)" % (count, per_class))
    print("SQFT rounds: %d, SQFT3 rounds: %d, fast/literal comparisons: %d, failures: %d" % (
        rounds8, rounds24, literal_checks, bad))
    print("SQFT3: primes whose 3 rounds all had i = 0 (no cube root found): %d of %d (%.4f; for a prime "
          "P(i = 0) = 3^-v3(n^2-1) per round)" % (no_root, count, no_root / count))
    print("time %.0f s" % (time.time() - t0))
    return bad == 0


def part_random(trials, rng):
    """Random products of two and of three distinct primes >= 211; one complete SQFT and one complete
    SQFT3 run (t = 1) per trial, each with its own randomness."""
    from sympy import isprime, primerange
    print("== random composites without prime factors below 200: %d trials per family" % (trials // 2))
    dense = list(primerange(211, 1500))
    mixed = []
    for bits in (8, 10, 12, 16, 20, 24, 32, 40, 48, 64):
        seen = set()
        while len(seen) < {8: 8, 10: 60}.get(bits, 150):
            p = random_prime(bits, rng.choice((1, 5, 7, 11, 13, 17, 19, 23)), rng, isprime)
            if p >= 211:
                seen.add(p)
        mixed += sorted(seen)
    total_acc = 0
    for k in (2, 3):
        for name, pool in (("primes in [211,1500]", dense), ("primes of 8..64 bits", mixed)):
            t0 = time.time()
            stats = {'sqft': {}, 'sqft3': {}}
            for _ in range(trials // 2):
                ps = rng.sample(pool, k)
                n = 1
                for p in ps:
                    n *= p
                for name2, fun in (('sqft', sqft), ('sqft3', sqft3)):
                    verdict, detail = fun(n, 1, rng)
                    stats[name2][detail] = stats[name2].get(detail, 0) + 1
                    total_acc += verdict
            m = trials // 2
            line = []
            for name2 in ('sqft', 'sqft3'):
                s = stats[name2]
                passed_mr2 = m - s.get('mr2', 0) - s.get('trial', 0)
                line.append("%s: MR2 passed %d, Frobenius passed %d, accepted %d (rate %.2e)" % (
                    name2.upper(), passed_mr2, passed_mr2 - s.get('frobenius', 0), s.get('ok', 0),
                    s.get('ok', 0) / m))
            print("products of %d %s: %d trials | %s | %s  [%.0f s]" % (k, name, m, line[0], line[1], time.time() - t0))
    print("complete runs that accepted a composite: %d (an acceptance would not by itself contradict the bounds)"
          % total_acc)
    return True


SQFT_TARGETS = [(1189, (29, 41)), (3277, (29, 113)), (5983, (31, 193)), (2231, (23, 97))]
SQFT3_TARGETS = [(59291, (211, 281)), (70531, (251, 281)), (67721, (241, 281)), (104653, (229, 457)),
                 (103739, (227, 457)), (216457, (233, 929)), (491209, (409, 1201))]


def part_exact():
    print("== exact: round functions run on every element of the Frobenius subgroup H")
    ok = True
    for label, targets in (("SQFT, no prime factor below 20", SQFT_TARGETS),
                           ("SQFT3, no prime factor below 200", SQFT3_TARGETS)):
        print("-- " + label)
        for n, primes in targets:
            t0 = time.time()
            c = choice_of_c(n)
            H = list(frobenius_subgroup(n, c, list(primes)))
            HO = [z for z in H if jacobi(r_norm(z, c, n), n) == -1]
            omega = units_half(list(primes), c)
            eps, how = anchor_for(n, c, HO)
            d = predict_c(n, c, {p: 1 for p in primes})
            if eps is None or d is None:
                print("n=%d: %s; formula %s" % (n, how, d))
                ok &= (eps is None) == (d is None)
                continue
            acc8, hist = count_rounds(n, c, eighth_root_set(eps, c, n), HO)
            P8, P1, P2 = Fraction(acc8, omega), Fraction(sum(hist.values()), omega), two_round(hist, omega, c, n)
            good = P8 == d['P8'] and P1 == sqft3_t(d, 1) and P2 == sqft3_t(d, 2)
            ok &= good
            print("n=%d=%s n mod 24=%d c=%d |H|=%d |Omega|=%d anchor: %s; g=%s b=%s" % (
                n, "*".join(map(str, primes)), n % 24, c, len(H), omega, how, d['g'], d['b']))
            print("   SQFT round %s (formula %s; ratio to 2^-12: %.3f)" % (fr(P8), fr(d['P8']), float(P8 / BOUND_SQFT)))
            print("   SQFT3: 1 round %s, 2 rounds %s (formulas %s, %s); ratios to 16*24^-4: %.4f, to 16*24^-8: %.2e;"
                  " per-round factor %s (ratio to 24^-4: %.3f) | %s  [%.0f s]" % (
                      fr(P1), fr(P2), fr(sqft3_t(d, 1)), fr(sqft3_t(d, 2)), float(P1 / BOUND3(1)),
                      float(P2 / BOUND3(2)), fr(sqft3_rate(d)), float(sqft3_rate(d) / RATE3),
                      "MATCH" if good else "MISMATCH", time.time() - t0))
    return ok


def part_sample(rng, scale):
    print("== sample: z drawn uniformly from Omega (one round each, eps3 = 1)")
    jobs = [("SQFT", 1189, (29, 41), int(1000000 * scale)), ("SQFT", 3277, (29, 113), int(2000000 * scale)),
            ("SQFT3", 59291, (211, 281), int(2000000 * scale)), ("SQFT3", 104653, (229, 457), int(2000000 * scale))]
    for kind, n, primes, samples in jobs:
        c = choice_of_c(n)
        H = [z for z in frobenius_subgroup(n, c, list(primes)) if jacobi(r_norm(z, c, n), n) == -1]
        eps, how = anchor_for(n, c, H)
        E = eighth_root_set(eps, c, n)
        d = predict_c(n, c, {p: 1 for p in primes})
        pred = d['P8'] if kind == "SQFT" else sqft3_t(d, 1)
        om = units_half(list(primes), c)
        t0 = time.time()
        acc = frob = 0
        for _ in range(samples):
            z = sample_z(n, c, rng)
            res = sqft_rnd(n, c, E, z) if kind == "SQFT" else sqft3_rnd(n, c, E, ONE, z)[0]
            acc += res == 'ok'
            frob += res != 'frobenius'
        print("%s n=%d=%s anchor: %s; %d samples: Frobenius condition held %d (expected %.1f), accepted %d "
              "(expected %.2f); observed rate %.3e, exact %.3e  [%.0f s]" % (
                  kind, n, "*".join(map(str, primes)), how, samples, frob, samples * len(H) / om, acc,
                  samples * float(pred), acc / samples, float(pred), time.time() - t0))
    return True


def part_scan(kind, lo, hi2, hi3):
    """Closed formulas over all products of 2 primes in [lo, hi2] and of 3 primes in [lo, hi3], every
    inert/split pattern with an odd number of inert primes (any c the start-up might use)."""
    from sympy import primerange
    best = {}

    def keep(key, value, n, combo, inert):
        if value > best.get(key, (Fraction(-1),))[0]:
            best[key] = (value, n, combo, inert)
    viol = []
    for k, hi in ((2, hi2), (3, hi3)):
        ps = list(primerange(lo, hi + 1))
        for combo in combinations(ps, k):
            n = 1
            for p in combo:
                n *= p
            for pat in range(1, 1 << k):
                if bin(pat).count('1') % 2 == 0:
                    continue
                inert = {p: bool(pat >> i & 1) for i, p in enumerate(combo)}
                d = predict(n, {p: 1 for p in combo}, inert)
                if d is None:
                    continue
                if kind == 'SQFT':
                    keep((k, 'SQFT round'), d['P8'], n, combo, inert)
                    if d['P8'] > BOUND_SQFT:
                        viol.append((n, combo, inert, d['P8']))
                else:
                    # P_t = 2^(w-1) rate^t - (2^(w-1) - 1) A0^t <= 2^(w-1) rate^t (note, section 6), so for
                    # w <= 5 the claim 16 * 24^(-4t) holds for every t iff rate <= 24^-4 and P_1 <= 16 * 24^-4.
                    p1, rate = sqft3_t(d, 1), sqft3_rate(d)
                    keep((k, 'SQFT3 one round'), p1, n, combo, inert)
                    keep((k, 'SQFT3 per-round factor'), rate, n, combo, inert)
                    keep((k, 'SQFT3 two rounds'), sqft3_t(d, 2), n, combo, inert)
                    if p1 > BOUND3(1) or rate > RATE3:
                        viol.append((n, combo, inert, p1, rate))
    print("== scan %s: primes from %d; two primes up to %d, three primes up to %d" % (kind, lo, hi2, hi3))
    for (k, name), (v, n, combo, inert) in sorted(best.items()):
        print("  %d primes, %-24s max %s at n=%d=%s" % (k, name, fr(v), n, " * ".join(
            "%d(%s)" % (p, "inert" if inert[p] else "split") for p in combo)))
    print("  products exceeding the claimed bound (t = 1..4, or the per-round factor): %d" % len(viol))
    for v in viol[:10]:
        print("   ", v)
    return not viol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="tiny,formula,primes,exact,scan,random,sample")
    ap.add_argument("--seed", type=int, default=20261127)
    ap.add_argument("--per-cell", type=int, default=60)
    ap.add_argument("--trials", type=int, default=300000)
    ap.add_argument("--sample-scale", type=float, default=1.0)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    parts = args.only.split(",")
    ok = True
    t0 = time.time()
    if "tiny" in parts:
        ok &= part_tiny(rng)
    if "formula" in parts:
        ok &= part_formula()
    if "primes" in parts:
        ok &= part_primes(args.per_cell, rng)
    if "exact" in parts:
        ok &= part_exact()
    if "scan" in parts:
        ok &= part_scan('SQFT', 23, 2000, 400)
        ok &= part_scan('SQFT3', 211, 6000, 700)
    if "random" in parts:
        ok &= part_random(args.trials, rng)
    if "sample" in parts:
        ok &= part_sample(rng, args.sample_scale)
    print("RESULT:", "all checks passed" if ok else "SOME CHECK FAILED", "(%.0f s)" % (time.time() - t0))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
