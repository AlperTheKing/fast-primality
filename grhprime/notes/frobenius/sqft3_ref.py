#!/usr/bin/env python3
"""Reference implementation of SQFT and SQFT3 (IACR ePrint 2005/462), clarity first.

Specification: sqft3_spec.md in this folder (section numbers below refer to it).

Conventions
-----------
* R(n, c) = (Z/n)[x]/(x^2 - c).  An element is a pair (e0, e1) meaning e0 + e1*x,
  0 <= e0, e1 < n.  (The paper writes a*x + b; its (a, b) is our (b, a).)
* conj(e0 + e1 x) = e0 - e1 x,  N(e0 + e1 x) = e0^2 - c e1^2  (mod n).
* c is a small signed integer: -1, 2, or c >= 3.
* All randomness comes from an object with a method randbelow(m) (uniform integer in
  [0, m)), passed in by the caller.  SplitMix64 below is the deterministic generator
  shared with sqft3_fast.c, so that both programs make identical choices from a seed.
* Verdict strings: 'prime' (probably prime) or 'composite'.  Reasons for 'composite':
  'trial'  a prime below the trial-division limit divides n
  'square' n is a perfect square (start-up, n = 1 mod 8)
  'cgcd'   the symbol (c/n) is 0 for the candidate c (a factor of n was met)
  'mr2'    the start-up exponentiation failed
  'zgcd'   the symbol (N(z)/n) is 0 for the drawn z (a factor of n was met)
  'conj'   z^n != conj(z)                                   (round step 2)
  'eighth' z^((n^2-1)/8) not in {eps, -eps, eps^3, -eps^3}  (round step 3)
  'phi3'   eps3 = 1 and Phi_3(eps3') != 0                    (round step 8)
  'eps3'   eps3 != 1 and eps3' not in {eps3, eps3^2}         (round step 9)

Command line (all modes print a final line RESULT ...):
  python3 sqft3_ref.py selftest
  python3 sqft3_ref.py decide  < lines "n_hex seed t test c_rule"   -> one line per input
  python3 sqft3_ref.py rounds  < lines "n c eps0 eps1 e30 e31 z0 z1" -> one line per input
The test drivers (enumeration check of the exact formulas, agreement inputs, Monte Carlo
campaign, test vectors) are in sqft3_test.py.
"""

import sys
from fractions import Fraction
from math import gcd, isqrt

MASK64 = (1 << 64) - 1


# --------------------------------------------------------------------------------------
# 1. deterministic random source (identical in sqft3_fast.c)
# --------------------------------------------------------------------------------------

class SplitMix64:
    """64-bit generator; randbelow(m) by rejection on bit strings of length bitlen(m)."""

    def __init__(self, seed):
        self.state = seed & MASK64

    def next64(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return z ^ (z >> 31)

    def randbits(self, k):
        words = (k + 63) // 64
        x = 0
        for i in range(words):
            x |= self.next64() << (64 * i)
        return x & ((1 << k) - 1)

    def randbelow(self, m):
        if m <= 0:
            raise ValueError("randbelow needs m >= 1")
        k = m.bit_length()
        while True:
            x = self.randbits(k)
            if x < m:
                return x


# --------------------------------------------------------------------------------------
# 2. elementary number theory
# --------------------------------------------------------------------------------------

def qr_symbol(a, n):
    """The quadratic-residue symbol (a/n) for odd n > 0 (multiplicative in n)."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("qr_symbol needs odd n > 0")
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


def is_square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def valuation(m, p):
    k = 0
    while m % p == 0:
        m //= p
        k += 1
    return k


PRIMES_BELOW_200 = [p for p in range(2, 200) if all(p % q for q in range(2, isqrt(p) + 1))]


# --------------------------------------------------------------------------------------
# 3. arithmetic in R(n, c); elements are (e0, e1) = e0 + e1*x
# --------------------------------------------------------------------------------------

def r_one(n):
    return (1 % n, 0)


def r_scalar(a, n):
    return (a % n, 0)


def r_mul(z, w, n, c):
    """schoolbook product (the fast program uses the 3-product formula, spec 7.2)"""
    z0, z1 = z
    w0, w1 = w
    return ((z0 * w0 + c * z1 * w1) % n, (z0 * w1 + z1 * w0) % n)


def r_pow(z, e, n, c):
    """z^e for e >= 0, right-to-left binary powering (deliberately different from the
    left-to-right window method of sqft3_fast.c)"""
    result = r_one(n)
    base = z
    while e > 0:
        if e & 1:
            result = r_mul(result, base, n, c)
        base = r_mul(base, base, n, c)
        e >>= 1
    return result


def r_conj(z, n):
    return (z[0], (-z[1]) % n)


def r_neg(z, n):
    return ((-z[0]) % n, (-z[1]) % n)


def r_norm(z, n, c):
    return (z[0] * z[0] - c * z[1] * z[1]) % n


def r_inv(z, n, c):
    """inverse of a unit: conj(z) / N(z)"""
    d = pow(r_norm(z, n, c), -1, n)
    return (z[0] * d % n, (-z[1]) * d % n)


def r_phi3(z, n, c):
    """Phi_3(z) = z^2 + z + 1"""
    z2 = r_mul(z, z, n, c)
    return ((z2[0] + z[0] + 1) % n, (z2[1] + z[1]) % n)


def anchor_set(eps, n, c):
    """the admissible values of z^((n^2-1)/8): eps, -eps, eps^3, -eps^3 (spec 3.2)"""
    e3 = r_pow(eps, 3, n, c)
    return [eps, r_neg(eps, n), e3, r_neg(e3, n)]


# --------------------------------------------------------------------------------------
# 4. start-up MR2 (spec 3.1)
# --------------------------------------------------------------------------------------

def choose_c(n, rule='least', rng=None):
    """n = 1 (mod 8), not a square.  Returns (c, None) with (c/n) = -1, or (None, 'cgcd').
    rule 'least' : c = 3, 4, 5, ... until (c/n) != +1 (the first such c is an odd prime).
    rule 'random': up to 100 draws c = 3 + randbelow(C - 2), C = max(64, bitlen(n)^2),
                   until (c/n) != +1; after 100 failed draws the rule 'least' is used.
    Both rules are covered by the bound, which is a maximum over c (spec 3.1, 5.1)."""
    if rule == 'random':
        cap = max(64, n.bit_length() ** 2)
        for _ in range(100):
            c = 3 + rng.randbelow(cap - 2)
            j = qr_symbol(c, n)
            if j == -1:
                return c, None
            if j == 0:
                return None, 'cgcd'
    elif rule != 'least':
        raise ValueError("unknown rule for c")
    c = 3
    while True:
        j = qr_symbol(c, n)
        if j == -1:
            return c, None
        if j == 0:
            return None, 'cgcd'
        c += 1


def mr2(n, c_rule='least', rng=None, c=None):
    """Start-up.  Returns a dict with 'ok' True and c, alpha, eps, or 'ok' False and
    'reason'.  For n = 1 (mod 8) a fixed c may be passed (it must satisfy (c/n) = -1)."""
    if n % 4 == 3:
        alpha = pow(2, (n - 3) // 4, n)
        if 2 * alpha * alpha % n not in (1, n - 1):
            return {'ok': False, 'reason': 'mr2'}
        return {'ok': True, 'c': -1, 'alpha': alpha, 'eps': (alpha, alpha)}
    if n % 8 == 5:
        alpha = pow(2, (n - 1) // 4, n)
        if alpha * alpha % n != n - 1:
            return {'ok': False, 'reason': 'mr2'}
        half = (1 + alpha) * ((n + 1) // 2) % n
        return {'ok': True, 'c': 2, 'alpha': alpha, 'eps': (0, half)}
    if n % 8 != 1:
        raise ValueError("MR2 needs odd n")
    if is_square(n):
        return {'ok': False, 'reason': 'square'}
    if c is None:
        c, why = choose_c(n, c_rule, rng)
        if c is None:
            return {'ok': False, 'reason': why}
    elif qr_symbol(c, n) != -1:
        raise ValueError("c must satisfy (c/n) = -1")
    alpha = pow(c, (n - 1) // 8, n)
    if pow(alpha, 4, n) != n - 1:
        return {'ok': False, 'reason': 'mr2'}
    return {'ok': True, 'c': c, 'alpha': alpha, 'eps': (alpha, 0)}


# --------------------------------------------------------------------------------------
# 5. the random element z (spec 3.3)
# --------------------------------------------------------------------------------------

def sample_z(n, c, rng):
    """Draw e0, e1 uniformly in [0, n) (e0 first), not both 0, until (N(z)/n) != +1.
    Returns (z, None) when the symbol is -1, or (None, 'zgcd') when it is 0."""
    while True:
        e0 = rng.randbelow(n)
        e1 = rng.randbelow(n)
        if e0 == 0 and e1 == 0:
            continue
        j = qr_symbol((e0 * e0 - c * e1 * e1) % n, n)
        if j == -1:
            return (e0, e1), None
        if j == 0:
            return None, 'zgcd'


# --------------------------------------------------------------------------------------
# 6. the rounds, literally as printed (spec 3.2 and 3.4); every power is a power
# --------------------------------------------------------------------------------------

def sqft_round(n, c, eps, z):
    """SQFT_round steps 2-4 for a given z with (N(z)/n) = -1.  Returns 'pass', 'conj'
    or 'eighth'."""
    if r_pow(z, n, n, c) != r_conj(z, n):
        return 'conj'
    if r_pow(z, (n * n - 1) // 8, n, c) not in anchor_set(eps, n, c):
        return 'eighth'
    return 'pass'


def sqft3_round(n, c, eps, eps3, z, details=None):
    """SQFT3_round steps 2-10 for a given z with (N(z)/n) = -1; eps3 is 1 or a root of
    Phi_3.  Returns (code, eps3_out): code 'pass', 'conj', 'eighth', 'phi3' or 'eps3';
    eps3_out is the new state when code == 'pass', else None.  If a dict is passed as
    details, the index i of step 5 is stored in it."""
    one = r_one(n)
    if r_pow(z, n, n, c) != r_conj(z, n):                                  # step 2
        return 'conj', None
    if r_pow(z, (n * n - 1) // 8, n, c) not in anchor_set(eps, n, c):      # step 3
        return 'eighth', None
    u = valuation(n * n - 1, 3)                                            # step 4
    r = (n * n - 1) // 3 ** u
    powers = [r_pow(z, r, n, c)]                                           # z^(3^j r)
    for _ in range(u):
        powers.append(r_pow(powers[-1], 3, n, c))
    if powers[u] != one:
        raise AssertionError("z^(n^2-1) != 1 after steps 2 and 3 passed")
    i = min(j for j in range(u + 1) if powers[j] == one)                   # step 5
    if details is not None:
        details['i'] = i
    if i == 0:                                                             # step 6
        return 'pass', eps3
    new = powers[i - 1]                                                    # step 7
    if eps3 == one:                                                        # step 8
        if r_phi3(new, n, c) != (0, 0):
            return 'phi3', None
    elif new != eps3 and new != r_mul(eps3, eps3, n, c):                   # step 9
        return 'eps3', None
    return 'pass', new                                                     # step 10


# --------------------------------------------------------------------------------------
# 7. the same round with one long exponentiation (spec 4), as sqft3_fast.c evaluates it
# --------------------------------------------------------------------------------------

def chain_parameters(n):
    """sigma = +1 if n = 1 (mod 3) else -1;  m = n - sigma = 3^u s with 3 not dividing s;
    delta = m mod 8.  Then u = v_3(n^2-1) and r = s (n + sigma)."""
    sigma = 1 if n % 3 == 1 else -1
    m = n - sigma
    u, s = 0, m
    while s % 3 == 0:
        s //= 3
        u += 1
    return sigma, m, u, s, m % 8


def sqft3_round_fast(n, c, eps, eps3, z, third=True):
    """Identical decisions to sqft3_round (third=True) or to sqft_round (third=False).
    Returns (code, eps3_out, info) with info = {'T0': z^floor(s/8), 'T': z^floor(m/8),
    'i': index of step 5 or None}."""
    sigma, m, u, s, delta = chain_parameters(n)
    one = r_one(n)
    T0 = r_pow(z, s // 8, n, c)                       # the one long exponentiation
    T = T0
    rho = s % 8                                       # (3^j s) mod 8
    for _ in range(u):                                # T_{j+1} = T_j^3 z^floor(3 rho / 8)
        T = r_mul(r_mul(T, T, n, c), T, n, c)
        T = r_mul(T, r_pow(z, (3 * rho) // 8, n, c), n, c)
        rho = (3 * rho) % 8
    info = {'T0': T0, 'T': T, 'i': None}
    T8 = r_pow(T, 8, n, c)
    if sigma == 1:                                    # z^n = T^8 z^(delta+1)
        if r_mul(T8, r_pow(z, delta + 1, n, c), n, c) != r_conj(z, n):
            return 'conj', None, info
        w = r_mul(r_mul(r_scalar(r_norm(T, n, c), n), r_pow(T, delta, n, c), n, c),
                  r_pow(z, delta * (delta + 2) // 8, n, c), n, c)
    else:                                             # z^(n+1) = T^8 z^delta = N(z)
        if r_mul(T8, r_pow(z, delta, n, c), n, c) != r_scalar(r_norm(z, n, c), n):
            return 'conj', None, info
        if delta == 0:
            w = r_mul(r_conj(T, n), r_inv(T, n, c), n, c)
        else:
            w = r_mul(r_mul(r_conj(T, n), r_pow(T, delta - 1, n, c), n, c),
                      r_pow(z, delta * (delta - 2) // 8, n, c), n, c)
    if w not in anchor_set(eps, n, c):
        return 'eighth', None, info
    if not third:
        return 'pass', None, info
    W = r_mul(r_pow(T0, 8, n, c), r_pow(z, s % 8, n, c), n, c)   # z^s
    if sigma == 1:
        y = r_scalar(r_norm(W, n, c), n)              # z^r = N(z^s)
    else:
        y = r_mul(r_conj(W, n), r_inv(W, n, c), n, c)  # z^r = conj(z^s)/z^s
    prev, i = None, 0
    while y != one:
        if i == u:
            raise AssertionError("z^(n^2-1) != 1 after steps 2 and 3 passed")
        prev = y
        y = r_pow(y, 3, n, c)
        i += 1
    info['i'] = i
    if i == 0:
        return 'pass', eps3, info
    if eps3 == one:
        if r_phi3(prev, n, c) != (0, 0):
            return 'phi3', None, info
    elif prev != eps3 and prev != r_mul(eps3, eps3, n, c):
        return 'eps3', None, info
    return 'pass', prev, info


# --------------------------------------------------------------------------------------
# 8. the complete tests (spec 3.5)
# --------------------------------------------------------------------------------------

def sqft(n, t, rng, c_rule='least', trace=None):
    """SQFT with t rounds on an integer n > 20.  Returns (verdict, reason)."""
    if n <= 20:
        raise ValueError("SQFT is defined for n > 20")
    if any(n % p == 0 for p in PRIMES_BELOW_200 if p < 20):
        return 'composite', 'trial'
    st = mr2(n, c_rule, rng)
    if trace is not None:
        trace.append(('mr2', st))
    if not st['ok']:
        return 'composite', st['reason']
    c, eps = st['c'], st['eps']
    for _ in range(t):
        z, why = sample_z(n, c, rng)
        if z is None:
            return 'composite', why
        code = sqft_round(n, c, eps, z)
        if trace is not None:
            trace.append(('round', z, code, None))
        if code != 'pass':
            return 'composite', code
    return 'prime', 'pass'


def sqft3(n, t, rng, c_rule='least', trace=None):
    """SQFT3 with t rounds on an odd integer n > 200.  Returns (verdict, reason)."""
    if n <= 200 or n % 2 == 0:
        raise ValueError("SQFT3 is defined for odd n > 200")
    if any(n % p == 0 for p in PRIMES_BELOW_200):
        return 'composite', 'trial'
    st = mr2(n, c_rule, rng)
    if trace is not None:
        trace.append(('mr2', st))
    if not st['ok']:
        return 'composite', st['reason']
    c, eps = st['c'], st['eps']
    eps3 = r_one(n)
    for _ in range(t):
        z, why = sample_z(n, c, rng)
        if z is None:
            return 'composite', why
        d = {}
        code, out = sqft3_round(n, c, eps, eps3, z, d)
        if trace is not None:
            trace.append(('round', z, code, d.get('i')))
        if code != 'pass':
            return 'composite', code
        eps3 = out
    return 'prime', 'pass'


# --------------------------------------------------------------------------------------
# 9. exact acceptance probability of one round for given n, c (spec 6; DERIVED there,
#    checked against full enumeration).  Not part of the test itself.
# --------------------------------------------------------------------------------------

def exact_round(n, c, fac):
    """fac: dict prime -> exponent of n, gcd(n, 6c) = 1, (c/n) = -1.  For any anchor eps
    with eps^4 = -1 and eps^n = conj(eps) ("compatible"), returns a dict with
      'sqft'  : P(one SQFT round accepts)
      'sqft3' : P(one SQFT3 round with eps3 = 1 accepts)
      'rate'  : P(one SQFT3 round accepts | a root eps3 of Phi_3 learned before)
      'classes': number of compatible anchor classes {eps^j : j odd} (all have the
                 same acceptance probability), 0 if no round can accept.
    Notation: g_p = gcd(n - p, p^2 - 1) for (c/p) = -1, gcd(n^2 - 1, p - 1) for
    (c/p) = +1; U_p = |R(p^e, c)^*|; e2 = v_2(n^2 - 1)."""
    e2 = valuation(n * n - 1, 2)
    gs, us, bs = [], [], []
    odd_inert = 0
    for p, e in fac.items():
        chi = qr_symbol(c, p)
        if chi == 0:
            raise ValueError("c shares a factor with n")
        if chi == -1:
            g = gcd(n - p, p * p - 1)
            U = (p * p - 1) * p ** (2 * (e - 1))
            if e % 2 == 1 and valuation(p * p - 1, 2) == e2:
                odd_inert += 1
        else:
            g = gcd(n * n - 1, p - 1)
            U = (p - 1) ** 2 * p ** (2 * (e - 1))
        gs.append(g)
        us.append(U)
        bs.append(valuation(g, 3))
    w = len(fac)
    zero = {'sqft': Fraction(0), 'sqft3': Fraction(0), 'rate': Fraction(0), 'classes': 0,
            'w': w, 'B': sum(bs), 'bmin': min(bs)}
    if any(valuation(g, 2) != e2 for g in gs) or odd_inert % 2 == 0:
        return zero
    p8 = Fraction(8) ** (1 - w)
    for g, U in zip(gs, us):
        p8 *= Fraction(g, U)
    B, bmin = sum(bs), min(bs)
    S = sum(3 ** (w * (k - 1)) for k in range(1, bmin + 1))
    return {'sqft': p8, 'sqft3': p8 * Fraction(1 + 2 ** w * S, 3 ** B),
            'rate': p8 * Fraction(1 + 2 * S, 3 ** B), 'classes': 4 ** (w - 1),
            'w': w, 'B': B, 'bmin': bmin}


def exact_t_rounds(d, t):
    """P(t SQFT3 rounds accept), state carried, from exact_round's dict (spec 6.3).
    A0 = P(a round passes with i = 0); F1 = P(the first round with eps3 = 1 passes with
    i >= 1); afterwards every round passes with probability rate.  Summing over the
    round m in which the first root of Phi_3 is learned:
        P_t = A0^t + sum_{m=1..t} A0^(m-1) F1 rate^(t-m)."""
    if d['classes'] == 0:
        return Fraction(0)
    A0 = d['sqft'] / 3 ** d['B']
    F1 = d['sqft3'] - A0
    total = A0 ** t
    for m in range(1, t + 1):
        total += A0 ** (m - 1) * F1 * d['rate'] ** (t - m)
    return total


# --------------------------------------------------------------------------------------
# 10. text formats shared with sqft3_fast.c
# --------------------------------------------------------------------------------------

CODES = {'pass': 0, 'conj': 1, 'eighth': 2, 'phi3': 3, 'eps3': 4}
REASONS = ['pass', 'conj', 'eighth', 'phi3', 'eps3', 'trial', 'square', 'cgcd', 'mr2', 'zgcd']


def hx(v):
    return format(v, 'x')


def decide_line(line):
    """input 'n_hex seed t test c_rule' (test sqft|sqft3, c_rule least|random);
    output 'verdict reason c z0:z1:code:i ...' (c = 0 if the start-up stopped first)"""
    nh, seed, t, test, rule = line.split()
    n, t = int(nh, 16), int(t)
    rng = SplitMix64(int(seed))
    trace = []
    if test == 'sqft3':
        verdict, reason = sqft3(n, t, rng, rule, trace)
    else:
        verdict, reason = sqft(n, t, rng, rule, trace)
    c = 0
    parts = []
    for item in trace:
        if item[0] == 'mr2':
            c = item[1]['c'] if item[1]['ok'] else 0
        else:
            _, z, code, i = item
            parts.append('%s:%s:%d:%d' % (hx(z[0]), hx(z[1]), CODES[code], -1 if i is None else i))
    return ' '.join([verdict, reason, str(c)] + parts)


def rounds_line(line):
    """input 'n c eps0 eps1 e30 e31 z0 z1' (hex, c decimal);
    output 'code i out0 out1 T0_0 T0_1 T_0 T_1 sqftcode' from the literal round, where
    T0, T are the literal powers z^floor(s/8), z^floor(m/8) ('-' when not defined)."""
    f = line.split()
    n, c = int(f[0], 16), int(f[1])
    eps = (int(f[2], 16), int(f[3], 16))
    eps3 = (int(f[4], 16), int(f[5], 16))
    z = (int(f[6], 16), int(f[7], 16))
    d = {}
    code, out = sqft3_round(n, c, eps, eps3, z, d)
    sigma, m, u, s, delta = chain_parameters(n)
    T0 = r_pow(z, s // 8, n, c)
    T = r_pow(z, m // 8, n, c)
    o = ('-', '-') if out is None else (hx(out[0]), hx(out[1]))
    i = d.get('i', -1)
    return '%d %d %s %s %s %s %s %s %d' % (CODES[code], i, o[0], o[1], hx(T0[0]), hx(T0[1]),
                                          hx(T[0]), hx(T[1]), CODES[sqft_round(n, c, eps, z)])


# --------------------------------------------------------------------------------------
# 11. self test
# --------------------------------------------------------------------------------------

def selftest():
    rng = SplitMix64(1)
    # symbol against the definition by squares for small primes and products
    for n in range(3, 200, 2):
        for a in range(0, 40):
            j = 1
            m = n
            fac = {}
            q = 3
            while q * q <= m:
                while m % q == 0:
                    fac[q] = fac.get(q, 0) + 1
                    m //= q
                q += 2
            if m > 1:
                fac[m] = fac.get(m, 0) + 1
            for p, e in fac.items():
                if a % p == 0:
                    lj = 0
                else:
                    lj = 1 if any((x * x - a) % p == 0 for x in range(p)) else -1
                j *= lj ** e
            assert qr_symbol(a, n) == j, (a, n)
    # primes pass, literal and fast rounds agree
    from itertools import count
    tested = 0
    for n in count(211, 2):
        if tested >= 200:
            break
        if any(n % p == 0 for p in PRIMES_BELOW_200) or any(n % q == 0 for q in range(3, isqrt(n) + 1, 2)):
            continue
        tested += 1
        for test in (sqft, sqft3):
            v, why = test(n, 3, rng)
            assert v == 'prime', (n, why)
        st = mr2(n)
        e3 = r_one(n)
        for _ in range(3):
            z, _w = sample_z(n, st['c'], rng)
            a = sqft3_round(n, st['c'], st['eps'], e3, z)
            b = sqft3_round_fast(n, st['c'], st['eps'], e3, z)
            assert a[0] == 'pass' and b[0] == 'pass' and a[1] == b[1], n
            e3 = a[1]
    # composites: literal and fast rounds agree on every z of a few small rings, for
    # every anchor eps with eps^4 = -1 and both kinds of state
    for n in (85, 119, 145, 203, 205):
        cs = [-1] if n % 4 == 3 else [2] if n % 8 == 5 else \
            [c for c in range(3, 40) if qr_symbol(c, n) == -1][:2]
        for c in cs:
            eps_list = [(a0, a1) for a0 in range(n) for a1 in range(n)
                        if r_pow((a0, a1), 4, n, c) == (n - 1, 0)][::7][:6]
            roots3 = [(a0, a1) for a0 in range(n) for a1 in range(n)
                      if r_phi3((a0, a1), n, c) == (0, 0)][:2]
            for eps in eps_list:
                for e3 in [r_one(n)] + roots3:
                    for a0 in range(n):
                        for a1 in range(n):
                            z = (a0, a1)
                            if qr_symbol(r_norm(z, n, c), n) != -1:
                                continue
                            x = sqft3_round(n, c, eps, e3, z)
                            y = sqft3_round_fast(n, c, eps, e3, z)
                            assert x[0] == y[0] and x[1] == y[1], (n, c, eps, z, x, y)
                            assert (x[0] in ('conj', 'eighth')) == \
                                (sqft_round(n, c, eps, z) != 'pass'), (n, z)
    print("RESULT selftest: PASS")


def main(argv):
    mode = argv[1] if len(argv) > 1 else 'selftest'
    if mode == 'selftest':
        selftest()
    elif mode == 'decide':
        k = 0
        for line in sys.stdin:
            if line.strip():
                print(decide_line(line))
                k += 1
        print("RESULT decide: %d lines" % k)
    elif mode == 'rounds':
        k = 0
        for line in sys.stdin:
            if line.strip():
                print(rounds_line(line))
                k += 1
        print("RESULT rounds: %d lines" % k)
    else:
        raise SystemExit("unknown mode " + mode)


if __name__ == '__main__':
    main(sys.argv)
