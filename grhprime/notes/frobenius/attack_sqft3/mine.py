"""Independent implementation of SQFT and SQFT3, written from sqft3_spec.md alone
(sections 3 and 4).  Exact integer arithmetic, Python integers.

Elements of R(n, c) = (Z/n)[x]/(x^2 - c) are pairs (e0, e1) meaning e0 + e1 x.

Two round evaluations:
  * literal: every power is computed as a power (sections 3.4, 3.5);
  * chain:   the one-long-exponentiation evaluation of section 4 (steps A to E).

Random numbers come from an object with a method randbelow(m) (uniform integer in
[0, m)).  The order of the draws is the one of section 3.6: the c of MR2 (rule
'random' only), then for each round e0, e1 as in 3.3.
"""

import math

SMALL20 = [2, 3, 5, 7, 11, 13, 17, 19]
SMALL200 = [p for p in range(2, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


class DomainError(ValueError):
    pass


# ---------------------------------------------------------------- arithmetic

def jacobi(a, n):
    """(a/n) for odd n > 0."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("jacobi needs odd n > 0")
    a %= n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def v3(m):
    u = 0
    while m % 3 == 0:
        m //= 3
        u += 1
    return u


def rmul(a, b, c, n):
    return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)


def rpow(a, e, c, n):
    if e < 0:
        raise ValueError("negative exponent")
    res = (1 % n, 0)
    base = (a[0] % n, a[1] % n)
    while e:
        if e & 1:
            res = rmul(res, base, c, n)
        e >>= 1
        if e:
            base = rmul(base, base, c, n)
    return res


def conj(a, n):
    return (a[0] % n, (-a[1]) % n)


def neg(a, n):
    return ((-a[0]) % n, (-a[1]) % n)


def norm(a, c, n):
    return (a[0] * a[0] - c * a[1] * a[1]) % n


def radd(a, b, n):
    return ((a[0] + b[0]) % n, (a[1] + b[1]) % n)


def one(n):
    return (1 % n, 0)


def phi3(y, c, n):
    return radd(radd(rmul(y, y, c, n), y, n), one(n), n)


# ---------------------------------------------------------------- start-up MR2

def choose_c(n, rule, rng):
    """Section 3.2, rule for c.  Returns (status, c): status 'ok' or 'cgcd'."""
    if rule == 'random':
        L = n.bit_length()
        C = max(64, L * L)
        for _ in range(100):
            c = 3 + rng.randbelow(C - 2)
            j = jacobi(c, n)
            if j == 0:
                return 'cgcd', c
            if j == -1:
                return 'ok', c
        # fall back to 'least'
    elif rule != 'least':
        raise ValueError(rule)
    c = 3
    while True:
        j = jacobi(c, n)
        if j == 0:
            return 'cgcd', c
        if j == -1:
            return 'ok', c
        c += 1


def mr2(n, rule='least', rng=None):
    """Section 3.2.  Returns dict(verdict, reason, c, alpha, eps)."""
    r8 = n % 8
    if r8 in (3, 7):
        c = -1
        alpha = pow(2, (n - 3) // 4, n)
        t = (2 * alpha * alpha) % n
        if t != 1 and t != n - 1:
            return dict(verdict='fail', reason='mr2', c=c, alpha=alpha, eps=None)
        eps = (alpha, alpha)
    elif r8 == 5:
        c = 2
        alpha = pow(2, (n - 1) // 4, n)
        if (alpha * alpha) % n != n - 1:
            return dict(verdict='fail', reason='mr2', c=c, alpha=alpha, eps=None)
        eps = (0, (1 + alpha) * pow(2, -1, n) % n)
    elif r8 == 1:
        r = math.isqrt(n)
        if r * r == n:
            return dict(verdict='fail', reason='square', c=None, alpha=None, eps=None)
        status, c = choose_c(n, rule, rng)
        if status == 'cgcd':
            return dict(verdict='fail', reason='cgcd', c=c, alpha=None, eps=None)
        alpha = pow(c, (n - 1) // 8, n)
        if pow(alpha, 4, n) != n - 1:
            return dict(verdict='fail', reason='mr2', c=c, alpha=alpha, eps=None)
        eps = (alpha, 0)
    else:
        raise DomainError("n must be odd")
    return dict(verdict='pass', reason='pass', c=c, alpha=alpha, eps=eps)


# ---------------------------------------------------------------- sampler 3.3

def sample_z(n, c, rng):
    """Returns (status, z, draws): status 'ok' (z in U_-1) or 'zgcd'."""
    draws = 0
    while True:
        e0 = rng.randbelow(n)
        e1 = rng.randbelow(n)
        draws += 1
        if e0 == 0 and e1 == 0:
            continue
        J = jacobi((e0 * e0 - c * e1 * e1) % n, n)
        if J == 1:
            continue
        if J == 0:
            return 'zgcd', (e0, e1), draws
        return 'ok', (e0, e1), draws


# ---------------------------------------------------------------- rounds, literal

def targets(eps, c, n):
    e3 = rpow(eps, 3, c, n)
    return [eps, neg(eps, n), e3, neg(e3, n)]


def sqft_round(n, c, eps, z):
    """Section 3.4 steps 2-4 (z already selected).  'pass', 'conj' or 'eighth'."""
    if rpow(z, n, c, n) != conj(z, n):
        return 'conj'
    w = rpow(z, (n * n - 1) // 8, c, n)
    if w not in targets(eps, c, n):
        return 'eighth'
    return 'pass'


def sqft3_round(n, c, eps, eps3, z):
    """Section 3.5.  Returns (outcome, i, eps3_new); i and eps3_new are None
    unless the round reached step 5 (i) or passed (eps3_new)."""
    out = sqft_round(n, c, eps, z)
    if out != 'pass':
        return out, None, None
    N2 = n * n - 1
    u = v3(N2)
    r = N2 // 3 ** u
    i = None
    for j in range(u + 1):
        if rpow(z, 3 ** j * r, c, n) == one(n):
            i = j
            break
    if i is None:
        raise AssertionError("step 5: no index (cannot happen after step 3)")
    if i == 0:
        return 'pass', 0, eps3
    e3n = rpow(z, 3 ** (i - 1) * r, c, n)
    if eps3 == one(n):
        if phi3(e3n, c, n) != (0, 0):
            return 'phi3', i, None
    else:
        if e3n != eps3 and e3n != rmul(eps3, eps3, c, n):
            return 'eps3', i, None
    return 'pass', i, e3n


# ---------------------------------------------------------------- round, section 4

def chain_params(n):
    sigma = 1 if n % 3 == 1 else -1
    m = n - sigma
    u = v3(m)
    s = m // 3 ** u
    delta = m % 8
    return sigma, m, u, s, delta


def sqft3_round_chain(n, c, eps, eps3, z, want=None):
    """Section 4 evaluation.  Returns (outcome_sqft3, i, eps3_new, outcome_sqft, info).
    The SQFT outcome is the same round's steps 2-3.  info holds T0, T."""
    if n % 3 == 0:
        raise DomainError("gcd(n, 6) must be 1")
    sigma, m, u, s, delta = chain_params(n)
    zp = [one(n)]
    for _ in range(9):
        zp.append(rmul(zp[-1], z, c, n))
    # A
    T0 = rpow(z, s // 8, c, n)
    # B
    T = T0
    rho = s % 8
    for _ in range(u):
        T = rmul(rmul(rmul(T, T, c, n), T, c, n), zp[(3 * rho) // 8], c, n)
        rho = (3 * rho) % 8
    info = dict(T0=T0, T=T, sigma=sigma, u=u, s=s, delta=delta)
    T8 = rpow(T, 8, c, n)
    # C
    if sigma == 1:
        ok2 = rmul(T8, zp[delta + 1], c, n) == conj(z, n)
    else:
        ok2 = rmul(T8, zp[delta], c, n) == (norm(z, c, n), 0)
    if not ok2:
        return 'conj', None, None, 'conj', info
    # D
    tg = targets(eps, c, n)
    if sigma == 1:
        w = rmul(rmul((norm(T, c, n), 0), rpow(T, delta, c, n), c, n), zp[delta * (delta + 2) // 8], c, n)
        ok3 = w in tg
    elif delta > 0:
        w = rmul(rmul(conj(T, n), rpow(T, delta - 1, c, n), c, n), zp[delta * (delta - 2) // 8], c, n)
        ok3 = w in tg
    else:
        cT = conj(T, n)
        cT2 = rmul(cT, cT, c, n)
        NT = (norm(T, c, n), 0)
        ok3 = any(cT2 == rmul(NT, tau, c, n) for tau in tg)
    if not ok3:
        return 'eighth', None, None, 'eighth', info
    # E
    W0 = rmul(rpow(T0, 8, c, n), zp[s % 8], c, n)
    if sigma == 1:
        e = norm(W0, c, n)
        pw = [e]
        for _ in range(u):
            pw.append(pow(pw[-1], 3, n))
        i = next(j for j in range(u + 1) if pw[j] == 1 % n)
        if i == 0:
            return 'pass', 0, eps3, 'pass', info
        e3n = (pw[i - 1], 0)
        if eps3 == one(n):
            if (e3n[0] * e3n[0] + e3n[0] + 1) % n != 0:
                return 'phi3', i, None, 'pass', info
        else:
            if e3n != eps3 and e3n != rmul(eps3, eps3, c, n):
                return 'eps3', i, None, 'pass', info
        return 'pass', i, e3n, 'pass', info
    else:
        Ws = [W0]
        for _ in range(u):
            W = Ws[-1]
            Ws.append(rmul(rmul(W, W, c, n), W, c, n))
        i = next(j for j in range(u + 1) if Ws[j][1] == 0)
        if i == 0:
            return 'pass', 0, eps3, 'pass', info
        a, b = Ws[i - 1]
        W = Ws[i - 1]
        cW = conj(W, n)
        if eps3 == one(n):
            if (3 * a * a + c * b * b) % n != 0:
                return 'phi3', i, None, 'pass', info
        else:
            if cW != rmul(eps3, W, c, n) and cW != rmul(rmul(eps3, eps3, c, n), W, c, n):
                return 'eps3', i, None, 'pass', info
        NW = norm(W, c, n)
        cW2 = rmul(cW, cW, c, n)
        inv = pow(NW, -1, n)
        e3n = (cW2[0] * inv % n, cW2[1] * inv % n)
        return 'pass', i, e3n, 'pass', info


# ---------------------------------------------------------------- complete tests 3.6

def sqft(n, t, rng, rule='least', trace=None):
    if n <= 20:
        raise DomainError("SQFT needs n > 20")
    if t < 1:
        raise DomainError("t >= 1")
    for p in SMALL20:
        if n % p == 0:
            return 'composite', 'trial'
    st = mr2(n, rule, rng)
    if trace is not None:
        trace.append(('mr2', st['verdict'], st['reason'], st['c']))
    if st['verdict'] != 'pass':
        return 'composite', st['reason']
    c, eps = st['c'], st['eps']
    for _ in range(t):
        status, z, _d = sample_z(n, c, rng)
        if status == 'zgcd':
            if trace is not None:
                trace.append(('z', z, 'zgcd'))
            return 'composite', 'zgcd'
        out = sqft_round(n, c, eps, z)
        if trace is not None:
            trace.append(('z', z, out))
        if out != 'pass':
            return 'composite', out
    return 'probably prime', None


def sqft3(n, t, rng, rule='least', trace=None, chain=False):
    if n <= 200 or n % 2 == 0:
        raise DomainError("SQFT3 needs odd n > 200")
    if t < 1:
        raise DomainError("t >= 1")
    for p in SMALL200:
        if n % p == 0:
            return 'composite', 'trial'
    st = mr2(n, rule, rng)
    if trace is not None:
        trace.append(('mr2', st['verdict'], st['reason'], st['c']))
    if st['verdict'] != 'pass':
        return 'composite', st['reason']
    c, eps = st['c'], st['eps']
    eps3 = one(n)
    for _ in range(t):
        status, z, _d = sample_z(n, c, rng)
        if status == 'zgcd':
            if trace is not None:
                trace.append(('z', z, 'zgcd', None))
            return 'composite', 'zgcd'
        if chain:
            out, i, new, _o, _info = sqft3_round_chain(n, c, eps, eps3, z)
        else:
            out, i, new = sqft3_round(n, c, eps, eps3, z)
        if trace is not None:
            trace.append(('z', z, out, i))
        if out != 'pass':
            return 'composite', out
        eps3 = new
    return 'probably prime', None


# ---------------------------------------------------------------- random source

class SplitMix64:
    """Own random source for my tests (not the vectors' stream)."""
    MASK = (1 << 64) - 1

    def __init__(self, seed):
        self.x = seed & self.MASK

    def next64(self):
        self.x = (self.x + 0x9E3779B97F4A7C15) & self.MASK
        z = self.x
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & self.MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & self.MASK
        return z ^ (z >> 31)

    def randbelow(self, m):
        if m <= 0:
            raise ValueError
        k = m.bit_length()
        words = (k + 63) // 64
        while True:
            v = 0
            for _ in range(words):
                v = (v << 64) | self.next64()
            v &= (1 << k) - 1
            if v < m:
                return v


class Recorder:
    """Wraps a source and records every randbelow call (m, value)."""

    def __init__(self, src):
        self.src = src
        self.log = []

    def randbelow(self, m):
        v = self.src.randbelow(m)
        self.log.append((m, v))
        return v


class Replayer:
    """Replays a recorded list; checks that the bound m asked for is the same."""

    def __init__(self, log):
        self.log = list(log)
        self.pos = 0
        self.mismatch = None

    def randbelow(self, m):
        if self.pos >= len(self.log):
            raise RuntimeError("replay exhausted")
        mm, v = self.log[self.pos]
        self.pos += 1
        if mm != m and self.mismatch is None:
            self.mismatch = (self.pos - 1, mm, m)
        return v % m
