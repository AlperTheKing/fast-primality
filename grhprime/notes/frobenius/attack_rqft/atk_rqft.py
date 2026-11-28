#!/usr/bin/env python3
"""Independent implementation of one RQFT iteration, written from ../rqft_spec.md alone.

Implemented sections of the specification:
  2.1   S1, S2, pair search P1-P3, and S3-S5 by square and multiply in R (plain definition)
  4.8   the source's evaluation with triples (A_j, B_j, C_j) and a binary chain
  5.10  the recommended evaluation: norm-one ladder for V_e plus a power of Q = -c

An evaluation of S3-S5 for one pair returns (stage, j, w, y):
  stage  'step3' | 'step4' | 'step5' | 'pass'
  j      accepting index on 'pass' (-1 if x^s = 1, else the j with x^(2^j s) = -1), else None
  w, y   x^((n+1)/2) and x^(n+1) as coefficient pairs (u1, u0) of u1*x + u0
The two fast evaluations count their operations in an Ops object (section 4.7 / 5.6 accounting):
  S = squaring of a residue, M = product of two different residues (a product with a
  constant such as b, c, D, Q counts as M), R = reduction of a double-length value mod n,
  H = halving (u/2 mod n by a shift), I = modular inverse.
Exact integer arithmetic only.

Command line:  python3 atk_rqft.py [--core] [--method plain|triple|ladder|all] < lines "N B C"
prints "verdict stage j w1 w0 y1 y0" (same layout as the project's programs, '-' if absent).
"""
import math
import sys

B_TRIAL = 50000          # spec section 0: trial-division bound, also the maximal number of draws


def primes_upto(m):
    if m < 2:
        return []
    sieve = bytearray([1]) * (m + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(m) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, m + 1, i)))
    return [i for i in range(m + 1) if sieve[i]]


_PRIME_CACHE = {B_TRIAL: primes_upto(B_TRIAL)}


def primes_for_bound(bound):
    if bound not in _PRIME_CACHE:
        _PRIME_CACHE[bound] = primes_upto(bound)
    return _PRIME_CACHE[bound]


def jacobi(a, n):
    """Jacobi symbol (a/n) for odd n >= 1 (binary algorithm, written here)."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n must be odd and positive")
    a %= n
    res = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def v2(m):
    return (m & -m).bit_length() - 1


class Ops:
    """Operation counters, split by phase."""

    def __init__(self):
        self.ph = {}

    def add(self, phase, S=0, M=0, R=0, H=0, I=0):
        d = self.ph.setdefault(phase, [0, 0, 0, 0, 0])
        d[0] += S
        d[1] += M
        d[2] += R
        d[3] += H
        d[4] += I

    def total(self, phases=None):
        t = [0, 0, 0, 0, 0]
        for k, d in self.ph.items():
            if phases is None or k in phases:
                for i in range(5):
                    t[i] += d[i]
        return t


_NULL = None


def _ops(o):
    return o if o is not None else Ops()


# ---------------------------------------------------------------- ring R = Z/n[x]/(x^2 - b x - c)

def rmul(u, v, n, b, c):
    """(u1 x + u0)(v1 x + v0) with x^2 = b x + c (section 4.2)."""
    u1, u0 = u
    v1, v0 = v
    t = u1 * v1
    return ((u1 * v0 + u0 * v1 + b * t) % n, (u0 * v0 + c * t) % n)


def rpow(u, e, n, b, c):
    r = (0, 1)
    for bit in bin(e)[2:]:
        r = rmul(r, r, n, b, c)
        if bit == '1':
            r = rmul(r, u, n, b, c)
    return r


# ---------------------------------------------------------------- S1, S2, P2, P3

def prescreen(n, bound=B_TRIAL):
    """S1 and S2. Returns 'trial', 'square' or None."""
    r = math.isqrt(n)
    lim = min(bound, r)
    for p in primes_for_bound(bound):
        if p > lim:
            break
        if n % p == 0:
            return 'trial'
    if r * r == n:
        return 'square'
    return None


def pair_stage(n, b, c):
    """P2 then P3 for one pair 1 <= b, c < n. Returns 'gcd', 'symbols' (does not qualify) or None."""
    D = b * b + 4 * c
    for g in (math.gcd(D, n), math.gcd(b, n), math.gcd(c, n)):
        if 1 < g < n:
            return 'gcd'
    if jacobi(D, n) == -1 and jacobi(-c, n) == 1:
        return None
    return 'symbols'


# ---------------------------------------------------------------- S3-S5, plain definition (section 2.1)

def steps_plain(n, b, c):
    x = (1, 0)
    w = rpow(x, (n + 1) // 2, n, b, c)
    y = rmul(w, w, n, b, c)
    if w[0] != 0:
        return 'step3', None, w, y
    if y != (0, (-c) % n):
        return 'step4', None, w, y
    N2 = n * n - 1
    r = v2(N2)
    s = N2 >> r
    u = rpow(x, s, n, b, c)
    if u == (0, 1):
        return 'pass', -1, w, y
    for j in range(0, r - 1):          # 0 <= j <= r - 2
        if u == (0, n - 1):
            return 'pass', j, w, y
        u = rmul(u, u, n, b, c)
    return 'step5', None, w, y


# ---------------------------------------------------------------- S3-S5, the source's triples (section 4.8)

def steps_triple(n, b, c, ops=None):
    o = _ops(ops)
    cls3 = (n % 4 == 3)
    D = (b * b + 4 * c) % n
    o.add('setup', S=1, R=1)

    def half(u, ph):
        o.add(ph, H=1)
        return (u >> 1) if u % 2 == 0 else ((u + n) >> 1)

    def dbl(T, j, ph):
        A, B, C = T
        o.add(ph, S=2, M=1, R=3)
        twoC = 2 * C if j % 2 == 0 else -2 * C          # 2 (-1)^j C_j
        return ((A * A - twoC) % n, (A * B) % n, (C * C) % n)

    def inc(T, ph):
        A, B, C = T
        o.add(ph, M=4, R=3)                              # b A + D B reduced once
        return (half((b * A + D * B) % n, ph), half((A + b * B) % n, ph), (c * C) % n)

    def elt(T, ph):
        A, B, C = T
        o.add(ph, M=1, R=1)
        return (B, half((A - b * B) % n, ph))

    base = n + 1 if cls3 else n - 1
    rp = v2(base)
    sp = base >> rp
    t = (sp - 1) // 2
    m = (n + 1) // 2
    T = (2, 0, 1)
    j = 0
    if t > 0:
        for bit in bin(t)[2:]:
            T = dbl(T, j, 'chain')
            j = 2 * j
            if bit == '1':
                T = inc(T, 'chain')
                j += 1
    assert j == t
    Tt = T
    U = [inc(dbl(Tt, t, 'chain'), 'chain')]                 # triple at s'
    for e in range(1, rp):
        U.append(dbl(U[e - 1], (1 << (e - 1)) * sp, 'chain'))  # triple at 2^e s'
    Tm = U[rp - 1] if cls3 else inc(U[rp - 1], 'chain')      # triple at m = (n+1)/2
    w = elt(Tm, 'final')
    y = elt(dbl(Tm, m, 'final'), 'final')
    if w[0] != 0:
        return 'step3', None, w, y
    w0 = w[1]
    if y != (0, (n - c) % n):
        return 'step4', None, w, y
    qt = Tt[2] if t % 2 == 0 else (n - Tt[2]) % n             # (-c)^t
    if not cls3:
        g = w0 * qt % n
        o.add('final', M=1, R=1)
        if g == 1:
            return 'pass', -1, w, y
        if g == n - 1:
            return 'pass', 0, w, y
        for e in range(0, rp - 1):                            # 0 <= e <= r'-2
            v = (n - U[0][2]) % n if e == 0 else U[e][2]
            if v == n - 1:
                return 'pass', e + 1, w, y
        return 'step5', None, w, y
    A, Bc = U[0][0], U[0][1]
    two_w_qt = 2 * w0 * qt % n
    o.add('final', M=1, R=1)
    if Bc == 0 and A == two_w_qt:
        return 'pass', -1, w, y
    if Bc == 0 and A == (n - two_w_qt) % n:
        return 'pass', 0, w, y
    for e in range(0, rp - 1):
        if U[e][0] == 0:
            return 'pass', e + 1, w, y
    return 'step5', None, w, y


# ---------------------------------------------------------------- modular power with counting

def powc(a, e, n, o, ph, width=1):
    """a^e mod n, e >= 0; binary (width 1) or sliding window of the given width."""
    if e == 0:
        return 1 % n
    bits = bin(e)[2:]
    if width == 1:
        r = a
        for bit in bits[1:]:
            r = r * r % n
            o.add(ph, S=1, R=1)
            if bit == '1':
                r = r * a % n
                o.add(ph, M=1, R=1)
        return r
    a2 = a * a % n
    o.add(ph, S=1, R=1)
    tbl = [a]
    for _ in range(1, 1 << (width - 1)):
        tbl.append(tbl[-1] * a2 % n)
        o.add(ph, M=1, R=1)
    i = 0
    r = None
    L = len(bits)
    while i < L:
        if bits[i] == '0':
            r = r * r % n
            o.add(ph, S=1, R=1)
            i += 1
            continue
        jend = min(i + width, L)
        while bits[jend - 1] == '0':
            jend -= 1
        val = int(bits[i:jend], 2)
        if r is None:
            r = tbl[val >> 1]
        else:
            for _ in range(jend - i):
                r = r * r % n
                o.add(ph, S=1, R=1)
            r = r * tbl[val >> 1] % n
            o.add(ph, M=1, R=1)
        i = jend
    return r


# ---------------------------------------------------------------- S3-S5, recommended evaluation (section 5.10)

def steps_ladder(n, b, c, ops=None, width=1, full=True):
    """Section 5.10. Decisions use only the chain values and the powers of Q.
    With full=True, w and y are also rebuilt as elements of R by the formulas at the end of 5.10
    (reporting only, not counted)."""
    o = _ops(ops)
    cls3 = (n % 4 == 3)
    Q = (n - c) % n
    cinv = pow(c, -1, n)
    o.add('setup', I=1)
    bb = b * b % n
    o.add('setup', S=1, R=1)
    P = (-(bb * cinv) - 2) % n
    o.add('setup', M=1, R=1)
    base = n + 1 if cls3 else n - 1
    rp = v2(base)
    sp = base >> rp
    assert rp >= 2
    t = (sp - 1) // 2
    k = sp << (rp - 2)
    lt = t.bit_length()
    negP = (n - P) % n
    m2 = n - 2

    # chain (thread 1)
    Vt = Vt1 = None
    rec = None
    if cls3 and lt == 0:
        Vt, Vt1 = 2 % n, P
    X, Y = P, (P * P - 2) % n
    o.add('chain', S=1, R=1)
    cnt = 1

    def checkpoint(cnt, X, Y, Vt, Vt1, rec):
        if cls3:
            if cnt == lt:
                Vt, Vt1 = X, Y
            i = cnt - lt - 1
            if 0 <= i <= rp - 2 and rec is None and X == m2 and Y == negP:
                rec = i
        return Vt, Vt1, rec

    Vt, Vt1, rec = checkpoint(cnt, X, Y, Vt, Vt1, rec)
    for bit in bin(k)[3:]:
        if bit == '1':
            X, Y = (X * Y - P) % n, (Y * Y - 2) % n
        else:
            X, Y = (X * X - 2) % n, (X * Y - P) % n
        o.add('chain', S=1, M=1, R=2)
        cnt += 1
        Vt, Vt1, rec = checkpoint(cnt, X, Y, Vt, Vt1, rec)
    Vk, Vk1 = X, Y
    assert cnt == k.bit_length()

    # power (thread 2)
    if cls3:
        g = powc(Q, k, n, o, 'power', width)
    else:
        e1 = powc(Q, t, n, o, 'power', width)
        q = e1 * e1 % n
        o.add('power', S=1, R=1)
        q = q * Q % n
        o.add('power', M=1, R=1)
        if q == n - 1:
            rec = 0
        for i in range(1, rp - 1):              # q_i, i = 1 .. r'-2
            q = q * q % n
            o.add('power', S=1, R=1)
            if rec is None and q == n - 1:
                rec = i
        g = q

    # full elements (reporting / differential tests only; not counted)
    w = y = None
    if full:
        D = (b * b + 4 * c) % n
        beta = b * pow(Q, -1, n) % n
        E = (beta * Vk % n, (Vk1 - (P + 1) * Vk) % n)          # z^k (z - 1/z)
        zk = rmul(E, (2, (-b) % n), n, b, c)
        sc = Q * pow(b * D % n, -1, n) % n
        zk = (zk[0] * sc % n, zk[1] * sc % n)                     # z^k
        x2k = (g * zk[0] % n, g * zk[1] % n)
        w = x2k if cls3 else rmul((1, 0), x2k, n, b, c)
        y = rmul(w, w, n, b, c)

    # decisions
    if cls3:
        o.add('final', M=1, R=1)
        if (2 * Vk1 - P * Vk) % n != 0:
            return 'step3', None, w, y
        o.add('final', M=1, R=1, H=1)
        wv = g * Vk % n
        wv = (wv >> 1) if wv % 2 == 0 else ((wv + n) >> 1)
        if full:
            assert w == (0, wv), "class 3: full element disagrees with chain value"
        o.add('final', S=1, R=1)
        if wv * wv % n != Q:
            return 'step4', None, w, y
        o.add('final', M=2, R=2)
        if Vt == Vt1:
            lhs = Vt * Q % n
            wb = wv * b % n
            if lhs == wb:
                return 'pass', -1, w, y
            if lhs == (n - wb) % n:
                return 'pass', 0, w, y
        if rec is not None:
            return 'pass', rec + 1, w, y
        return 'step5', None, w, y
    if Vk1 != Vk:
        return 'step3', None, w, y
    o.add('final', M=2, R=2)
    wb = g * Vk % n * Q % n
    if full:
        assert w == (0, wb * pow(b, -1, n) % n), "class 1: full element disagrees with chain value"
    o.add('final', S=1, M=1, R=2)
    if wb * wb % n != Q * bb % n:
        return 'step4', None, w, y
    o.add('final', M=1, R=1)
    u = wb * e1 % n
    if u == b % n:
        return 'pass', -1, w, y
    if u == (n - b) % n:
        return 'pass', 0, w, y
    if rec is not None:
        return 'pass', rec + 1, w, y
    return 'step5', None, w, y


STEPS = {'plain': steps_plain, 'triple': steps_triple, 'ladder': steps_ladder}


# ---------------------------------------------------------------- one pair, one iteration

def rqft_pair(n, b, c, method='ladder', bound=B_TRIAL, core=False):
    """Per-pair interface of section 2.3: (verdict, stage, j, w, y)."""
    if not core:
        st = prescreen(n, bound)
        if st:
            return ('composite', st, None, None, None)
    st = pair_stage(n, b, c)
    if st == 'gcd':
        return ('composite', 'gcd', None, None, None)
    if st == 'symbols':
        return ('skip', 'symbols', None, None, None)
    stage, j, w, y = STEPS[method](n, b, c)
    if stage == 'pass':
        return ('probable_prime', 'pass', j, w, y)
    return ('composite', stage, None, w, y)


def rqft(n, rng, bound=B_TRIAL, method='ladder', maxdraws=None):
    """One iteration with pairs from rng (random.Random-like). Returns (verdict, stage, draws)."""
    if maxdraws is None:
        maxdraws = bound
    st = prescreen(n, bound)
    if st:
        return 'composite', st, 0
    for d in range(1, maxdraws + 1):
        b = rng.randrange(1, n)
        c = rng.randrange(1, n)
        st = pair_stage(n, b, c)
        if st == 'gcd':
            return 'composite', 'gcd', d
        if st is None:
            stage = STEPS[method](n, b, c)[0]
            return ('probable_prime' if stage == 'pass' else 'composite'), stage, d
    return 'probable_prime', 'nopair', maxdraws


def fmt(res):
    verdict, stage, j, w, y = res
    f = lambda v: '-' if v is None else str(v)
    w1, w0 = (None, None) if w is None else w
    y1, y0 = (None, None) if y is None else y
    return ' '.join([verdict, stage, f(j), f(w1), f(w0), f(y1), f(y0)])


def main(argv):
    core = '--core' in argv
    method = 'ladder'
    if '--method' in argv:
        method = argv[argv.index('--method') + 1]
    for line in sys.stdin:
        parts = line.split()
        if len(parts) < 3:
            continue
        n, b, c = (int(v) for v in parts[:3])
        if method == 'all':
            outs = {fmt(rqft_pair(n, b, c, mth, core=core)) for mth in STEPS}
            if len(outs) != 1:
                print('DISAGREE', n, b, c, outs)
                continue
            print(outs.pop())
        else:
            print(fmt(rqft_pair(n, b, c, method, core=core)))


if __name__ == '__main__':
    main(sys.argv[1:])
