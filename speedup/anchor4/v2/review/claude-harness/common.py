"""Number theory and reference definitions shared by the test drivers (pure Python).

Nothing here looks at a4v2.c: the reference answers come from the definitions of
PROOF.md / PROOF-v2.md evaluated with Python integers.
"""
import os, random, subprocess, sys
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("A4_HARNESS_BIN", os.path.join(HERE, "bin"))  # mutants.py points this at a mutated build
FN = os.path.join(BIN, "harness_fn")
FN_SAN = os.path.join(BIN, "harness_fn_san")
HOOK = os.path.join(BIN, "harness_hook")
HOOK_SAN = os.path.join(BIN, "harness_hook_san")

_MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)


def is_prime(n):
    if n < 2:
        return False
    for p in _MR:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR:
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


def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def vq(n, q):
    v = 0
    while n and n % q == 0:
        n //= q
        v += 1
    return v


def factor(n):
    """trial division; for small n or n with small cofactors"""
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def prime_divisors(n):
    return [p for p, _ in factor(n)]


class CRT:
    def __init__(self, mods):
        self.mods = list(mods)
        self.N = 1
        for m in self.mods:
            self.N *= m
        self.coef = [(self.N // m) * pow(self.N // m, -1, m) % self.N for m in self.mods]

    def __call__(self, res):
        return sum(r * c for r, c in zip(res, self.coef)) % self.N

    def elt(self, res):
        """ring elements (pairs) modulo each prime -> pair modulo N"""
        return (self([r[0] for r in res]), self([r[1] for r in res]))


def sqrt_mod(a, p):
    """a square root of a modulo the odd prime p (a must be a residue)"""
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


class Ring:
    """(Z/n)[X]/(X^2 - c); elements are pairs (x0, x1)"""

    def __init__(self, n, c):
        self.n, self.c = n, c
        self.one = (1, 0)

    def mul(self, x, y):
        n = self.n
        return ((x[0] * y[0] + self.c * x[1] * y[1]) % n, (x[0] * y[1] + x[1] * y[0]) % n)

    def sqr(self, x):
        n = self.n
        return ((x[0] * x[0] + self.c * x[1] * x[1]) % n, 2 * x[0] * x[1] % n)

    def pow(self, x, e):
        if e < 0:
            raise ValueError
        n, c = self.n, self.c
        r0, r1 = 1, 0
        x0, x1 = x
        for bit in bin(e)[2:] if e else "":
            r0, r1 = (r0 * r0 + c * r1 * r1) % n, 2 * r0 * r1 % n
            if bit == "1":
                r0, r1 = (r0 * x0 + c * r1 * x1) % n, (r0 * x1 + r1 * x0) % n
        return (r0, r1)

    def conj(self, x):
        return (x[0], -x[1] % self.n)

    def norm(self, x):
        return (x[0] * x[0] - self.c * x[1] * x[1]) % self.n

    def inv(self, x):
        d = pow(self.norm(x), -1, self.n)
        return (x[0] * d % self.n, -x[1] * d % self.n)

    def rot(self, x):
        """conj(x)/x for a unit x: an element of norm one"""
        d = pow(self.norm(x), -1, self.n)
        c2 = self.sqr(self.conj(x))
        return (c2[0] * d % self.n, c2[1] * d % self.n)


def chi(c, p):
    """Legendre symbol (c/p) as +1/-1 (0 if p | c)"""
    r = pow(c % p, (p - 1) // 2, p)
    return 0 if r == 0 else (1 if r == 1 else -1)


def scalar_sylow_gen(p, q, rng):
    """generator of the q-Sylow subgroup of F_p^* and its order exponent b"""
    b = vq(p - 1, q)
    if b == 0:
        return 1, 0
    while True:
        g = pow(rng.randrange(2, p), (p - 1) // q ** b, p)
        if pow(g, q ** (b - 1), p) != 1:
            return g, b


def torus_sylow_gen(p, c, q, rng):
    """generator of the q-Sylow subgroup of the norm-one group of F_p[X]/(X^2-c), and b"""
    x = chi(c, p)
    assert x != 0
    order = p - x
    b = vq(order, q)
    R = Ring(p, c)
    if b == 0:
        return (1, 0), 0
    while True:
        w = (rng.randrange(p), rng.randrange(p))
        if R.norm(w) == 0:
            continue
        g = R.pow(R.rot(w), order // q ** b)
        if R.pow(g, q ** (b - 1)) != (1, 0):
            return g, b


def torus_all(p, c):
    """every norm-one element of F_p[X]/(X^2-c) (brute force over the first coordinate)"""
    out = []
    for x0 in range(p):
        # x0^2 - c x1^2 = 1
        for x1 in range(p):
            if (x0 * x0 - c * x1 * x1) % p == 1:
                out.append((x0, x1))
    return out


def random_prime(bits, rng, cond=lambda p: True):
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if cond(p) and is_prime(p):
            return p


def prime_with(bits, rng, modulus, residue, cond=lambda p: True, tries=2000000):
    """random prime of the given size with p = residue mod modulus"""
    lo, hi = 1 << (bits - 1), 1 << bits
    for _ in range(tries):
        k = rng.randrange(lo // modulus, hi // modulus + 1)
        p = k * modulus + residue
        if lo <= p < hi and p % 2 == 1 and cond(p) and is_prime(p):
            return p
    raise RuntimeError("no prime found")


def prime_exact(bits, rng, q, b, x, cond=lambda p: True, tries=400000):
    """random prime p of the given size with q^b exactly dividing p - x (x = +1 or -1)"""
    lo, hi = 1 << (bits - 1), 1 << bits
    M = q ** b
    for _ in range(tries):
        m = rng.randrange(lo // M, hi // M + 1)
        if m % q == 0:
            continue
        p = m * M + x
        if lo <= p < hi and p % 2 == 1 and cond(p) and is_prime(p):
            return p
    return None


# ---------------------------------------------------------------- reference definitions

def lifted_core(powq, is_one, member_index, j, gap, y):
    """PROOF-v2.md, Section 5, for an anchor g of order q^j and v = j + gap.

    powq(y) = y^q, is_one(y), member_index(w) = x with w = g^x (0 <= x < q^j) or None.
    Returns None if y^(q^v) != 1, else (l, x): l >= 0 least with y^(q^(j+l)) = 1 and
    x = the exponent of y^(q^l) in <g>, or None if y^(q^l) is not in <g>."""
    top = y
    for _ in range(j):
        top = powq(top)
    w, l = y, 0
    while not is_one(top):
        if l == gap:
            return None
        top = powq(top)
        w = powq(w)
        l += 1
    return (l, member_index(w))


def lifted_verdict(core, q, prim):
    """accept iff y^(q^l) is in <g> and, when l >= 1 (or with the primitive flag), generates <g>"""
    if core is None or core[1] is None:
        return 0
    l, x = core
    if (l >= 1 or prim) and x % q == 0:
        return 0
    return 1


class Side:
    """uniform interface to the scalar group (side 0) and to the ring (side 1) modulo n"""

    def __init__(self, side, n, c):
        self.side, self.n, self.c = side, n, c
        self.R = Ring(n, c)
        self.one = 1 if side == 0 else (1, 0)
        self.zero = 0 if side == 0 else (0, 0)
        self.minus = (n - 1) if side == 0 else (n - 1, 0)

    def mul(self, x, y):
        return x * y % self.n if self.side == 0 else self.R.mul(x, y)

    def pow(self, x, e):
        return pow(x, e, self.n) if self.side == 0 else self.R.pow(x, e)

    def fmt(self, y):
        return "%d" % y if self.side == 0 else "%d %d" % y

    def fmt2(self, y):
        return "%d 0" % y if self.side == 0 else "%d %d" % y

    def random(self, rng):
        return rng.randrange(self.n) if self.side == 0 else (rng.randrange(self.n), rng.randrange(self.n))


def sylow_gen(side, p, c, q, rng):
    return scalar_sylow_gen(p, q, rng) if side == 0 else torus_sylow_gen(p, c, q, rng)


def class_ok(c, n):
    """the residue class of n for which a4v2 uses this ring constant"""
    if c == -1:
        return n % 4 == 3
    if c == 2:
        return n % 8 == 5
    return n % 8 == 1 and gcd(c, n) == 1


# ---------------------------------------------------------------- harness drivers

def run_harness(binary, text, timeout=3000):
    env = dict(os.environ)
    env.setdefault("ASAN_OPTIONS", "detect_leaks=0")
    out = subprocess.run([binary], input=text, capture_output=True, text=True, timeout=timeout, env=env)
    if out.returncode != 0:
        raise RuntimeError("harness failed (%s): %s" % (out.returncode, out.stderr[-2000:]))
    if out.stderr.strip():
        raise RuntimeError("harness wrote to stderr: " + out.stderr[-2000:])
    return out.stdout.split("\n")[:-1] if out.stdout.endswith("\n") else out.stdout.split("\n")
