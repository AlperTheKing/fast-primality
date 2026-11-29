#!/usr/bin/env python3
"""
exact_small.py -- exact acceptance probabilities of the A4 rounds (as implemented in
a4_indep.py) for composites n with known small factorisation, without enumerating all
n^2 ring elements.

Method (own derivation, cross-checked against brute force by `selfcheck`):
  * an accepted z satisfies z^n = conj(z), so it lies in H = prod_i H_i (CRT);
  * H_i is enumerated per prime power p^e:  brute force when p^(2e) is small, otherwise
    - (c/p) = -1: R/p is the field F_{p^2}, conj = Frobenius, H_p = {z : z^(n-p) = 1};
    - (c/p) = +1: z <-> (z1, z2) = (x + y s, x - y s), s^2 = c; H_p = {z1^(n^2-1) = 1, z2 = z1^n};
    - e >= 2: Teichmueller lifts w^(p^(2(e-1))) of the solutions modulo p.
    Every enumerated element is re-checked with z^n == conj(z) modulo p^e.
  * the accepted elements are counted by applying the predicate of step 5 to each
    element of H;
  * the sample space of step 5 has n^2 - 1 - |R^*|/2 elements (nonzero z whose norm has
    Jacobi symbol -1 or 0), |R^*| = prod p^(2(e-1)) (p-1)(p-(c/p)).
  * scalar round: accepted b lie in L = prod L_i, L_i = {b : b^(n-1) = 1 mod p^e}.
"""
import sys, math, random, itertools
from fractions import Fraction
import a4_indep as A

BRUTE_LIMIT = 3_000_000


def factorize(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def sqrt_mod_p(c, p):
    c %= p
    for s in range(1, p):
        if s * s % p == c:
            return s
    raise ValueError("no square root")


def _prime_factors(m):
    return list(factorize(m).keys())


def local_H(n, c, p, e, rnd, force_brute=False):
    """All z modulo p^e (as pairs) with z a unit and z^n = conj(z)."""
    m = p ** e
    ring = A.QuadRing(m, c)
    if force_brute or m * m <= BRUTE_LIMIT:
        res = []
        cm = c % m
        for x in range(m):
            for y in range(m):
                if (x * x - cm * y * y) % p == 0:
                    continue
                z = (x, y)
                if ring.pow(z, n) == (x, (-y) % m):
                    res.append(z)
        return res
    chi = A.jacobi(c, p)
    if chi == 0:
        raise ValueError("p divides c")
    fld = A.QuadRing(p, c)
    if chi == -1:
        N = p * p - 1
        g = math.gcd((n - p) % N, N)
        pf = _prime_factors(g)
        while True:
            z = (rnd.randrange(p), rnd.randrange(p))
            if z == (0, 0):
                continue
            y = fld.pow(z, N // g)
            if all(fld.pow(y, g // l) != fld.one for l in pf):
                break
        sols = []
        cur = fld.one
        for _ in range(g):
            sols.append(cur)
            cur = fld.mul(cur, y)
    else:
        s = sqrt_mod_p(c, p)
        g = math.gcd(n * n - 1, p - 1)
        pf = _prime_factors(g)
        while True:
            y = pow(rnd.randrange(1, p), (p - 1) // g, p)
            if all(pow(y, g // l, p) != 1 for l in pf):
                break
        inv2 = pow(2, -1, p)
        inv2s = pow(2 * s, -1, p)
        sols = []
        z1 = 1
        for _ in range(g):
            z2 = pow(z1, n, p)
            sols.append(((z1 + z2) * inv2 % p, (z1 - z2) * inv2s % p))
            z1 = z1 * y % p
    if e > 1:
        lift_exp = p ** (2 * (e - 1))
        sols = [ring.pow(z, lift_exp) for z in sols]
    for z in sols:
        assert ring.pow(z, n) == ring.conj(z), "local H element fails the Frobenius relation"
    assert len(set(sols)) == len(sols)
    return sols


def local_L(n, p, e, rnd):
    """All b modulo p^e with b^(n-1) = 1."""
    m = p ** e
    if m <= 2_000_000:
        return [b for b in range(1, m) if b % p and pow(b, n - 1, m) == 1]
    if e != 1:
        raise ValueError("large prime power not supported")
    g = math.gcd(n - 1, p - 1)
    pf = _prime_factors(g)
    while True:
        y = pow(rnd.randrange(1, p), (p - 1) // g, p)
        if all(pow(y, g // l, p) != 1 for l in pf):
            break
    out, cur = [], 1
    for _ in range(g):
        out.append(cur)
        cur = cur * y % p
    return out


def crt_idempotents(n, fac):
    ids = []
    for p, e in fac.items():
        m = p ** e
        co = n // m
        ids.append(co * pow(co, -1, m) % n)
    return ids


def unit_group_order(n, c, fac):
    r = 1
    for p, e in fac.items():
        r *= p ** (2 * (e - 1)) * (p - 1) * (p - A.jacobi(c, p))
    return r


class Exact:
    """Exact counts for one n and discriminant c."""

    def __init__(self, n, c, seed=7, max_H=3_000_000):
        self.n, self.c = n, c
        self.fac = factorize(n)
        self.rnd = random.Random(seed)
        self.ids = crt_idempotents(n, self.fac)
        self.Hloc = [local_H(n, c, p, e, self.rnd) for p, e in self.fac.items()]
        self.H_order = 1
        for h in self.Hloc:
            self.H_order *= len(h)
        self.Rstar = unit_group_order(n, c, self.fac)
        self.space = n * n - 1 - self.Rstar // 2          # sample space of step 5
        self.max_H = max_H
        self._H = None
        self._L = None

    def H(self):
        if self._H is None:
            if self.H_order > self.max_H:
                raise ValueError("H too large (%d)" % self.H_order)
            n = self.n
            parts = []
            for h, idem in zip(self.Hloc, self.ids):
                parts.append([(x * idem % n, y * idem % n) for x, y in h])
            acc = [(0, 0)]
            for part in parts:
                acc = [((x0 + x1) % n, (y0 + y1) % n) for (x0, y0) in acc for (x1, y1) in part]
            self._H = acc
        return self._H

    def L(self):
        if self._L is None:
            n = self.n
            acc = [0]
            for (p, e), idem in zip(self.fac.items(), self.ids):
                loc = local_L(n, p, e, self.rnd)
                acc = [(b0 + b1 * idem) % n for b0 in acc for b1 in loc]
            self._L = acc
        return self._L

    def ring_accept_count(self, plan):
        """number of z in the sample space accepted by step 5 for `plan`."""
        n, c = self.n, self.c
        ring = A.QuadRing(n, c)
        msets = []
        for q, k, h in plan.minus:
            vals, acc = set(), 1 % n
            for j in range(q ** k):
                if q != 2 or j % 2 == 1:
                    vals.add(acc)
                acc = acc * h % n
            msets.append(((n - 1) // q ** k, vals))
        psets = []
        for q, k, h in plan.plus:
            vals, acc = set(), ring.one
            for j in range(q ** k):
                if q != 2 or j % 2 == 1:
                    vals.add(acc)
                acc = ring.mul(acc, h)
            psets.append(((n + 1) // q ** k, vals))
        cnt = 0
        for z in self.H():
            Nz = ring.norm(z)
            if A.jacobi(Nz, n) != -1:
                continue
            ok = True
            for e, vals in msets:
                if pow(Nz, e, n) not in vals:
                    ok = False
                    break
            if ok and psets:
                wz = ring.conj_over(z)
                for e, vals in psets:
                    if ring.pow(wz, e) not in vals:
                        ok = False
                        break
            if ok:
                cnt += 1
        return cnt

    def scalar_accept_count(self, plan):
        n = self.n
        msets = []
        for q, k, h in plan.minus:
            vals, acc = set(), 1 % n
            for j in range(q ** k):
                vals.add(acc)
                acc = acc * h % n
            msets.append(((n - 1) // q ** k, vals))
        return sum(1 for b in self.L() if all(pow(b, e, n) in vals for e, vals in msets))

    def probabilities(self, plan):
        pr = Fraction(self.ring_accept_count(plan), self.space)
        ps = Fraction(self.scalar_accept_count(plan), self.n - 1) if plan.r else Fraction(1)
        return pr, ps, pr ** plan.R * ps ** plan.r


def selfcheck(limit=700, seed=3):
    """Cross-check the CRT/structure enumeration against plain brute force over all of R."""
    rnd = random.Random(seed)
    checked = 0
    for n in range(15, limit, 2):
        if A.is_small_prime(n) or A.is_square(n):
            continue
        a = A.least_nonresidue_prime(n)
        c = A.discriminant(n, a)
        fac = factorize(n)
        ring = A.QuadRing(n, c)
        # brute force H and the sample space
        jac = [A.jacobi(v, n) for v in range(n)]
        Hb, space = [], 0
        cm = c % n
        for x in range(n):
            for y in range(n):
                if x == 0 and y == 0:
                    continue
                s = jac[(x * x - cm * y * y) % n]
                if s != 1:
                    space += 1
                if math.gcd((x * x - cm * y * y) % n, n) == 1 and ring.pow((x, y), n) == (x, (-y) % n):
                    Hb.append((x, y))
        ex = Exact(n, c)
        assert ex.space == space, (n, ex.space, space)
        assert sorted(ex.H()) == sorted(Hb), (n, len(ex.H()), len(Hb))
        # structural local enumeration against local brute force
        for p, e in fac.items():
            if p > 2 and p ** e < 60:
                b = sorted(local_H(n, c, p, e, rnd, force_brute=True))
                global BRUTE_LIMIT
                save = BRUTE_LIMIT
                BRUTE_LIMIT = 0
                try:
                    s2 = sorted(local_H(n, c, p, e, rnd))
                finally:
                    BRUTE_LIMIT = save
                assert b == s2, (n, p, e, len(b), len(s2))
        Lb = sorted(b for b in range(1, n) if pow(b, n - 1, n) == 1)
        assert sorted(ex.L()) == Lb, n
        checked += 1
    print("exact_small selfcheck: %d composites below %d, CRT/structure enumeration == brute force" % (checked, limit))


if __name__ == "__main__":
    selfcheck(int(sys.argv[1]) if len(sys.argv) > 1 else 700)
