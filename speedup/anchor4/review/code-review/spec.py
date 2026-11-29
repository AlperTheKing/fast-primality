#!/usr/bin/env python3
"""Reviewer's independent model of PROOF.md section 3 (written from the text, not from
a4.c or ref/), plus exact enumeration of H and L for composite n.

Used to compare with the white-box harness (harness.c):
  - the anchors h_q the program built (dumped from its state) against the text,
  - acceptance of every coin of a ring round / scalar round against the text,
  - the exact acceptance probability against Lemma 2, Lemma 3 and the printed 2^-e.
"""
import math
import random
import sys
from fractions import Fraction
from itertools import product

import rv

sys.set_int_max_str_digits(0)


class Ring:
    def __init__(self, n, c):
        self.n, self.c = n, c % n

    def mul(self, a, b):
        n = self.n
        return ((a[0] * b[0] + self.c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)

    def pow(self, a, e):
        r = (1 % self.n, 0)
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def conj(self, a):
        return (a[0], (-a[1]) % self.n)

    def norm(self, a):
        return (a[0] * a[0] - self.c * a[1] * a[1]) % self.n


def parse_plan(line):
    """Line 'PLAN|FULL|LIST key=value ...' of the harness."""
    toks = line.strip().split(" ")
    d = {"kind": toks[0]}
    for t in toks[1:]:
        if "=" in t:
            k, v = t.split("=", 1)
            d[k] = v
    for k in ("n", "bits", "a", "c", "t", "chain", "R", "r", "e", "D", "dm", "dp", "ns", "nt"):
        d[k] = int(d[k])
    sa, ta = [], []
    if d["sa"] != "-":
        for tok in d["sa"].split(";"):
            q, v, kap, h = tok.split(":")
            sa.append((int(q), int(v), int(kap), int(h)))
    if d["ta"] != "-":
        for tok in d["ta"].split(";"):
            q, v, kap, h0, h1 = tok.split(":")
            ta.append((int(q), int(v), int(kap), (int(h0), int(h1))))
    d["sa"], d["ta"] = sa, ta
    return d


class SpecError(Exception):
    pass


def spec_setup(P, bound=None):
    """Recompute, from the text of section 3, everything the plan P (dumped from the
    program) must agree with.  Returns a dict with the groups <h_q> as tables.
    Raises SpecError on a disagreement."""
    n = P["n"]
    bits = n.bit_length()
    if bits != P["bits"]:
        raise SpecError("bits")
    bound = bound or rv.anchor_bound(bits)
    hm, hp = rv.hit_lists(n, bound)
    # step 2: parameters
    a = None
    for p in rv._PR:
        if p >= 4096:
            break
        if rv.jacobi(p, n) == -1:
            a = p
            break
    if a != P["a"]:
        raise SpecError("a: text %s program %s" % (a, P["a"]))
    c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else a
    if c != P["c"]:
        raise SpecError("c")
    if rv.jacobi(c, n) != -1:
        raise SpecError("(c/n) != -1")
    R = Ring(n, c)
    t = P["t"]
    if P["chain"] in (1, 2) or P["nt"]:
        tt = None
        for cand in range(1, 4096):
            if rv.jacobi(cand * cand - c, n) == -1:
                tt = cand
                break
        if tt != t:
            raise SpecError("t: text %s program %s" % (tt, t))
    Fm = math.prod(q ** rv.val(n - 1, q) for q in hm)
    Fp = math.prod(q ** rv.val(n + 1, q) for q in hp)
    # step 3: fixed chain
    if P["chain"] == 1:
        z0 = (t % n, 1)
        A0 = R.pow(z0, (n - 1) // Fm)
        if R.mul(R.pow(A0, Fm), z0) != R.conj(z0):
            raise SpecError("ring chain: z0^n != conj(z0) but the program went on")
        w = R.norm(A0)
    else:
        w = pow(a, (n - 1) // Fm, n)
    u = None
    if P["chain"] in (1, 2):
        z0 = (t % n, 1)
        B0 = R.pow(z0, (n + 1) // Fp)
        nb = R.norm(B0)
        if math.gcd(nb, n) != 1:
            raise SpecError("N(B0) not a unit")
        cb = R.conj(B0)
        inv = pow(nb, -1, n)
        u = R.mul(R.mul(cb, cb), (inv, 0))
    kept_m, kept_p = {}, {}
    prod_gcd = 1
    for q in hm:
        v = rv.val(n - 1, q)
        g = pow(w, Fm // q ** v, n)
        x = pow(g, q ** (v - 1), n)
        if pow(x, q, n) != 1:
            raise SpecError("x^q != 1 at %d but the program went on" % q)
        if q == 2:
            if x != n - 1:
                raise SpecError("x != -1 at 2 but the program went on")
            kept_m[q] = (v, g)
            continue
        if x == 1:
            continue
        prod_gcd = prod_gcd * (x - 1) % n
        kept_m[q] = (v, g)
    if math.gcd(prod_gcd, n) != 1:
        raise SpecError("scalar gcd condition fails but the program went on")
    if u is not None:
        prod_gcd = 1
        for q in hp:
            v = rv.val(n + 1, q)
            g = R.pow(u, Fp // q ** v)
            x = R.pow(g, q ** (v - 1))
            if R.pow(x, q) != (1, 0):
                raise SpecError("torus x^q != 1 at %d but the program went on" % q)
            if q == 2:
                if x != (n - 1, 0):
                    raise SpecError("torus x != -1 at 2 but the program went on")
                kept_p[q] = (v, g)
                continue
            if x == (1, 0):
                continue
            prod_gcd = prod_gcd * (x[0] - 1) % n
            kept_p[q] = (v, g)
        if math.gcd(prod_gcd, n) != 1:
            raise SpecError("torus gcd condition fails but the program went on")
    # anchors in use
    S = {"n": n, "c": c, "R": R, "hm": hm, "hp": hp, "kept_m": kept_m, "kept_p": kept_p, "sa": [], "ta": [],
         "Fm": Fm, "Fp": Fp}
    dm = dp = 1
    for q, v, kap, h in P["sa"]:
        if q not in kept_m:
            raise SpecError("scalar anchor %d in use but not kept by the text" % q)
        if v != kept_m[q][0] or not 1 <= kap <= v:
            raise SpecError("scalar v/kappa at %d" % q)
        hh = pow(kept_m[q][1], q ** (v - kap), n)
        if hh != h:
            raise SpecError("scalar anchor element differs at %d: text %d program %d" % (q, hh, h))
        tab = {}
        x = 1
        for j in range(q ** kap):
            if x in tab:
                raise SpecError("h of too small order at %d" % q)
            tab[x] = j
            x = x * hh % n
        if x != 1:
            raise SpecError("h^(q^kappa) != 1 at %d" % q)
        S["sa"].append((q, v, kap, hh, tab))
        dm *= q ** kap
    for q, v, kap, h in P["ta"]:
        if q not in kept_p:
            raise SpecError("torus anchor %d in use but not kept by the text" % q)
        if v != kept_p[q][0] or not 1 <= kap <= v:
            raise SpecError("torus v/kappa at %d" % q)
        hh = R.pow(kept_p[q][1], q ** (v - kap))
        if hh != h:
            raise SpecError("torus anchor element differs at %d: text %s program %s" % (q, hh, h))
        tab = {}
        x = (1, 0)
        for j in range(q ** kap):
            if x in tab:
                raise SpecError("torus h of too small order at %d" % q)
            tab[x] = j
            x = R.mul(x, hh)
        if x != (1, 0):
            raise SpecError("torus h^(q^kappa) != 1 at %d" % q)
        S["ta"].append((q, v, kap, hh, tab))
        dp *= q ** kap
    if dm != P["dm"] or dp != P["dp"]:
        raise SpecError("dm/dp")
    if not any(q == 2 for q, *_ in S["sa"]):
        raise SpecError("2 not in use on the scalar side")
    torus_two = any(q == 2 for q, *_ in S["ta"])
    if torus_two and n % 4 != 3:
        raise SpecError("2 on the torus side for n = 1 mod 4")
    D = 1
    for q, v, kap, *_ in S["sa"]:
        if q == 2 and torus_two:
            continue
        D *= q ** kap
    for q, v, kap, *_ in S["ta"]:
        D *= q ** kap
    if D != P["D"]:
        raise SpecError("D: text %d program %d" % (D, P["D"]))
    if P["R"] < 1 or P["r"] < 0:
        raise SpecError("rounds")
    e = rv.certified_exponent(bits, D, P["R"], dm, P["r"])
    if e != P["e"]:
        raise SpecError("e: text %d program %d" % (e, P["e"]))
    S["dm"], S["dp"], S["D"], S["e"] = dm, dp, D, e
    return S


def spec_ring(S, z):
    """Step 5 for one z != 0.  0 accept, 1 non-unit (symbol 0), 2 Frobenius, 3 scalar
    membership, 4 torus membership, 9 not in the sample space (symbol +1)."""
    n, R = S["n"], S["R"]
    nz = R.norm(z)
    j = rv.jacobi(nz, n)
    if j == 1:
        return 9
    if j == 0:
        return 1
    if R.pow(z, n) != R.conj(z):
        return 2
    for q, v, kap, hh, tab in S["sa"]:
        y = pow(nz, (n - 1) // q ** kap, n)
        if y not in tab:
            return 3
        if q == 2 and tab[y] % 2 == 0:
            return 3
    if S["ta"]:
        cz = R.conj(z)
        u = R.mul(R.mul(cz, cz), (pow(nz, -1, n), 0))
        for q, v, kap, hh, tab in S["ta"]:
            y = R.pow(u, (n + 1) // q ** kap)
            if y not in tab:
                return 4
            if q == 2 and tab[y] % 2 == 0:
                return 4
    return 0


def spec_scalar(S, b):
    n = S["n"]
    for q, v, kap, hh, tab in S["sa"]:
        if pow(b, (n - 1) // q ** kap, n) not in tab:
            return 3
    return 0


# ------------------------------------------------------------ exact groups H and L

def _order_ok(powfn, g, one, h, hf):
    if powfn(g, h) != one:
        return False
    return all(powfn(g, h // l) != one for l in hf)


def local_H(p, e, n, c, rng):
    """All elements of H_i = {z in (R/p^e)^*: z^n = conj z} as pairs mod p^e."""
    pe = p ** e
    chi = rv.jacobi(c % p, p)
    Rp = Ring(p, c)
    if chi == -1:
        h = math.gcd(n - p, p * p - 1)
        hf = list(rv.factor_small(h))
        while True:
            z = (rng.randrange(p), rng.randrange(p))
            if z == (0, 0):
                continue
            g = Rp.pow(z, (p * p - 1) // h)
            if _order_ok(Rp.pow, g, (1, 0), h, hf):
                break
    else:
        h = math.gcd(n * n - 1, p - 1)
        hf = list(rv.factor_small(h))
        s = next(x for x in range(1, p) if (x * x - c) % p == 0)
        while True:
            x = rng.randrange(1, p)
            g1 = pow(x, (p - 1) // h, p)
            if _order_ok(lambda a, k: pow(a, k, p), g1, 1, h, hf):
                break
        g2 = pow(g1, n, p)
        inv2 = pow(2, -1, p)
        g = ((g1 + g2) * inv2 % p, (g1 - g2) * inv2 * pow(s, -1, p) % p)
    Re = Ring(pe, c)
    if e > 1:
        # Teichmueller lift: N = 1 mod h, N = 0 mod p^(2(e-1))
        K = p ** (2 * (e - 1))
        N = K * pow(K, -1, h) % (K * h)
        g = Re.pow(g, N)
    if Re.pow(g, n) != Re.conj(g):
        raise AssertionError("local generator not in H")
    out = []
    x = (1, 0)
    for _ in range(h):
        out.append(x)
        x = Re.mul(x, g)
    assert x == (1, 0)
    return h, out


def enumerate_H(n, c, fac, rng, limit=20_000_000):
    locs = []
    size = 1
    for p, e in fac.items():
        h, lst = local_H(p, e, n, c, rng)
        locs.append((p ** e, lst))
        size *= h
    if size > limit:
        return size, None
    idem = []
    for pe, _ in locs:
        m = n // pe
        idem.append(m * pow(m, -1, pe) % n)
    lists = [[(x * E % n, y * E % n) for x, y in lst] for (pe, lst), E in zip(locs, idem)]
    out = []
    for tup in product(*lists):
        x = sum(t[0] for t in tup) % n
        y = sum(t[1] for t in tup) % n
        out.append((x, y))
    return size, out


def enumerate_L(n, fac, rng):
    """All b with b^(n-1) = 1."""
    lists = []
    for p, e in fac.items():
        pe = p ** e
        phi = pe - pe // p
        l = math.gcd(n - 1, p - 1)
        lf = list(rv.factor_small(l))
        while True:
            x = rng.randrange(1, pe)
            if x % p == 0:
                continue
            g = pow(x, phi // l, pe)
            if _order_ok(lambda a, k: pow(a, k, pe), g, 1, l, lf):
                break
        m = n // pe
        E = m * pow(m, -1, pe) % n
        lst, x = [], 1
        for _ in range(l):
            lst.append(x * E % n)
            x = x * g % pe
        lists.append(lst)
    return [sum(t) % n for t in product(*lists)]


def units_R(n, c, fac):
    r = 1
    for p, e in fac.items():
        chi = rv.jacobi(c % p, p)
        r *= p ** (2 * (e - 1)) * (p - 1) * (p - chi)
    return r
