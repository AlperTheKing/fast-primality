#!/usr/bin/env python3
"""Exact counting of RQFT passing pairs for squarefree n by the Chinese remainder theorem,
and construction of pairs with a prescribed outcome. Written for the adversarial check of
../rqft_spec.md; it uses only the definition of S3-S5 (spec section 2.1).

Local picture at a prime p | n (D and c units mod p):
  inert, (D/p) = -1:  R_p = F_{p^2}, x an element outside F_p; the pair (b, c) mod p is
                      (x + x^p, -x^(p+1)), two conjugate elements per pair.
  split, (D/p) = +1:  R_p = F_p x F_p, x = (alpha, beta), alpha != beta, both nonzero;
                      the pair is (alpha + beta, -alpha beta), two orderings per pair.
Every condition of S3, S4 and the local 2-adic level of x^s is a condition on these elements:
  S3 locally:  x^((n+1)/2) lies in the diagonal (in F_p for inert p),
  S4 locally:  x^(n+1) = -c, i.e. x^(n+1) = x^(p+1) (inert) or alpha^n = beta, beta^n = alpha (split),
  level:       -1 if x^s = 1, j if x^(2^j s) = -1 (j >= 0), None otherwise.
A pair mod n passes S3-S5 iff it passes S3 and S4 at every p and all local levels are equal to
one L in {-1, 0, ..., r-2}. The symbols multiply: (D/n) = prod (D/p), (-c/n) = prod (-c/p).
"""
import math
import random
from functools import reduce
from sympy import factorint, isprime


def v2(m):
    return (m & -m).bit_length() - 1


def divisors(fact):
    ds = [1]
    for p, e in fact.items():
        ds = [d * p ** i for d in ds for i in range(e + 1)]
    return ds


def totient_of_divisor(d, primes):
    r = d
    for p in primes:
        if d % p == 0:
            r = r // p * (p - 1)
    return r


def level_of_order(dprime):
    """Level of an element u = x^s of order dprime: -1 if dprime = 1, j if dprime = 2^(j+1)."""
    if dprime == 1:
        return -1
    if dprime & (dprime - 1) == 0:
        return v2(dprime) - 1
    return None


# ------------------------------------------------------------------ local tables

_FACT_CACHE = {}


def fact_pm1(p):
    """Factorizations of p - 1 and p + 1 (cached)."""
    if p not in _FACT_CACHE:
        _FACT_CACHE[p] = (dict(factorint(p - 1)), dict(factorint(p + 1)))
    return _FACT_CACHE[p]


def fact_of_divisor(G, fN):
    """Factorization of G, given the factorization fN of a multiple of G."""
    out = {}
    for q, e in fN.items():
        k = 0
        while k < e and G % q == 0:
            G //= q
            k += 1
        if k:
            out[q] = k
    assert G == 1
    return out


def local_inert(n, p):
    """Inert local pairs mod p (c != 0) passing S3 and S4 locally, counted by (eps_c, level, bzero).
    Only orders d | gcd(p^2 - 1, n - p, (n+1)(p-1)/2) can pass S4 and S3; d must not divide p - 1."""
    f1, f2 = fact_pm1(p)
    fN = dict(f1)
    for q, e in f2.items():
        fN[q] = fN.get(q, 0) + e
    N = p * p - 1
    r = v2(n * n - 1)
    s = (n * n - 1) >> r
    G = math.gcd(math.gcd(N, n - p), (n + 1) // 2 * (p - 1))
    fG = fact_of_divisor(G, fN)
    pr = list(fG)
    tab = {}
    for d in divisors(fG):
        if (p - 1) % d == 0:
            continue                      # element of F_p, not inert
        cnt2 = totient_of_divisor(d, pr)  # elements of exact order d (two conjugates per pair)
        epsc = 1 if (N // 2) % d == 0 else -1
        lev = level_of_order(d // math.gcd(d, s))
        bzero = (d // math.gcd(d, p - 1) == 2)   # x^(p-1) = -1  <=>  b = x + x^p = 0
        key = (epsc, lev, bzero)
        tab[key] = tab.get(key, 0) + cnt2
    for key in tab:
        assert tab[key] % 2 == 0
        tab[key] //= 2
    return tab, None


def local_split(n, p):
    """Split local pairs mod p passing S3 and S4 locally, by (eps_c, level, bzero).
    alpha = g^a of order d, beta = alpha^n (S4); d | (n^2 - 1)/2 (S4 and S3), d not | n - 1
    (alpha != beta). eps_c = +1 always (alpha beta = alpha^(n+1), n + 1 even).
    bzero: beta = -alpha  <=>  alpha^(n-1) = -1  <=>  d / gcd(d, n-1) = 2."""
    f1, _ = fact_pm1(p)
    r = v2(n * n - 1)
    s = (n * n - 1) >> r
    G = math.gcd(p - 1, (n * n - 1) // 2)
    fG = fact_of_divisor(G, f1)
    pr = list(fG)
    tab = {}
    for d in divisors(fG):
        if (n - 1) % d == 0:
            continue
        cnt2 = totient_of_divisor(d, pr)  # elements alpha of order d; two per unordered pair
        lev = level_of_order(d // math.gcd(d, s))
        bzero = (d // math.gcd(d, n - 1) == 2)
        key = (1, lev, bzero)
        tab[key] = tab.get(key, 0) + cnt2
    for key in tab:
        assert tab[key] % 2 == 0
        tab[key] //= 2
    return tab


def unit_pattern_counts(p, exclude_b0):
    """Number of pairs mod p with c != 0, D != 0 by ((D/p), (-c/p)); b = 0 excluded if asked.
    Formula derived by character sums: (p-1)^2/4 - (p-1)(e1+e2)/4; b = 0 gives (p-1)/2 pairs
    with e2 = (-1/p) e1."""
    chi_m1 = 1 if p % 4 == 1 else -1
    out = {}
    for e1 in (1, -1):
        for e2 in (1, -1):
            v = (p - 1) ** 2 // 4 - (p - 1) * (e1 + e2) // 4
            if exclude_b0 and e2 == chi_m1 * e1:
                v -= (p - 1) // 2
            out[(e1, e2)] = v
    return out


def exact_counts(primes, n=None):
    """Exact numbers for squarefree n = prod(primes) (distinct odd primes):
    pass     passing pairs mod n with (D/n) = -1, (-c/n) = 1 (all residues, as the source counts)
    pass_alg passing pairs with b a unit (the algorithm draws b in [1, n-1] and exits on gcd(b, n))
    M        the source's M(n): good symbols, or 1 < gcd(D, n) < n, or 1 < gcd(c, n) < n (mod n)
    M_alg    pairs in [1, n-1]^2 that end the pair search (spec section 3.3)
    levels   pass by accepting index L
    level_rm1 number of pairs whose local levels agree at r-1 (must be 0 by spec 3.4 item 6)."""
    if n is None:
        n = reduce(lambda u, v: u * v, primes)
    r = v2(n * n - 1)
    loc = []
    for p in primes:
        ti, _ = local_inert(n, p)
        ts = local_split(n, p)
        loc.append((ti, ts))
    levels_all = set()
    for ti, ts in loc:
        for key in list(ti) + list(ts):
            if key[1] is not None:
                levels_all.add(key[1])
    res = {'pass': 0, 'pass_alg': 0, 'pass_inert': 0, 'levels': {}, 'level_rm1': 0}
    for L in sorted(levels_all):
        for alg in (False, True, 'inert'):
            # DP over primes: state (prod eps_D, prod eps_c) -> count
            st = {(1, 1): 1}
            for ti, ts in loc:
                new = {}
                for (eD, ec), v in st.items():
                    for tab, sD in ((ti, -1), (ts, 1)):
                        if alg == 'inert' and sD == 1:
                            continue              # all-inert part (every (D/p) = -1)
                        for (epsc, lev, bz), cnt in tab.items():
                            if lev != L or (alg is True and bz):
                                continue
                            k2 = (eD * sD, ec * epsc)
                            new[k2] = new.get(k2, 0) + v * cnt
                st = new
            val = st.get((-1, 1), 0)
            if L > r - 2:
                if alg is False:
                    res['level_rm1'] += val
                continue
            if alg == 'inert':
                res['pass_inert'] += val
            elif alg:
                res['pass_alg'] += val
            else:
                res['pass'] += val
                res['levels'][L] = val
    # M(n) and M_alg(n)
    phi = reduce(lambda u, v: u * v, [p - 1 for p in primes])
    good = phi * phi // 4
    # check the good count by the local pattern formula
    st = {(1, 1): 1}
    for p in primes:
        pc = unit_pattern_counts(p, False)
        new = {}
        for (eD, ec), v in st.items():
            for (e1, e2), cnt in pc.items():
                k2 = (eD * e1, ec * e2)
                new[k2] = new.get(k2, 0) + v * cnt
        st = new
    assert st.get((-1, 1), 0) == good, "good-symbol count is not phi^2/4"
    res['M'] = n * n - 3 * phi * phi // 4 - 2 * phi - 1
    st = {(1, 1): 1}
    for p in primes:
        pc = unit_pattern_counts(p, True)
        new = {}
        for (eD, ec), v in st.items():
            for (e1, e2), cnt in pc.items():
                k2 = (eD * e1, ec * e2)
                new[k2] = new.get(k2, 0) + v * cnt
        st = new
    bad_alg = sum(v for k2, v in st.items() if k2 != (-1, 1))
    res['M_alg'] = (n - 1) ** 2 - bad_alg - phi
    res['good_alg'] = st.get((-1, 1), 0)
    res['n'] = n
    res['r'] = r
    return res


# ------------------------------------------------------------------ F_{p^2} arithmetic for constructions

def nonresidue(p, rng):
    while True:
        a = rng.randrange(2, p)
        if pow(a, (p - 1) // 2, p) == p - 1:
            return a


def f2mul(u, v, p, nu):
    return ((u[0] * v[0] + nu * u[1] * v[1]) % p, (u[0] * v[1] + u[1] * v[0]) % p)


def f2pow(u, e, p, nu):
    r = (1, 0)
    for bit in bin(e)[2:]:
        r = f2mul(r, r, p, nu)
        if bit == '1':
            r = f2mul(r, u, p, nu)
    return r


def elem_exact_order_f2(p, nu, d, rng):
    """Random element of exact order d in F_{p^2}^* (d | p^2 - 1)."""
    N = p * p - 1
    assert N % d == 0
    pd = list(factorint(d))
    while True:
        u = (rng.randrange(p), rng.randrange(p))
        if u == (0, 0):
            continue
        x = f2pow(u, N // d, p, nu)
        if all(f2pow(x, d // l, p, nu) != (1, 0) for l in pd):
            return x


def elem_exact_order_fp(p, d, rng):
    pd = list(factorint(d))
    while True:
        u = rng.randrange(1, p)
        x = pow(u, (p - 1) // d, p)
        if all(pow(x, d // l, p) != 1 for l in pd):
            return x


def crt(residues, moduli):
    n = reduce(lambda u, v: u * v, moduli)
    x = 0
    for a, m in zip(residues, moduli):
        Mi = n // m
        x += a * Mi * pow(Mi, -1, m)
    return x % n


def _factor_small(G):
    """Factor G with sympy; refuse numbers that are large and not smooth (returns None)."""
    if G.bit_length() <= 90:
        return factorint(G)
    f = factorint(G, limit=10 ** 6)
    rest = 1
    for q, e in f.items():
        if q > 10 ** 6 and not isprime(q):
            return None
    return f


def _ndiv(f):
    r = 1
    for e in f.values():
        r *= e + 1
    return r


def local_options(n, p):
    """Local elements at p that pass S3 and S4 for this n (S1, S2 aside).
    Returns a list of (kind, order, eps_c, level), kind 'inert' or 'split'.
    inert: order d with d | p^2-1, d not | p-1, d | n-p (S4), d | (n+1)(p-1)/2 (S3)
    split: alpha of order d, beta = alpha^n; d | (n^2-1)/2 (S4 and S3), d not | n-1 (alpha != beta)."""
    r = v2(n * n - 1)
    s = (n * n - 1) >> r
    out = []
    h = (n + 1) // 2
    G = math.gcd(math.gcd(p * p - 1, n - p), h * (p - 1))
    fG = _factor_small(G)
    if fG is not None and _ndiv(fG) > 200000:
        fG = None                         # too many divisors to list (constructions only)
    if fG is not None:
        for d in divisors(fG):
            if (p - 1) % d == 0:
                continue
            epsc = 1 if ((p * p - 1) // 2) % d == 0 else -1
            out.append(('inert', d, epsc, level_of_order(d // math.gcd(d, s))))
    G = math.gcd(p - 1, (n * n - 1) // 2)
    fG = _factor_small(G)
    if fG is not None and _ndiv(fG) > 200000:
        fG = None
    if fG is not None:
        for d in divisors(fG):
            if (n - 1) % d == 0:
                continue
            out.append(('split', d, 1, level_of_order(d // math.gcd(d, s))))
    return out


def construct(primes, want, rng, level=None, tries=300):
    """Build (n, b, c) for squarefree n = prod(primes) with outcome want in {'pass', 'fail4', 'fail5'}.
    pass : every prime passes S3 and S4 locally, all local levels equal (given or random level)
    fail4: a pass construction with the local element at one prime scaled by u in F_p^* with
           u^(n-1) != 1 (keeps both symbols and S3, breaks S4 there)
    fail5: S3 and S4 at every prime, local levels not all equal
    Returns None if the local options do not allow it."""
    n = reduce(lambda u, v: u * v, primes)
    r = v2(n * n - 1)
    opts = {p: local_options(n, p) for p in primes}
    if not all(opts[p] for p in primes):
        return None
    for _ in range(tries):
        choice = []
        if want in ('pass', 'fail4'):
            levs = set.intersection(*[set(o[3] for o in opts[p] if o[3] is not None and o[3] <= r - 2)
                                      for p in primes])
            if level is not None:
                levs &= {level}
            if not levs:
                return None
            L = rng.choice(sorted(levs))
            for p in primes:
                choice.append(rng.choice([o for o in opts[p] if o[3] == L]))
        else:
            for p in primes:
                choice.append(rng.choice(opts[p]))
            levs = [o[3] for o in choice]
            if len(set(levs)) == 1 and levs[0] is not None and levs[0] <= r - 2:
                continue
        if sum(1 for o in choice if o[0] == 'inert') % 2 == 0:
            continue
        if reduce(lambda u, v: u * v, [o[2] for o in choice]) != 1:
            continue
        scale_at = rng.randrange(len(primes)) if want == 'fail4' else None
        bs, cs = [], []
        okscale = True
        for i, (p, (kind, d, epsc, lev)) in enumerate(zip(primes, choice)):
            u = 1
            if i == scale_at:
                for _t in range(50):
                    u = rng.randrange(2, p)
                    if pow(u, n - 1, p) != 1:
                        break
                else:
                    okscale = False
            if kind == 'inert':
                nu = nonresidue(p, rng)
                x = elem_exact_order_f2(p, nu, d, rng)
                x = (x[0] * u % p, x[1] * u % p)
                bs.append(2 * x[0] % p)
                cs.append((-(x[0] * x[0] - nu * x[1] * x[1])) % p)
            else:
                al = elem_exact_order_fp(p, d, rng)
                be = pow(al, n, p)
                al, be = al * u % p, be * u % p
                bs.append((al + be) % p)
                cs.append((-al * be) % p)
        if not okscale:
            continue
        b = crt(bs, primes)
        c = crt(cs, primes)
        if b == 0 or c == 0 or math.gcd(b, n) != 1:
            continue
        return n, b, c
    return None
