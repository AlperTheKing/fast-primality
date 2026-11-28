#!/usr/bin/env python3
"""phi_exact.py - exact acceptance statistics for S7 / Phi_{2^k}, three ways.

All functions take the factorisation of an odd composite N as a list of
(p, e) pairs and return the same statistics as brute.c:

    s, phi, L, M, F, Fp, and for each level k = 2..min(s, kmax)
    (nanch, W, cmin, cmax, S2, S3, S4)

  struct_stats   counting solutions of linear congruences in the cyclic groups
                 (Z/p^e)^* = Z/n  (same method as structsweep.c, written again)
  crt_stats      CRT brute force: every unit modulo each prime power p^e is
                 enumerated and powered separately; the global counts follow
                 from the Chinese remainder theorem only (no primitive roots,
                 no gcd formulas; the exponent d is reduced modulo phi(p^e)
                 by Euler's theorem to keep the powers short).  Feasible when
                 the p^e are small.
  closed_form    the formulas of the notes: Monier's count, the index of H,
                 A = 2^(1-r)/D, C_k = 2^(k(1-r))/D.
"""
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod


def v2(n):
    return (n & -n).bit_length() - 1


def is_square(n):
    r = isqrt(n)
    return r * r == n


# ---------------------------------------------------------------- struct ----
def _sol(E, c, n):
    """#{k mod n : E k = c}, split by parity of k (n even)."""
    g = gcd(E % n, n)
    if c % g:
        return 0, 0
    if (n // g) & 1:
        return g // 2, g // 2
    return (0, g) if (c // g) & 1 else (g, 0)


def _count_jac(loc, E, c):
    P, Q = 1, 0
    for (p, e, n), ci in zip(loc, c):
        ev, od = _sol(E, ci, n)
        if e & 1:
            P, Q = P * ev + Q * od, P * od + Q * ev
        else:
            P, Q = P * (ev + od), Q * (ev + od)
    return P, Q


def struct_stats(fac, kmax=10):
    N = prod(p ** e for p, e in fac)
    loc = [(p, e, p ** (e - 1) * (p - 1)) for p, e in fac]
    r = len(loc)
    s = v2(N - 1)
    d = (N - 1) >> s
    half = [n // 2 for _, _, n in loc]
    zero = [0] * r
    st = {"N": N, "s": s, "phi": prod(n for _, _, n in loc)}
    st["M"] = _count_jac(loc, 0, zero)[1]
    L = sum(_count_jac(loc, d, zero))
    F = Fp = 0
    for j in range(s):
        pl, mi = _count_jac(loc, d << j, half)
        L += pl + mi
        if j == s - 1:
            F, Fp = mi, pl
    st.update(L=L, F=F, Fp=Fp, levels={})
    if F == 0 or s < 2:
        return st
    for k in range(min(s, kmax), 1, -1):
        E = (N - 1) >> k
        R = []
        for p, e, n in loc:
            g = gcd(E % n, n)
            R.append([(n >> k) * (2 * j + 1) for j in range(1 << (k - 1))
                      if n % (1 << k) == 0 and ((n >> k) * (2 * j + 1)) % g == 0])
        nanch = W = S2 = S3 = S4 = 0
        cs = []
        for c in product(*R):
            w = _count_jac(loc, E, c)[1]
            if w == 0:
                continue
            cc = sum(_count_jac(loc, E, [q * ci % n for ci, (_, _, n) in zip(c, loc)])[1]
                     for q in range(1, 1 << k, 2))
            nanch += 1
            W += w
            cs.append(cc)
            S2 += w * cc
            S3 += w * cc ** 2
            S4 += w * cc ** 3
        st["levels"][k] = (nanch, W, min(cs, default=0), max(cs, default=0), S2, S3, S4)
    return st


# ------------------------------------------------------------- CRT brute ----
def crt_stats(fac, kmax=10):
    N = prod(p ** e for p, e in fac)
    s = v2(N - 1)
    d = (N - 1) >> s
    kk = list(range(min(s, kmax), 1, -1)) if s >= 2 else []
    local = []          # per prime power: tallies
    for p, e in fac:
        q = p ** e
        one = 0
        minus = [0] * s                          # #{a : a^(2^j d) = -1 mod q}
        fr = {1: 0, -1: 0}                       # first round, by local sign leg^e
        sign = {1: 0, -1: 0}
        hk = {k: {} for k in kk}                 # (z mod q, local sign) -> count
        dq = d % (q // p * (p - 1))               # Euler: a^phi(q) = 1, so a^d = a^(d mod phi(q))
        for a in range(1, q):
            if a % p == 0:
                continue
            leg = 1 if pow(a, (p - 1) // 2, p) == 1 else -1
            sg = leg if e & 1 else 1
            sign[sg] += 1
            x = pow(a, dq, q)
            if x == 1:
                one += 1
            chain = [x]
            for j in range(1, s):
                chain.append(chain[-1] * chain[-1] % q)
            for j in range(s):
                if chain[j] == q - 1:
                    minus[j] += 1
            if chain[s - 1] == q - 1:
                fr[sg] += 1
            for k in kk:
                key = (chain[s - k], sg)
                hk[k][key] = hk[k].get(key, 0) + 1
        local.append((q, one, minus, fr, sign, hk))

    def combine(pairs):
        """pairs: per factor (count with sign +1, count with sign -1) -> global (plus, minus)."""
        P, Q = 1, 0
        for a, b in pairs:
            P, Q = P * a + Q * b, P * b + Q * a
        return P, Q

    st = {"N": N, "s": s, "phi": prod(sum(l[4].values()) for l in local)}
    st["M"] = combine([(l[4][1], l[4][-1]) for l in local])[1]
    st["L"] = prod(l[1] for l in local) + sum(prod(l[2][j] for l in local) for j in range(s))
    Fp, F = combine([(l[3][1], l[3][-1]) for l in local])
    st.update(F=F, Fp=Fp, levels={})
    if F == 0 or s < 2:
        return st
    for k in kk:
        roots = []
        for q, _, _, _, _, hk in local:
            zs = sorted({z for (z, _) in hk[k] if pow(z, 1 << (k - 1), q) == q - 1})
            roots.append(zs)
        nanch = W = S2 = S3 = S4 = 0
        cs = []
        for zc in product(*roots):
            def cnt(zz):
                return combine([(l[5][k].get((z, 1), 0), l[5][k].get((z, -1), 0))
                                for z, l in zip(zz, local)])[1]
            w = cnt(zc)
            if w == 0:
                continue
            cc = sum(cnt([pow(z, i, l[0]) for z, l in zip(zc, local)]) for i in range(1, 1 << k, 2))
            nanch += 1
            W += w
            cs.append(cc)
            S2 += w * cc
            S3 += w * cc ** 2
            S4 += w * cc ** 3
        st["levels"][k] = (nanch, W, min(cs, default=0), max(cs, default=0), S2, S3, S4)
    return st


# ----------------------------------------------------------- closed form ----
def closed_form(fac):
    """Returns dict with L (Monier), idx = [G:H], D (or None), A, and C(k)."""
    N = prod(p ** e for p, e in fac)
    r = len(fac)
    s = v2(N - 1)
    d = (N - 1) >> s
    t = [v2(p - 1) for p, _ in fac]
    u = [(p - 1) >> ti for (p, _), ti in zip(fac, t)]
    g = [gcd(d, ui) for ui in u]
    tmin = min(t)
    L = (1 + (2 ** (r * tmin) - 1) // (2 ** r - 1)) * prod(g)
    idx = 2 ** (r - 1) * prod(2 ** (ti - tmin) * p ** (e - 1) * ui // gi
                              for (p, e), ti, ui, gi in zip(fac, t, u, g))
    out = {"N": N, "r": r, "s": s, "t": t, "L": L, "idx": idx, "D": None, "A": Fraction(0)}
    if all(ti >= s for ti in t):
        D = prod(p ** (e - 1) * 2 ** (ti - s) * ui // gi
                 for (p, e), ti, ui, gi in zip(fac, t, u, g))
        out["D"] = D
        out["A"] = Fraction(1, 2 ** (r - 1) * D)
    return out


def C_level(cf, k):
    """later-round conditional acceptance at level k (0 if the first round cannot pass)."""
    if cf["D"] is None:
        return Fraction(0)
    return Fraction(1, 2 ** (k * (cf["r"] - 1)) * cf["D"])


def accept_prob(st, k, m):
    """exact acceptance probability of the m-round level-k anchored test from tallies."""
    if st["F"] == 0:
        return Fraction(0)
    S = st["levels"][k][{2: 4, 3: 5, 4: 6}[m]]
    return Fraction(S, st["M"] ** m)


def fmt_line(st):
    out = f'{st["N"]} {st["s"]} {st["phi"]} {st["L"]} {st["M"]} {st["F"]} {st["Fp"]}'
    for k in sorted(st["levels"], reverse=True):
        out += " | " + " ".join(str(x) for x in (k,) + st["levels"][k])
    return out


def factorize(n):
    f, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            f.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        f.append((n, 1))
    return f


if __name__ == "__main__":
    # self-test against the brute-force file given on the command line
    import sys
    bad = n = 0
    for ln in open(sys.argv[1]):
        N = int(ln.split()[0])
        if len(sys.argv) > 2 and N % int(sys.argv[2]) != 1:
            continue                      # optional thinning: only N = 1 (mod argv[2])
        fac = factorize(N)
        a = fmt_line(struct_stats(fac))
        b = fmt_line(crt_stats(fac)) if N < 60000 else a
        n += 1
        if a != ln.strip() or b != ln.strip():
            bad += 1
            print("MISMATCH", ln.strip(), "|| struct:", a, "|| crt:", b)
    print(f"phi_exact self-test: {n} lines compared, {bad} mismatches")
