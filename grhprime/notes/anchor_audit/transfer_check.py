#!/usr/bin/env python3
"""transfer_check.py - numerical checks of the transfer from uniform bases to a
law mu with |E_mu chi| <= delta for every nonprincipal character chi mod N.

Not a proof (the proofs are in anchor_audit.md); it checks, on small moduli
with the full character table, that
  (i)  mu(H) <= 1/h + (1 - 1/h) delta          for the subgroup H of the S7 proof,
  (ii) mu(E | J = -1) <= f(x) = x + 2(1-x) delta/(1-delta)
       for the first-round set and for EVERY anchor's later-round set
       (levels k = 2..s), where x is the uniform conditional mass,
for many random laws mu (delta := the actual maximal bias of mu), and that both
bounds are ATTAINED by explicit extremal laws, so neither can be improved from
the hypothesis alone.  It then evaluates the numerical bounds quoted in the
notes and in SPEC.md with exact rational arithmetic.
"""
import random
from fractions import Fraction
from math import gcd

import numpy as np

from phi_exact import factorize, v2


def group(N):
    """units, and the character table chars[j][i] = chi_j(units[i])."""
    fac = factorize(N)
    units = [a for a in range(1, N) if gcd(a, N) == 1]
    logs = []                                   # per prime power: (order n, dict a mod q -> log)
    for p, e in fac:
        q = p ** e
        n = q // p * (p - 1)
        g = next(g for g in range(2, q) if g % p and
                 all(pow(g, n // l, q) != 1 for l, _ in factorize(n)))
        table, x = {}, 1
        for k in range(n):
            table[x] = k
            x = x * g % q
        logs.append((q, n, table))
    idx = [[t[a % q] for (q, n, t) in logs] for a in units]
    orders = [n for (_, n, _) in logs]
    # all characters: chi_c(a) = exp(2 pi i sum_j c_j k_j(a) / n_j); row 0 is the principal one
    K = np.array(idx, dtype=np.float64)                      # |G| x (number of prime powers)
    phase = np.zeros((1, len(units)))
    for j, n in enumerate(orders):
        phase = (phase[:, None, :] + np.arange(n)[None, :, None] * K[:, j][None, None, :] / n
                 ).reshape(-1, len(units))
    chars = np.exp(2j * np.pi * phase)
    assert chars.shape == (len(units), len(units)) and np.allclose(chars[0], 1)
    return fac, units, chars


def jacobi(a, n):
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


def bias(mu, chars):
    """max over nonprincipal chi of |E_mu chi|  (chars[0] is principal)."""
    return float(np.max(np.abs(chars[1:] @ np.asarray(mu, dtype=np.float64))))


def f(x, delta):
    return x + 2 * (1 - x) * delta / (1 - delta)


def check_modulus(N, trials, rng):
    fac, units, chars = group(N)
    G = len(units)
    pos = {a: i for i, a in enumerate(units)}
    s = v2(N - 1)
    d = (N - 1) >> s
    t = min(v2(p - 1) for p, _ in fac)
    H = [a for a in units if pow(a, d << (t - 1), N) in (1, N - 1)]
    h = G // len(H)
    J = [jacobi(a, N) for a in units]
    minus = [a for a, j in zip(units, J) if j < 0]
    sets = []                                   # (label, list of elements) inside J = -1
    E1 = [a for a in units if pow(a, (N - 1) // 2, N) == N - 1]
    if N % 4 == 1 and minus and E1:
        sets.append(("first round", E1))
        for k in range(2, s + 1):
            e = (N - 1) >> k
            for z1 in sorted({pow(a, e, N) for a in E1}):
                tgt = {pow(z1, i, N) for i in range(1, 1 << k, 2)}
                sets.append((f"level {k} anchor {z1}", [a for a in minus if pow(a, e, N) in tgt]))
    worst_i = worst_ii = -1.0
    for _ in range(trials):
        kind = rng.randrange(4)
        if kind == 0:
            w = [rng.random() for _ in units]
        elif kind == 1:
            w = [rng.random() ** 8 for _ in units]
        elif kind == 2:                           # tilted towards H
            w = [1 + 3 * rng.random() * (a in set(H)) for a in units]
        else:                                     # tilted towards one accepting set
            S = set(rng.choice(sets)[1]) if sets else set(H)
            w = [1 + 2 * rng.random() * (a in S) + 0.2 * rng.random() for a in units]
        tot = sum(w)
        mu = [x / tot for x in w]
        delta = bias(mu, chars)
        muH = sum(mu[pos[a]] for a in H)
        worst_i = max(worst_i, muH - (1 / h + (1 - 1 / h) * delta))
        mminus = sum(mu[pos[a]] for a in minus)
        for _, E in sets:
            x = len(E) / len(minus)
            cond = sum(mu[pos[a]] for a in E) / mminus
            worst_ii = max(worst_ii, cond - f(x, delta))
    # extremal laws
    delta = 0.01
    muH = [(1 - delta + delta * h * (a in set(H))) / G for a in units]
    ext_i = (sum(muH[pos[a]] for a in H), 1 / h + (1 - 1 / h) * delta, bias(muH, chars), sum(muH))
    ext_ii = []
    for label, E in sets[:1] + sets[-1:]:
        m = G // len(E)
        Es = set(E)
        mu = [(1 - delta + 2 * delta * j + delta * m * (a in Es)) / G for a, j in zip(units, J)]
        assert min(mu) >= 0 and abs(sum(mu) - 1) < 1e-12
        cond = sum(mu[pos[a]] for a in E) / sum(mu[pos[a]] for a in minus)
        ext_ii.append((label, cond, f(len(E) / len(minus), delta), bias(mu, chars)))
    return h, len(sets), worst_i, worst_ii, ext_i, ext_ii


def main():
    rng = random.Random(20261127)
    print("random laws: max over trials of (lhs - rhs); must be <= 0 up to rounding")
    for N in (15, 21, 65, 85, 91, 221, 325, 451, 561, 697, 1105, 1649, 1885):
        h, ns, wi, wii, ei, eii = check_modulus(N, 300, rng)
        tii = f"{wii:+.3e}" if ns else "n/a (first round cannot pass)"
        print(f"N={N:5d}  [G:H]={h:3d}  accepting sets={ns:3d}  (i) {wi:+.3e}  (ii) {tii}")
        assert wi < 1e-9 and wii < 1e-9
        print(f"          extremal (i): mu(H)={ei[0]:.12f} bound={ei[1]:.12f} bias={ei[2]:.12f}")
        assert abs(ei[0] - ei[1]) < 1e-9 and abs(ei[2] - 0.01) < 1e-9
        for label, cond, bound, b in eii:
            print(f"          extremal (ii) [{label}]: mu(E|J=-1)={cond:.12f} f(x)={bound:.12f} bias={b:.12f}")
            assert abs(cond - bound) < 1e-9 and abs(b - 0.01) < 1e-9

    print("\nnumerical bounds (exact rational arithmetic, printed to 12 significant digits)")
    Fr = Fraction
    def ff(x, dl):
        return x + 2 * (1 - x) * dl / (1 - dl)
    for name, dl in (("delta = 0", Fr(0)), ("delta = 4e-4 (SPEC)", Fr(4, 10000)),
                     ("delta = 0.000807", Fr(807, 1000000)), ("delta = 0.005", Fr(5, 1000))):
        q, o = Fr(1, 4), Fr(1, 16)
        rows = [
            ("S7   (1/4 + delta)^7", (q + dl) ** 7),
            ("S7   (1/4 + 3 delta/4)^7", (q + Fr(3, 4) * dl) ** 7),
            ("Phi4 f(1/4) f(1/16)^3", ff(q, dl) * ff(o, dl) ** 3),
            ("Phi4 r=2: f(1/8) f(1/16)^3", ff(Fr(1, 8), dl) * ff(o, dl) ** 3),
            ("Phi8 f(1/25)^3            [phantom class]", ff(Fr(1, 25), dl) ** 3),
            ("Phi8 f(1/10) f(1/40)^2    [phantom class]", ff(Fr(1, 10), dl) * ff(Fr(1, 40), dl) ** 2),
            ("Phi8 r=2 true: f(1/12) f(1/48)^2", ff(Fr(1, 12), dl) * ff(Fr(1, 48), dl) ** 2),
            ("Phi8 r>=3: f(1/4) f(1/64)^2", ff(q, dl) * ff(Fr(1, 64), dl) ** 2),
        ]
        print(name)
        for label, val in rows:
            print(f"    {label:45s} {float(val):.11e}")
    print(f"\n0.251^7 = {0.251 ** 7:.6e};  4^-7 = {4.0 ** -7:.10e};  4^-6 = {4.0 ** -6:.10e}")

    # which class of Corollaries 3.3 / 3.4 gives the maximum of f(A) f(.)^(m-1)?
    rows8 = [(Fr(1, 4), Fr(1, 64)), (Fr(1, 12), Fr(1, 48)), (Fr(1, 34), Fr(1, 136)),
             (Fr(1, 289), Fr(1, 289)), (Fr(1, 8), Fr(1, 512))]
    rows4 = [(Fr(1, 4), Fr(1, 16)), (Fr(1, 8), Fr(1, 16)), (Fr(1, 10), Fr(1, 20)),
             (Fr(1, 25), Fr(1, 25)), (Fr(1, 8), Fr(1, 64))]
    ok8 = ok4 = True
    for i in range(1001):
        dl = Fr(i, 100000)
        v8 = [ff(a, dl) * ff(c, dl) ** 2 for a, c in rows8]
        v4 = [ff(a, dl) * ff(b, dl) ** 3 for a, b in rows4]
        ok8 &= v8[0] == max(v8)
        ok4 &= v4[0] == max(v4)
    print(f"for delta = i/100000, 0 <= i <= 1000: the class r >= 3 gives the maximum for Phi8: {ok8}; for Phi4: {ok4}")
    # a 3-prime Carmichael number above 2^64 with bases uniform on [2, N-2]
    ps = (18671, 728131, 1359493391)
    N, phi = ps[0] * ps[1] * ps[2], (ps[0] - 1) * (ps[1] - 1) * (ps[2] - 1)
    r = Fr(phi // 4 - 2, N - 3)
    print(f"N0 = {N}: one round with a uniform base in [2, N-2] passes with probability "
          f"{float(r):.12f}; (4 r)^7 = 1 - {1 - float((4 * r) ** 7):.3e}")


if __name__ == "__main__":
    main()
