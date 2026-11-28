#!/usr/bin/env python3
"""naive_check.py - fully naive reference for brute.c, plus set-level checks.

Part 1 (--lines LO HI): prints, for every odd composite N in [LO, HI), the same
line as brute.c, but computed with pow(a, e, N) for every unit separately, the
gcd for unit detection and an independent Jacobi routine (Euler's criterion
prime by prime, from trial-division factorisation).  Used to validate brute.c.

Part 2 (--cosets HI [N ...]): for every odd composite N < HI and the extra N
given (parts (a), (b) for the non-square N = 1 (mod 4) among them), checks by
explicit set computations that
  (a) E1 = {a : a^((N-1)/2) = -1} lies in {Jacobi = -1} and, if non-empty, is a
      single coset of a subgroup (closed under x*y^-1*w);
  (b) for every level k = 2..s and EVERY anchor z1, the accepting set
      E(z1) = {a : J(a) = -1, a^((N-1)/2^k) in {z1^i, i odd}} lies in {J = -1},
      is a single coset of a subgroup, and has the same size for all anchors;
  (c) the strong liars lie in H = {a : a^(2^(t-1) d) = +-1}, H is a subgroup,
      and [G:H] >= 4 unless N = 9 (t = min v2(p-1)).
"""
import sys
from math import gcd

KCAP = 10


def factor(n):
    f, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def jacobi_naive(a, fac):
    """Jacobi symbol (a/N) from the factorisation of N, by Euler's criterion."""
    j = 1
    for p, e in fac.items():
        if a % p == 0:
            return 0
        leg = pow(a, (p - 1) // 2, p)
        if leg == p - 1 and e % 2 == 1:
            j = -j
    return j


def line(N, fac):
    s = ((N - 1) & -(N - 1)).bit_length() - 1
    d = (N - 1) >> s
    units = [a for a in range(1, N) if gcd(a, N) == 1]
    jac = {a: jacobi_naive(a, fac) for a in units}
    phi = len(units)
    L = M = F = Fp = 0
    passers = []
    for a in units:
        if jac[a] < 0:
            M += 1
        liar = pow(a, d, N) == 1 or any(pow(a, d << j, N) == N - 1 for j in range(s))
        L += liar
        if pow(a, (N - 1) // 2, N) == N - 1:
            if jac[a] < 0:
                F += 1
                passers.append(a)
            else:
                Fp += 1
    out = f"{N} {s} {phi} {L} {M} {F} {Fp}"
    if F > 0 and s >= 2:
        for k in range(min(s, KCAP), 1, -1):
            e = (N - 1) >> k
            cnt = {}
            for a in units:
                if jac[a] < 0:
                    z = pow(a, e, N)
                    cnt[z] = cnt.get(z, 0) + 1
            anchors = sorted({pow(a, e, N) for a in passers})
            cs, W, S2, S3, S4 = [], 0, 0, 0, 0
            for z in anchors:
                c = sum(cnt.get(pow(z, i, N), 0) for i in range(1, 1 << k, 2))
                w = cnt[z]
                cs.append(c)
                W += w
                S2 += w * c
                S3 += w * c * c
                S4 += w * c ** 3
            out += f" | {k} {len(anchors)} {W} {min(cs)} {max(cs)} {S2} {S3} {S4}"
    return out


def is_coset(S, N):
    """S (a set of units) is a coset of a subgroup iff g^-1 S is closed under multiplication."""
    if not S:
        return True
    g = next(iter(S))
    ginv = pow(g, -1, N)
    K = {ginv * x % N for x in S}
    return all((x * y) % N in K for x in K for y in K)


def coset_checks(HI, extra=()):
    nN = nsets = 0
    for N in list(range(9, HI, 2)) + list(extra):
        fac = factor(N)
        if len(fac) == 1 and list(fac.values())[0] == 1:
            continue
        units = [a for a in range(1, N) if gcd(a, N) == 1]
        s = ((N - 1) & -(N - 1)).bit_length() - 1
        d = (N - 1) >> s
        # (c) strong liars inside H
        t = min(((p - 1) & -(p - 1)).bit_length() - 1 for p in fac)
        H = {a for a in units if pow(a, d << (t - 1), N) in (1, N - 1)}
        liars = {a for a in units
                 if pow(a, d, N) == 1 or any(pow(a, d << j, N) == N - 1 for j in range(s))}
        assert liars <= H, N
        assert is_coset(H, N) and 1 in H, N
        assert len(units) % len(H) == 0
        idx = len(units) // len(H)
        assert idx >= 4 or N == 9, (N, idx)
        if N % 4 == 3:
            assert liars == H, N          # for N = 3 (mod 4) the liars ARE the subgroup H
        r = int(round(N ** 0.5))
        if N % 4 != 1 or r * r == N:
            continue
        jac = {a: jacobi_naive(a, fac) for a in units}
        minus = {a for a in units if jac[a] < 0}
        assert 2 * len(minus) == len(units), N
        E1 = {a for a in units if pow(a, (N - 1) // 2, N) == N - 1}
        assert E1 <= minus, N                       # (a)
        assert is_coset(E1, N), N
        nN += 1
        if not E1:
            continue
        for k in range(2, s + 1):
            e = (N - 1) >> k
            z = {a: pow(a, e, N) for a in minus}
            sizes = set()
            for z1 in {z[a] for a in E1}:
                target = {pow(z1, i, N) for i in range(1, 1 << k, 2)}
                assert len(target) == 1 << (k - 1)
                E = {a for a in minus if z[a] in target}
                Eall = {a for a in units if pow(a, e, N) in target}
                assert E == Eall, (N, k, z1)        # (b) accepting set lies in J = -1
                assert is_coset(E, N), (N, k, z1)
                sizes.add(len(E))
                nsets += 1
            assert len(sizes) == 1, (N, k, sizes)
    print(f"coset checks passed: {nN} non-square composite N = 1 (mod 4) below {HI} (plus {list(extra)}), "
          f"{nsets} (N, k, anchor) accepting sets, all single cosets inside J = -1; "
          f"strong liars inside subgroup H of index >= 4 for every odd composite N != 9 examined")


if __name__ == "__main__":
    if sys.argv[1] == "--lines":
        lo, hi = int(sys.argv[2]), int(sys.argv[3])
        for N in range(lo | 1, hi, 2):
            if N < 9:
                continue
            fac = factor(N)
            if len(fac) == 1 and list(fac.values())[0] == 1:
                continue
            print(line(N, fac))
    elif sys.argv[1] == "--cosets":
        coset_checks(int(sys.argv[2]), [int(x) for x in sys.argv[3:]])
