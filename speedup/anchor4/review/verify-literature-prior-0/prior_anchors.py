#!/usr/bin/env python3
"""Numeric check of two published start-up procedures against the anchor definition of PROOF.md section 2.

  Seysen, ePrint 2005/462, Algorithm MR2 (pp. 5-6): eighth root eps in R(n,c) from base 2 or base c.
  Mueller, J. Cryptology 16 (2003), section 2.1 step 0 and MR3 step 1: r3 = (+-3)^((n+1)/4), xi3 = (-1+r3)/2.

Neither procedure uses a random ring element.  For every n in a range the script checks that
whenever the published start-up does not answer "composite", its output is an anchor in the
sense of PROOF.md section 2 (exact order modulo every prime factor), for primes and composites.
It also compares Mueller's xi3 with A4's own level-one anchor at q = 3 (base a = least prime
non-residue) on primes n = 7 mod 12.

usage: python3 prior_anchors.py [LIMIT]      (default 400000; a few seconds)
"""
import sys
from math import gcd, isqrt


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


def factor(n):
    f = []
    p = 2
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


# ---- arithmetic in R(n,c) = Z_n[x]/(x^2-c); element (a, b) = a*x + b as in Seysen's Definition 1
def rmul(u, v, n, c):
    return ((u[0] * v[1] + u[1] * v[0]) % n, (u[1] * v[1] + c * u[0] * v[0]) % n)


def rpow(u, e, n, c):
    r = (0, 1)
    while e:
        if e & 1:
            r = rmul(r, u, n, c)
        u = rmul(u, u, n, c)
        e >>= 1
    return r


def seysen_mr2(n):
    """Algorithm MR2.  Returns None ("composite") or (c, eps).  Deterministic: in case
    n = 1 mod 8 the least c with (c/n) = -1 is taken (the paper allows any small c)."""
    if n % 4 == 3:
        al = pow(2, (n - 3) // 4, n)
        if (2 * al * al) % n not in (1, n - 1):
            return None
        return (-1, (al, al))
    if n % 8 == 5:
        al = pow(2, (n - 1) // 4, n)
        if (al * al) % n != n - 1:
            return None
        return (2, ((1 + al) * pow(2, -1, n) % n, 0))
    if isqrt(n) ** 2 == n:
        return None
    c = 3
    while jacobi(c, n) != -1:
        if jacobi(c, n) == 0 and c % n:
            return None
        c += 1
    al = pow(c, (n - 1) // 8, n)
    if pow(al, 4, n) != n - 1:
        return None
    return (c, (0, al))


def mueller_pre(n):
    """Section 2.1 step 0 for n = 3 mod 4, gcd(n,6) = 1 (trial division left out on purpose so that
    composites reach the algebra).  Returns None ("composite") or (sign, r3) with r3^2 = sign*3."""
    assert n % 4 == 3 and n % 3
    sign = 3 if n % 3 == 2 else -3
    r3 = pow(sign, (n + 1) // 4, n)
    if (r3 * r3 - sign) % n:
        return None
    return (sign, r3)


def main():
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 400000
    st = dict(mr2_out=0, mr2_out_comp=0, mr2_bad=0, mu_out=0, mu_out_comp=0, mu_bad=0,
              xi_prime=0, xi_same_group=0, a4_dropped=0)
    for n in range(5, limit, 2):
        if n % 3 == 0:
            continue
        fac = factor(n)
        prime = len(fac) == 1 and fac[0][1] == 1
        # --- Seysen MR2: eps^4 = -1, hence order exactly 8 modulo every prime factor
        out = seysen_mr2(n)
        if out is not None:
            c, eps = out
            st["mr2_out"] += 1
            st["mr2_out_comp"] += 0 if prime else 1
            ok = rpow(eps, 4, n, c) == (0, n - 1) and jacobi(c, n) == -1
            for p, _ in fac:
                e4 = rpow((eps[0] % p, eps[1] % p), 4, p, c % p)
                ok = ok and e4 == (0, p - 1)          # order 8 exactly modulo p
            if not ok:
                st["mr2_bad"] += 1
                print("MR2 output is not an anchor:", n, c, eps)
        # --- Mueller precomputation, n = 7 mod 12: xi3 is a scalar anchor at q = 3, level one
        if n % 12 == 7:
            out = mueller_pre(n)
            if out is not None:
                _, r3 = out
                xi = (r3 - 1) * pow(2, -1, n) % n
                st["mu_out"] += 1
                st["mu_out_comp"] += 0 if prime else 1
                ok = pow(xi, 3, n) == 1 and gcd(xi - 1, n) == 1      # PROOF.md section 2
                for p, _ in fac:
                    ok = ok and xi % p != 1 and pow(xi, 3, p) == 1   # order 3 exactly modulo p
                if not ok:
                    st["mu_bad"] += 1
                    print("Mueller xi3 is not an anchor:", n, xi)
                if prime:
                    a = 2
                    while jacobi(a, n) != -1 or len(factor(a)) != 1:
                        a += 1
                    x = pow(a, (n - 1) // 3, n)      # A4 step 3 at q = 3: g^(3^(v-1)) for base a
                    st["xi_prime"] += 1
                    if x == 1:
                        st["a4_dropped"] += 1        # A4 drops q = 3; Mueller still has xi3
                    elif x in (xi, xi * xi % n):
                        st["xi_same_group"] += 1
                    else:
                        print("different groups on a prime (impossible):", n)
    print("range: odd n < %d, gcd(n,6) = 1" % limit)
    print("Seysen MR2 gave (c, eps): %d inputs, %d of them composite; outputs that are not anchors of order 8: %d"
          % (st["mr2_out"], st["mr2_out_comp"], st["mr2_bad"]))
    print("Mueller step 0 gave r3 (n = 7 mod 12): %d inputs, %d of them composite; xi3 not an anchor of order 3: %d"
          % (st["mu_out"], st["mu_out_comp"], st["mu_bad"]))
    print("primes n = 7 mod 12: %d; A4 base a gives the same group <xi3>: %d; A4 base a gives 1 (anchor dropped): %d"
          % (st["xi_prime"], st["xi_same_group"], st["a4_dropped"]))


if __name__ == "__main__":
    main()
