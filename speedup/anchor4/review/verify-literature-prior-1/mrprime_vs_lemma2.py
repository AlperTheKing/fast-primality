#!/usr/bin/env python3
"""Reviewer's check (verify-literature-prior-1).

Damgard-Frandsen describe a Miller-Rabin variant (called MR' in BRICS RS-03-9, section 5.1; same text without the
name in J. Cryptology 19 (2006) p. 500):
  first iteration : z with Jacobi (z/n) = -1, check z^((n-1)/2) = -1   [certifies 2^u | p-1 for every p | n]
  later iterations: random z in Z_n^*, check z^((n-1)/2) = +-1          [one power, tested order 2 < 2^u]
  stated error    : <= 2^(1-omega) per iteration.
A4 (PROOF.md, steps 2-3 and 6) with Q_- = {2} and tested level kappa_2 = 1:
  fixed chain     : a = least prime with (a/n) = -1, reject unless a^((n-1)/2) = -1 (anchor at 2, order 2^v)
  scalar round    : b uniform in [1, n-1], accept iff b^((n-1)/2) in <h_2>, h_2 = g^(2^(v-1)) = -1
  Lemma 2         : #accepted = d^(1-omega) |L| with d = 2.

Part 1 enumerates both tests for every odd composite non-square n < N1 and compares the accepted sets and counts.
Part 2 does the same for the single-power test at any prime q | n-1 and any level kappa <= v (the technique that
Damgard-Frandsen say "can also be applied to the ordinary MR test"), against the count q^(kappa(1-omega)) |L|.
"""
import sys
from math import gcd, isqrt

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

def val(q, m):
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v

def main():
    N1 = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
    N2 = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    small_primes = [p for p in range(2, 200) if all(p % r for r in range(2, isqrt(p) + 1))]

    # ---- Part 1: MR' (Damgard-Frandsen) versus A4 scalar round with sa = 2^1
    cases = anchored = df_first_possible = mismatch = bound_viol = eq_viol = 0
    below_full = df_below_full = df_eq_viol = 0
    for n in range(9, N1, 2):
        f = factor(n)
        if len(f) == 1 and sum(f.values()) == 1:
            continue                      # prime
        if isqrt(n) ** 2 == n:
            continue                      # perfect square (A4 rejects, no Jacobi -1 exists)
        cases += 1
        omega = len(f)
        u = val(2, n - 1)
        half = (n - 1) // 2
        Lsize = 1
        for p in f:
            Lsize *= gcd(n - 1, p - 1)
        phi = 1
        for p, e in f.items():
            phi *= p ** (e - 1) * (p - 1)
        pw = [pow(z, half, n) for z in range(n)]
        # DF first iteration: is there z with (z/n) = -1 and z^((n-1)/2) = -1 ?
        df_first = any(pw[z] == n - 1 and jacobi(z, n) == -1 for z in range(1, n))
        # DF later iterations: units with z^((n-1)/2) = +-1
        S_df = {z for z in range(1, n) if gcd(z, n) == 1 and pw[z] in (1, n - 1)}
        # A4: anchor at 2 from the least prime a with (a/n) = -1
        a = next(p for p in small_primes if jacobi(p, n) == -1)
        a4_anchor = (pw[a % n] == n - 1)
        if df_first:
            df_first_possible += 1
            if u > 1:
                df_below_full += 1
            if len(S_df) * 2 ** (omega - 1) > phi:
                bound_viol += 1           # DF: error <= 2^(1-omega)
            # any z of the DF first iteration gives an A4 anchor g = z^((n-1)/2^u) with g^(2^(u-1)) = -1,
            # so Lemma 2 (d = 2) must give the exact size of the DF later-iteration set
            if len(S_df) * 2 ** (omega - 1) != Lsize:
                df_eq_viol += 1
        if a4_anchor:
            anchored += 1
            if u > 1:
                below_full += 1           # tested order 2 is below the full power 2^u
            h2 = n - 1                    # g^(2^(v-1)) with g = a^((n-1)/2^v)
            assert pow(pow(a, (n - 1) >> u, n), 1 << (u - 1), n) == h2
            S_a4 = {b for b in range(1, n) if pw[b] in (1, h2)}
            if S_a4 != S_df:
                mismatch += 1
            if len(S_a4) * 2 ** (omega - 1) != Lsize:
                eq_viol += 1              # Lemma 2 with d = 2
            assert df_first               # A4's anchor is one admissible DF first iteration
    print(f"part 1: odd composite non-squares n < {N1}: {cases}")
    print(f"  DF first iteration can pass (some z) for {df_first_possible} ({df_below_full} with 2^u > 2,"
          f" i.e. tested order 2 below the full power)")
    print(f"    size of DF later-iteration set != 2^(1-omega)|L| (Lemma 2 with d=2): {df_eq_viol};"
          f"  DF bound 2^(1-omega)phi(n) violated: {bound_viol}")
    print(f"  A4 anchor at 2 from the least prime a exists for {anchored} ({below_full} with 2^u > 2)")
    print(f"    accepted set of A4 scalar round (sa=2^1) != DF later-iteration set: {mismatch};"
          f"  count != 2^(1-omega)|L|: {eq_viol}")

    # ---- Part 2: single power at a reduced level for any prime q | n-1 (needs q^v | p-1 for all p | n)
    tuples = viol = reduced = 0
    for n in range(9, N2, 2):
        f = factor(n)
        if len(f) == 1 and sum(f.values()) == 1:
            continue
        if isqrt(n) ** 2 == n:
            continue
        omega = len(f)
        Lsize = 1
        for p in f:
            Lsize *= gcd(n - 1, p - 1)
        for q in factor(n - 1):
            v = val(q, n - 1)
            if any((p - 1) % q ** v for p in f):
                continue                  # no anchor of order q^v can exist (Lemma 1)
            # an anchor: element of order exactly q^v modulo every p^e
            g = None
            for z in range(2, n):
                if gcd(z, n) != 1:
                    continue
                w = pow(z, (n - 1) // q ** v, n)
                x = pow(w, q ** (v - 1), n)
                if pow(x, q, n) == 1 and gcd(x - 1, n) == 1:
                    g = w
                    break
            if g is None:
                continue
            for kappa in range(1, v + 1):
                h = pow(g, q ** (v - kappa), n)
                grp = set()
                y = 1
                for _ in range(q ** kappa):
                    grp.add(y)
                    y = y * h % n
                e = (n - 1) // q ** kappa
                acc = sum(1 for b in range(1, n) if pow(b, e, n) in grp)
                tuples += 1
                if kappa < v:
                    reduced += 1
                if acc * (q ** kappa) ** (omega - 1) != Lsize:
                    viol += 1
    print(f"part 2: n < {N2}: {tuples} (n, q, kappa) tuples, {reduced} with kappa < v;"
          f" count != q^(kappa(1-omega))|L|: {viol}")

if __name__ == "__main__":
    main()
