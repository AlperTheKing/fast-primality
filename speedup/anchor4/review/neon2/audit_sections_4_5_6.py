#!/usr/bin/env python3
r"""
Audit script for Sections 4, 5, 6 of speedup/anchor4/PROOF.md and speedup/anchor4/a4.c:
  1. Verifies SQFT3 fallback round count & certified exponent formula for ALL k in [1, 4096]
     against exact integer inequality 331776^t >= 16 * 2^e and e >= k.
  2. Verifies Section 6 Theorem & a4.c's certified_exponent against exact rational bounds
     across edge bit lengths (bits = 2..16384), tiny D, d, prime powers, and checks
     a4.c:625's approx_exponent >= k_target + 1e-6 tie-skipping quirk.
  3. Independently checks Damgard-Frandsen Lemma 4 table (all 7 rows) on tiny odd non-square
     composites n in [9, 10000] with Omega <= 4.
  4. Checks mod_mul_small bit-width assumption (c < n, t < n) and small-n / no-small-non-residue
     fallback edge cases.
"""

from fractions import Fraction
import math


DF_ROW = [
    (2, 2, 1, 2, 3),
    (3, 1, 0, 4, 3),
    (3, 2, 0, 2, 3),
    (3, 3, 1, 2, 5),
    (4, 2, 1, 10, 9),
    (4, 3, 1, 2, 3),
    (4, 4, 1, 2, 15),
]


def check_sqft3_fallback():
    print("=" * 76)
    print("1. SQFT3 FALLBACK EXPONENT & ROUND COUNT CHECK (k = 1..4096)")
    print("=" * 76)
    violations_bound = 0
    violations_target = 0
    for k in range(1, 4097):
        tt = math.ceil((k + 4) / math.log2(331776.0) - 1e-12)
        e_rep = math.floor(tt * math.log2(331776.0) - 4.0)
        # Exact soundness: 16 / 331776^tt <= 2^(-e_rep) <=> 331776^tt >= 16 * 2^e_rep
        if 331776 ** tt < 16 * (1 << e_rep):
            violations_bound += 1
            print(f"  BOUND VIOLATION at k={k}, tt={tt}, e_rep={e_rep}")
        if e_rep < k:
            violations_target += 1
            print(f"  TARGET VIOLATION at k={k}, tt={tt}, e_rep={e_rep}")
    print(f"  Checked all k in [1, 4096]:")
    print(f"    331776^t >= 16 * 2^e violations : {violations_bound}")
    print(f"    e >= k violations               : {violations_target}")


def certified_exponent_py(bits: int, D: int, R: int, d: int, r: int) -> int:
    best = None
    for Om, om, two, num, den in DF_ROW:
        x = (D ** (R * (om - 1))) * (d ** (r * (Om - 1)))
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * df + (x.bit_length() - 1)
        if best is None or e < best:
            best = e
    e5 = ((D ** (4 * R)) * (d ** (4 * r))).bit_length() - 1
    if e5 < best:
        best = e5
    return best


def approx_exponent_py(bits: int, lD: float, R: int, ld: float, r: int) -> float:
    best = None
    for Om, om, two, num, den in DF_ROW:
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * float(df) + R * (om - 1) * lD + r * (Om - 1) * ld
        if best is None or e < best:
            best = e
    e5 = 4.0 * R * lD + 4.0 * r * ld
    return e5 if e5 < best else best


def check_section6_theorem_and_quirk():
    print()
    print("=" * 76)
    print("2. SECTION 6 THEOREM, certified_exponent, AND a4.c:625 FLOAT-TIE QUIRK")
    print("=" * 76)
    # Verify certified_exponent <= exact continuous bound for diverse (bits, D, R, d, r)
    soundness_viols = 0
    checks = 0
    for bits in (4, 8, 16, 64, 128, 512, 1024, 2048, 4096, 16384):
        for D in (2, 3, 6, 12, 256, 65536, 10**6 + 3, 2**32):
            for d in (2, 3, 12, 256, 2**16, 2**32):
                if d > D * 2:
                    continue
                for R in (0, 1, 2, 4):
                    for r in (0, 1, 3, 8):
                        if R == 0 and r == 0:
                            continue
                        e_cert = certified_exponent_py(bits, D, R, d, r)
                        # Exact real-valued lower bound from Lemmas 2, 3, 4 on n >= 2^(bits-1):
                        real_terms = []
                        for Om, om, two, num, den in DF_ROW:
                            df_real = max(0.0, (num * (bits - 1)) / den - two)
                            term = R * df_real + R * (om - 1) * math.log2(D) + r * (Om - 1) * math.log2(d)
                            real_terms.append(term)
                        real_terms.append(4 * R * math.log2(D) + 4 * r * math.log2(d))
                        e_true = min(real_terms)
                        if e_cert > e_true + 1e-12:
                            soundness_viols += 1
                            print(f"  VIOLATION: bits={bits} D={D} R={R} d={d} r={r} e_cert={e_cert} > {e_true}")
                        checks += 1
    print(f"  Checked {checks} parameter tuples (including R=0, tiny bits=4): {soundness_viols} soundness violations.")

    # Demonstrate a4.c:625 exact power-of-2 tie-skipping quirk!
    # E.g. bits=2048, D = d = 2^16 = 65536, k_target = 128:
    #   R=1, r=1 gives 4*1*16 + 4*1*16 = 128 EXACTLY!
    #   certified_exponent = 128 >= 128, yet approx_exponent = 128.0 < 128 + 1e-6!
    bits = 2048
    D = d = 1 << 16
    k_target = 128
    e_c = certified_exponent_py(bits, D, 1, d, 1)
    e_a = approx_exponent_py(bits, math.log2(D), 1, math.log2(d), 1)
    print(f"  a4.c:625 power-of-2 tie quirk example (bits={bits}, D=d=2^16, R=1, r=1, k={k_target}):")
    print(f"    certified_exponent = {e_c} (>= {k_target}: VALID!), "
          f"approx_exponent = {e_a:.6f} (< {k_target}+1e-6: SKIPPED by a4.c:625 -> wastes 1 scalar round!)")


def factorize(n: int) -> dict[int, int]:
    fac = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            fac[d] = fac.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        fac[n] = fac.get(n, 0) + 1
    return fac


def check_df36_tiny():
    print()
    print("=" * 76)
    print("3. DAMGARD-FRANDSEN LEMMA 4 CHECK ON TINY COMPOSITES n in [9, 10000]")
    print("=" * 76)
    row_map = {(Om, om): (two, num, den) for Om, om, two, num, den in DF_ROW}
    checked = 0
    violations = 0
    worst_ratio = {k: (0.0, None) for k in row_map}

    for n in range(9, 10000, 2):
        r = math.isqrt(n)
        if r * r == n:
            continue
        fac = factorize(n)
        Om = sum(fac.values())
        om = len(fac)
        if Om < 2 or Om > 4:
            continue
        assert (Om, om) in row_map, f"Uncovered (Om, om) = {(Om, om)} at n={n}!"
        two, num, den = row_map[(Om, om)]
        bound = (2.0 ** two) * (n ** (-num / den))
        ps = list(fac.items())
        # Enumerate ALL sign vectors (chi_1..chi_om) in {+1,-1}^om with prod chi_i^e_i == -1
        for mask in range(1 << om):
            prod_chi = 1
            F_num = 1
            F_den = 1
            for idx, (p, e) in enumerate(ps):
                chi = -1 if ((mask >> idx) & 1) else 1
                if e % 2 == 1:
                    prod_chi *= chi
                if chi == -1:
                    F_num *= math.gcd(n - p, p * p - 1)
                    F_den *= (p * p - 1) * (p ** (2 * (e - 1)))
                else:
                    F_num *= math.gcd(n * n - 1, p - 1)
                    F_den *= ((p - 1) ** 2) * (p ** (2 * (e - 1)))
            if prod_chi != -1:
                continue
            checked += 1
            F_val = F_num / F_den
            ratio = F_val / bound
            if ratio > worst_ratio[(Om, om)][0]:
                worst_ratio[(Om, om)] = (ratio, (n, fac, mask))
            if F_val > bound * (1 + 1e-12):
                violations += 1
                print(f"  DF36 VIOLATION: n={n} fac={fac} F={F_val} > {bound}")

    print(f"  Checked {checked} (n, chi) pairs with n in [9, 9999], Omega <= 4: {violations} violations.")
    for key in sorted(worst_ratio):
        rat, info = worst_ratio[key]
        print(f"    (Omega={key[0]}, omega={key[1]}): max F/bound = {rat:.5f} at n={info[0]} ({info[1]})")


def check_mod_mul_small_edge():
    print()
    print("=" * 76)
    print("4. SMALL-n / --no-trial ARITHMETIC CHECK (mod_mul_small c >= n)")
    print("=" * 76)
    # Check if there exists any odd non-square n < 4096 where least prime non-residue a > n
    # (impossible for prime n since least non-residue < n; what about composite n?)
    bad_a = []
    bad_t = []
    for n in range(3, 4096, 2):
        r = math.isqrt(n)
        if r * r == n:
            continue
        # Least prime with (a/n) == -1
        a = None
        for p in range(2, 4096):
            if all(p % d != 0 for d in range(2, math.isqrt(p) + 1)):
                # jacobi(p, n)
                x, y = p % n, n
                res = 1
                while x != 0:
                    while x % 2 == 0:
                        x //= 2
                        if y % 8 in (3, 5):
                            res = -res
                    x, y = y, x
                    if x % 4 == 3 and y % 4 == 3:
                        res = -res
                    x %= y
                if y == 1 and res == -1:
                    a = p
                    break
        if a is not None and a >= n:
            bad_a.append((n, a))
        if a is not None:
            c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
            for tt in range(1, 4096):
                val = (tt * tt - c) % n
                x, y = val, n
                res = 1
                while x != 0:
                    while x % 2 == 0:
                        x //= 2
                        if y % 8 in (3, 5):
                            res = -res
                    x, y = y, x
                    if x % 4 == 3 and y % 4 == 3:
                        res = -res
                    x %= y
                if y == 1 and res == -1:
                    if tt >= n:
                        bad_t.append((n, c, tt))
                    break
    print(f"  Odd non-square n < 4096 with a >= n : {bad_a[:5]} (total {len(bad_a)})")
    print(f"  Odd non-square n < 4096 with t >= n : {bad_t[:5]} (total {len(bad_t)})")
    print("  Note: in normal mode (without --no-trial), trial division up to B >= 2048 decides all n < 2048^2 = 4,194,304,")
    print("  so max(a, c, t) < 4096 << n holds unconditionally.")


if __name__ == "__main__":
    check_sqft3_fallback()
    check_section6_theorem_and_quirk()
    check_df36_tiny()
    check_mod_mul_small_edge()
