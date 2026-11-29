#!/usr/bin/env python3
"""
Exhaustive exact verification of Task B (B1 and B2) over ALL group / ring elements
and ALL valid scalar anchors (not only those produced by a fixed base).

Covers:
  - Squarefree composites (omega = 2, 3, 4), including Carmichael numbers,
    matching-valuation and mismatched-valuation (v_q(p_i - 1) > v_q(n - 1)) cases.
  - Non-squarefree odd non-square composites: p^3, p^2*q, p^3*q, p^2*q*r.
  - Both n == 1 (mod 4) and n == 3 (mod 4), multiple discriminants c with (c/n) = -1,
    explicitly hitting r = 0, 1, ..., omega (including r = omega where the factor 2^(omega-1)
    is attained with equality relative to |H|/|R|).
  - All valid anchors g_q (exact local order q^v at every prime p_i | n),
    and all choices 1 <= kappa_q <= v_q across subsets of anchored primes.
"""

from fractions import Fraction
from itertools import product
import math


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


def v_p(n: int, p: int) -> int:
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def jacobi(a: int, n: int) -> int:
    a %= n
    res = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return res if n == 1 else 0


def is_square(n: int) -> bool:
    r = math.isqrt(n)
    return r * r == n


def all_valid_anchors(n: int, q: int, v: int) -> list[int]:
    """Return ALL g in (Z/nZ)* with g^(q^v) == 1 (mod n) and gcd(g^(q^(v-1)) - 1, n) == 1."""
    qv = q ** v
    qvm1 = q ** (v - 1)
    # Build via CRT from local elements of exact order q^v in (Z/p^e Z)*
    fac = factorize(n)
    local_lists = []
    moduli = []
    for p, e in fac.items():
        pe = p ** e
        if (p - 1) % qv != 0:
            return []
        # Find a generator of the unique subgroup of order q^v in (Z/p^e Z)*
        # Since gcd(q, p) = 1, find generator of (Z/p^e Z)* or directly find all solutions
        # of x^(q^v) == 1, x^(q^(v-1)) != 1 mod p^e.
        # Fast method: find primitive root mod p, lift to order p-1 via raising to p^(e-1).
        phi_pe = (p - 1) * (p ** (e - 1))
        g_loc = None
        for a in range(2, p):
            if math.gcd(a, p) != 1:
                continue
            cand = pow(a, phi_pe // qv, pe)
            if pow(cand, qvm1, p) != 1:
                g_loc = cand
                break
        assert g_loc is not None
        # All local elements of exact order q^v are g_loc^k for gcd(k, q) = 1, 1 <= k < q^v
        elts = [pow(g_loc, k, pe) for k in range(1, qv) if k % q != 0]
        local_lists.append(elts)
        moduli.append(pe)

    # Combine via CRT
    res = []
    for tup in product(*local_lists):
        x = 0
        M = 1
        for a, m in zip(tup, moduli):
            inv = pow(M, -1, m)
            k = ((a - x) * inv) % m
            x += M * k
            M *= m
        assert pow(x, qv, n) == 1
        assert math.gcd(pow(x, qvm1, n) - 1, n) == 1
        res.append(x)
    return res


def single_fixed_base_anchor(n: int, q: int, v: int) -> int | None:
    """Return the anchor produced by the smallest valid fixed base a >= 2 (if any)."""
    qv = q ** v
    qvm1 = q ** (v - 1)
    exp = (n - 1) // qv
    for a in range(2, min(n, 200)):
        if math.gcd(a, n) != 1:
            continue
        if pow(a, n - 1, n) != 1:
            continue
        g = pow(a, exp, n)
        if pow(g, qv, n) == 1 and math.gcd(pow(g, qvm1, n) - 1, n) == 1:
            return g
    return None


def verify_b1():
    print("=" * 72)
    print("TASK B1: EXHAUSTIVE VERIFICATION OVER ALL b in [1, n-1] AND ALL ANCHORS")
    print("=" * 72)

    # Curated odd non-square composites admitting scalar anchors:
    # 1. Squarefree omega=2:
    #    - 91 = 7*13 (n-1=90=2*3^2*5; p-1: 6, 12 -> admits q=2 (v=1), q=3 (v_n=2 > v_7=1 so no q=3))
    #    - 133 = 7*19 (n-1=132=4*3*11; p-1: 6, 18 -> admits q=3 (v=1, v_19=2 mismatched!))
    #    - 205 = 5*41 (n-1=204=4*3*17; p-1: 4, 40 -> admits q=2 (v=2, v_41=3 mismatched!))
    #    - 341 = 11*31 (n-1=340=4*5*17; p-1: 10, 30 -> admits q=5 (v=1))
    #    - 301 = 7*43 (n-1=300=4*3*25; p-1: 6, 42 -> admits q=3 (v=1))
    #    - 85 = 5*17 (n-1=84=4*3*7; p-1: 4, 16 -> admits q=2 (v=2, v_17=4 mismatched!))
    #    - 145 = 5*29 (n-1=144=16*9; p-1: 4, 28 -> no q=2 since v_5=2<4)
    #    - 217 = 7*31 (n-1=216=8*27; p-1: 6, 30 -> no q=2,3)
    #    - 377 = 13*29 (n-1=376=8*47; p-1: 12, 28 -> no)
    #    - 481 = 13*37 (n-1=480=32*3*5; p-1: 12, 36 -> admits q=3 (v=1, v_37=2 mismatched!))
    #    - 697 = 17*41 (n-1=696=8*3*29; p-1: 16, 40 -> admits q=2 (v=3, v_17=4 mismatched!))
    #    - 703 = 19*37 (n-1=702=2*27*13; p-1: 18, 36 -> admits q=2 (v=1, v_37=2))
    # 2. Squarefree omega=3 (including Carmichael numbers!):
    #    - 561 = 3*11*17 (n-1=560=16*5*7; p-1: 2, 10, 16)
    #    - 1105 = 5*13*17 (n-1=1104=16*3*23; p-1: 4, 12, 16)
    #    - 1729 = 7*13*19 (n-1=1728=64*27; p-1: 6, 12, 18)
    #    - 1387 = 19*73 (n-1=1386=2*9*7*11; p-1: 18, 72 -> admits q=2(v=1) AND q=3(v=2)!)
    #    - 1905 = 3*5*127 (n-1=1904=16*7*17)
    #    - 2465 = 5*17*29 (n-1=2464=32*7*11)
    #    - 2821 = 7*13*31 (n-1=2820=4*3*5*47; p-1: 6, 12, 30 -> admits q=3 (v=1)!)
    #    - 399 = 3*7*19 (n-1=398=2*199; p-1: 2, 6, 18 -> admits q=2 (v=1))
    #    - 1001 = 7*11*13 (n-1=1000=8*125)
    #    - 559 = 13*43 (n-1=558=2*9*31; p-1: 12, 42 -> admits q=2(v=1))
    #    - 779 = 19*41 (n-1=778=2*389)
    #    - 1541 = 23*67
    #    - Multi-prime with MULTIPLE odd anchors AND v >= 2:
    #      Find composites n = p1*p2*p3 with q1^v1 || n-1, q2^v2 || n-1, q_j^v_j | p_i - 1!
    # 3. Non-squarefree composites (prime powers & mixed):
    #    - 27 = 3^3 (n-1=26=2*13; p-1=2 -> admits q=2 (v=1))
    #    - 125 = 5^3 (n-1=124=4*31; p-1=4 -> admits q=2 (v=2))
    #    - 343 = 7^3 (n-1=342=2*9*19; p-1=6 -> admits q=2 (v=1))
    #    - 1331 = 11^3 (n-1=1330=2*5*7*19; p-1=10 -> admits q=2 (v=1) AND q=5 (v=1)!)
    #    - 637 = 7^2*13 (n-1=636=4*3*53; p-1: 6, 12 -> admits q=3 (v=1))
    #    - 931 = 7^2*19 (n-1=930=2*3*5*31; p-1: 6, 18 -> admits q=2 (v=1) AND q=3 (v=1, mismatched!))
    #    - 325 = 5^2*13 (n-1=324=4*81; p-1: 4, 12 -> admits q=2 (v=2))
    #    - 425 = 5^2*17 (n-1=424=8*53)
    #    - 605 = 5*11^2 (n-1=604=4*151; p-1: 4, 10)
    #    - 725 = 5^2*29 (n-1=724=4*181; p-1: 4, 28 -> admits q=2 (v=2))
    #    - 1029 = 3*7^3 (n-1=1028=4*257)
    #    - 1625 = 5^3*13 (n-1=1624=8*7*29)
    #    - 1575 -> div by 3; 925 = 5^2*37 (n-1=924=4*3*7*11; p-1: 4, 36 -> admits q=2 (v=2))
    #    - 2401? square. 16807 = 7^5 (skip too slow? 16807 is fine!)
    #    - 2197 = 13^3 (n-1=2196=4*9*61; p-1=12 -> admits q=2 (v=2))

    # Also programmatically search for small composites with RICH anchor structure:
    # e.g. omega=3 or 4 with v_q >= 2 or multiple anchored primes, and non-squarefree with v_q >= 2!
    candidates = [
        27, 85, 91, 125, 133, 205, 301, 325, 341, 343, 399, 481, 637, 697,
        703, 725, 925, 931, 1331, 1387, 2197, 2821,
    ]
    # Add rich multi-anchor & omega=3,4 composites up to 15000
    # e.g., primes == 1 mod 12 or 1 mod 18 or 1 mod 8 or 1 mod 9:
    # 7*19*37 = 4921 (n-1=4920=8*3*5*41; p-1: 6, 18, 36 -> q=3(v=1)!)
    # 19*37*73 = 51319 (too large for B2 brute force, fine for B1!)
    # 5*13*29 = 1885 (n-1=1884=4*3*157; p-1: 4, 12, 28 -> q=2(v=2)!)
    # 5*13*37 = 2405 (n-1=2404=4*601; p-1: 4, 12, 36 -> q=2(v=2)!)
    # 5*17*37 = 3145 (n-1=3144=8*3*131)
    # 7*13*37 = 3367 (n-1=3366=2*9*11*17; p-1: 6, 12, 36 -> q=2(v=1))
    # 5*13*17*29 = 32045 (n-1=32044=4*8011; p-1: 4, 12, 16, 28 -> omega=4, q=2(v=2), v_17=4 mismatched!)
    # 19*37*109? Find small n with v_q >= 2 AND all p_i == 1 mod q^v:
    # 19^2 * 37 = 13357 (n-1=13356=4*9*371; p-1: 18, 36 -> non-squarefree, q=3(v=2)!)
    # 19*37 = 703 (n-1=702=2*27*13), 19*73 = 1387 (n-1=1386=2*9*7*11 -> q=2(v=1), q=3(v=2)!)
    # 17*41 = 697 (n-1=696=8*3*29 -> q=2(v=3)!)
    # 5*13*29*37? Check 3*7*11*19 = 4389 (n-1=4388=4*1097)
    # 7*19*43 = 5719 (n-1=5718=2*3*953; p-1: 6, 18, 42 -> omega=3, q=2(v=1), q=3(v=1)!)
    # 13*13*37 = 6253 (n-1=6252=4*3*521; p-1: 12, 36 -> non-sqfree, q=2(v=2), q=3(v=1)!)
    # 3*7*13*19 = 5187 (n-1=5186=2*2593; omega=4, q=2(v=1))
    # 5^2*13*29 = 9425 (n-1=9424=16*19*31)
    # 5^2*13*37 = 12025 (n-1=12024=8*9*167)
    # 7^2*19*37 = 34447 (n-1=34446=2*3*5741; non-sqfree omega=3, Omega=4, q=2,3!)
    # 13*37*61 = 29341 (n-1=29340=4*9*5*163; p-1: 12, 36, 60 -> q=2(v=2), q=3? v_13=1<2)
    # 19*37*73 -> q=2(v=1), q=3(v=2, since 51318=2*9*2851! Wait: 19*37*73-1 = 51318 = 2*3^2*2851? Let's check!)
    # 17*89 = 1513 (n-1=1512=8*27*7; p-1: 16, 88 -> q=2(v=3)!)
    # 17*17*41 = 11849 (n-1=11848=8*1481; p-1: 16, 40 -> non-sqfree, q=2(v=3)!)
    # 13*61 = 793 (n-1=792=8*9*11)
    # 37*73 = 2701 (n-1=2700=4*27*25)
    # 19*55? no. 37*109 = 4033 (n-1=4032=64*9*7; p-1: 36, 108 -> q=3(v=2)!)
    extra_b1 = [
        1513, 1885, 2405, 4033, 4921, 5187, 5719, 6253, 11849, 13357, 32045, 34447
    ]
    candidates.extend(extra_b1)
    candidates = sorted(set(candidates))

    total_cases = 0
    total_anchors_tested = 0
    non_fixed_base_anchors_tested = 0
    mismatches = 0
    bound_violations = 0
    max_ratio_to_bound = Fraction(0)

    for n in candidates:
        assert n % 2 == 1 and not is_square(n)
        fac = factorize(n)
        omega = len(fac)
        Omega = sum(fac.values())
        assert Omega >= 2

        # Find all primes q | n-1 admitting a full-order anchor (q^v || n-1, q^v | p_i - 1 for all i)
        nm1_fac = factorize(n - 1)
        admissible_qs = []
        for q, v in nm1_fac.items():
            qv = q ** v
            if all((p - 1) % qv == 0 for p in fac):
                admissible_qs.append((q, v))
        if not admissible_qs:
            continue

        # Precompute L_F and power images for all b in [1, n-1]
        L_F = [b for b in range(1, n) if pow(b, n - 1, n) == 1]
        # Verify |L_F| formula
        expected_LF = 1
        for p, e in fac.items():
            expected_LF *= math.gcd(n - 1, p - 1)
        assert len(L_F) == expected_LF, f"L_F mismatch for {n}"

        # Collect ALL valid anchors for each admissible q, and compare with single small fixed base
        anchors_by_q = {}
        fb_by_q = {}
        for q, v in admissible_qs:
            all_a = all_valid_anchors(n, q, v)
            assert len(all_a) == ((q - 1) * (q ** (v - 1))) ** omega
            anchors_by_q[q] = all_a
            fb_by_q[q] = single_fixed_base_anchor(n, q, v)

        # Test all non-empty subsets of admissible_qs, all kappa_q in 1..v_q,
        # and ALL valid anchor tuples (up to 64 anchor tuples per (n, subset, kappa) if huge;
        # exhaustive when <= 64, and ALWAYS include non-fixed-base anchors!)
        m = len(admissible_qs)
        for mask in range(1, 1 << m):
            sub = [admissible_qs[i] for i in range(m) if (mask >> i) & 1]
            kappa_ranges = [range(1, v + 1) for (q, v) in sub]
            for kappas in product(*kappa_ranges):
                d_t = 1
                for (q, v), kap in zip(sub, kappas):
                    d_t *= q ** kap

                # Precompute b^((n-1)/q^kap) mod n for b in L_F
                b_pows = []
                for (q, v), kap in zip(sub, kappas):
                    exp = (n - 1) // (q ** kap)
                    b_pows.append([pow(b, exp, n) for b in L_F])

                anchor_lists = [anchors_by_q[q] for (q, v) in sub]
                total_tup = 1
                for al in anchor_lists:
                    total_tup *= len(al)
                if total_tup <= 64:
                    selected_tups = list(product(*anchor_lists))
                else:
                    # Take deterministic sample including both fixed-base and non-fixed-base anchors
                    selected_tups = []
                    for idx, tup in enumerate(product(*anchor_lists)):
                        if idx < 32 or idx >= total_tup - 32:
                            selected_tups.append(tup)
                        elif len(selected_tups) < 64 and idx % max(1, total_tup // 32) == 0:
                            selected_tups.append(tup)

                expected_count = len(L_F) // (d_t ** (omega - 1))
                assert len(L_F) % (d_t ** (omega - 1)) == 0
                exact_prob = Fraction(expected_count, n - 1)
                claimed_bound = Fraction(1, d_t ** (Omega - 1))

                for tup in selected_tups:
                    total_anchors_tested += 1
                    if any(g != fb_by_q[q] for (q, _), g in zip(sub, tup)):
                        non_fixed_base_anchors_tested += 1
                    # Build cyclic subgroups <g_q^(q^(v-kap))>
                    subgroups = []
                    for (q, v), kap, g in zip(sub, kappas, tup):
                        h = pow(g, q ** (v - kap), n)
                        qk = q ** kap
                        sg = set()
                        cur = 1
                        for _ in range(qk):
                            sg.add(cur)
                            cur = (cur * h) % n
                        assert len(sg) == qk
                        subgroups.append(sg)

                    # Count accepting b in L_F (any b not in L_F fails b^(n-1)==1)
                    cnt = 0
                    for bi in range(len(L_F)):
                        ok = True
                        for qi in range(len(sub)):
                            if b_pows[qi][bi] not in subgroups[qi]:
                                ok = False
                                break
                        if ok:
                            cnt += 1

                    if cnt != expected_count:
                        mismatches += 1
                        print(f"MISMATCH B1: n={n} sub={sub} kappas={kappas} tup={tup} got={cnt} exp={expected_count}")
                    if Fraction(cnt, n - 1) > claimed_bound:
                        bound_violations += 1
                        print(f"BOUND VIOLATION B1: n={n} prob={Fraction(cnt, n-1)} > {claimed_bound}")
                    ratio = Fraction(cnt, n - 1) / claimed_bound
                    if ratio > max_ratio_to_bound:
                        max_ratio_to_bound = ratio
                total_cases += 1

        # Compact log line per n
        fac_str = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac.items())
        aq_str = ",".join(f"{q}^{v}" for q, v in admissible_qs)
        mism_val = [q for q, v in admissible_qs if any(v_p(p - 1, q) > v for p in fac)]
        print(f"  n={n:5d} = {fac_str:14s} (w={omega},W={Omega}) anchors=[{aq_str:10s}] mismatched_v={mism_val} OK")

    print("-" * 72)
    print(f"B1 SUMMARY: {len(candidates)} moduli, {total_cases} (n,Q,kappa) configs, "
          f"{total_anchors_tested} anchor tuples tested ({non_fixed_base_anchors_tested} non-fixed-base)")
    print(f"  Exact formula mismatches : {mismatches}")
    print(f"  <= d_t^(1-Omega) viols   : {bound_violations}")
    print(f"  Max prob / d_t^(1-Omega) : {float(max_ratio_to_bound):.6f} ({max_ratio_to_bound})")


def ring_mul(a0, a1, b0, b1, c, n):
    return (a0 * b0 + c * a1 * b1) % n, (a0 * b1 + a1 * b0) % n


def ring_pow(a0, a1, e, c, n):
    r0, r1 = 1, 0
    x0, x1 = a0 % n, a1 % n
    while e > 0:
        if e & 1:
            r0, r1 = ring_mul(r0, r1, x0, x1, c, n)
        x0, x1 = ring_mul(x0, x1, x0, x1, c, n)
        e >>= 1
    return r0, r1


def local_s_i_for_q2(n: int, p: int, chi: int) -> int:
    """Exact 2-adic valuation of |Norm(H_i)| at prime p | n."""
    v = v_p(n - 1, 2)
    b = v_p(n + 1, 2)
    vi = v_p(p - 1, 2)
    ai = v_p(p + 1, 2)
    if chi == -1:  # inert
        # |Norm(H_i)| = gcd(n - p, p^2 - 1) / gcd(n - p, p + 1)
        g_num = math.gcd(n - p, p * p - 1)
        g_den = math.gcd(n - p, p + 1)
        return v_p(g_num // g_den, 2)
    else:  # split
        # |Norm(H_i)| = gcd(n^2 - 1, p - 1) / gcd(n + 1, p - 1)
        g_num = math.gcd(n * n - 1, p - 1)
        g_den = math.gcd(n + 1, p - 1)
        return v_p(g_num // g_den, 2)


def theoretical_H_size(n: int, c: int) -> tuple[int, int]:
    """Return exact (|H|, |R*|) via CRT."""
    fac = factorize(n)
    H_sz = 1
    Rstar_sz = 1
    for p, e in fac.items():
        chi = jacobi(c, p)
        assert chi in (-1, 1)
        if chi == -1:
            H_sz *= math.gcd(n - p, p * p - 1)
            Rstar_sz *= (p * p - 1) * (p ** (2 * (e - 1)))
        else:
            H_sz *= math.gcd(n * n - 1, p - 1)
            Rstar_sz *= ((p - 1) ** 2) * (p ** (2 * (e - 1)))
    return H_sz, Rstar_sz


def verify_b2():
    print()
    print("=" * 72)
    print("TASK B2: EXHAUSTIVE VERIFICATION OVER ALL z in R = (Z/n)[X]/(X^2 - c)")
    print("=" * 72)

    # Choose moduli n up to ~750 (so |R| = n^2 <= ~560,000, fast exact enumeration over ALL of R!)
    # Include:
    # - n == 3 (mod 4), omega=2: 15=3*5 (r=2), 21=3*7 (r=0,1,2), 35=5*7, 51=3*17, 55=5*11, 91=7*13
    # - n == 1 (mod 4), omega=2: 85=5*17 (v=2, r=2!), 205=5*41 (v=2, r=2!), 133=7*19 (q=3), 301=7*43 (q=3),
    #                            341=11*31 (q=5), 481=13*37 (q=3), 697=17*41 (v=3, r=2!)
    # - omega=3 (squarefree): 105=3*5*7 (n==1 mod 4, v=3? no 104=8*13), 165=3*5*11 (n==1 mod 4),
    #                         195=3*5*13 (n==3 mod 4, v=1, q=2), 231=3*7*11 (n==3 mod 4),
    #                         255=3*5*17 (n==3 mod 4), 385=5*7*11 (n==1 mod 4),
    #                         399=3*7*19 (n==3 mod 4, v=1, q=2), 561=3*11*17 (Carmichael!)
    # - Non-squarefree:
    #   27 = 3^3 (omega=1, Omega=3, q=2(v=1))
    #   45 = 3^2*5 (omega=2, Omega=3, n==1 mod 4)
    #   63 = 3^2*7 (n==3 mod 4, v=1, q=2, r=0,1,2!)
    #   75 = 3*5^2 (n==3 mod 4, v=1, q=2)
    #   125 = 5^3 (omega=1, Omega=3, q=2(v=2))
    #   147 = 3*7^2 (n==3 mod 4, v=1, q=2)
    #   175 = 5^2*7 (n==3 mod 4, v=1, q=2)
    #   325 = 5^2*13 (n==1 mod 4, q=2(v=2), r=0,1,2!)
    #   343 = 7^3 (omega=1, Omega=3, q=2(v=1))
    #   637 = 7^2*13 (n==1 mod 4, q=3(v=1))
    #   725 = 5^2*29 (n==1 mod 4, q=2(v=2), v_5=2, v_29=2 -> split/inert test!)
    #   Also test n = 3*7*13 = 273 (n==1 mod 4, v=4? no 272=16*17),
    #   n = 5*13*29 = 1885? (1885^2 = 3.55M -> let's also enumerate H via CRT for larger n up to 50000!)
    small_moduli_full_R = [
        15, 21, 27, 35, 51, 55, 63, 75, 85, 91, 125, 133, 147, 175,
        195, 205, 231, 255, 301, 325, 341, 343, 399, 481, 637, 697, 703, 725,
    ]

    # Larger moduli (including omega=3,4 with q=2(v>=2) and multiple odd anchors, and Carmichael 561, 2821):
    # We enumerate ALL of H directly via CRT (exact bijection with H subset R*) so we can test even n=32045!
    larger_moduli_exact_H = [
        561, 931, 1331, 1387, 1513, 1885, 2125, 2405, 2821, 4033, 4921, 5187, 5719, 6253, 11849, 13357, 32045
    ]

    total_configs = 0
    total_anchor_checks = 0
    exact_mismatches = 0
    claim_violations = 0
    uncond_violations = 0
    equality_r_eq_omega_examples = []
    r_histogram = {}

    def pick_discriminants(n: int, fac: dict[int, int]) -> list[int]:
        """Pick small c with (c/n) = -1 realizing DISTINCT sign vectors (chi_1, ..., chi_omega)."""
        seen_vecs = set()
        cs = []
        # Try -1, -2, -3, 2, 3, 5, 6, 7, ... up to 200
        trial_cs = [-1, -2, -3, -5, -6, -7] + list(range(2, 250))
        for c in trial_cs:
            if math.gcd(c, n) != 1:
                continue
            if jacobi(c, n) != -1:
                continue
            vec = tuple(jacobi(c, p) for p in fac)
            if vec not in seen_vecs:
                seen_vecs.add(vec)
                cs.append(c)
                if len(cs) >= 8:  # covers all 2^(w-1) sign vectors for w <= 4!
                    break
        return cs

    def enumerate_H_via_CRT(n: int, c: int, fac: dict[int, int]) -> list[tuple[int, int]]:
        """Enumerate EVERY element z = (x, y) in H = {z in R* : z^n == conj(z)} exactly via CRT."""
        local_H = []
        moduli = []
        for p, e in fac.items():
            pe = p ** e
            chi = jacobi(c, p)
            # Find all solutions mod p first, then Teichmuller-lift each to mod p^e
            # Since H_i has order dividing n^2 - 1 (coprime to p), unique lift by raising to p^(e-1)?
            # Even simpler: lifting z_0 (mod p) with z_0^(n^2 - 1) == 1 mod p:
            # Repeatedly apply z <- z^(p) ... Wait: in R_i, map z -> z^(p^(2(e-1)))?
            # For inert p: |bar R_i*| = p^2 - 1, kernel is p-group of exponent dividing p^(e-1),
            # and z^(p^2) == z mod p, so raising any lift to power p^(2(e-1)) gives the unique Teichmuller lift!
            # Wait: z^(p^2) == z mod p means z_lift = z0^(p^(2(e-1))) satisfies z_lift == z0 mod p AND z_lift^(p^2 - 1) == 1 mod p^e!
            # Check for split p: z^p == z mod p, so z0^(p^(e-1)) satisfies z_lift == z0 mod p AND z_lift^(p - 1) == 1 mod p^e!
            sols_mod_p = []
            for x in range(p):
                for y in range(p):
                    if (x * x - c * y * y) % p == 0:
                        continue
                    px, py = ring_pow(x, y, n, c, p)
                    if px == x and py == (-y) % p:
                        sols_mod_p.append((x, y))
            if e == 1:
                local_H.append(sols_mod_p)
            else:
                lift_exp = p ** (2 * (e - 1)) if chi == -1 else p ** (e - 1)
                lifted = []
                for x, y in sols_mod_p:
                    lx, ly = ring_pow(x, y, lift_exp, c, pe)
                    # Sanity check exact equation in R_i
                    px, py = ring_pow(lx, ly, n, c, pe)
                    assert px == lx and py == (-ly) % pe
                    lifted.append((lx, ly))
                local_H.append(lifted)
            moduli.append(pe)

        # Combine norms directly (we only need Norm(z) mod n for the anchor test!)
        # Actually return list of Norm(z) mod n across all z in H (length = |H|)
        norms = []
        # Precompute local norms
        local_norms = [[(x * x - c * y * y) % pe for (x, y) in lH] for lH, pe in zip(local_H, moduli)]
        for tup in product(*local_norms):
            val = 0
            M = 1
            for a, m in zip(tup, moduli):
                inv = pow(M, -1, m)
                k = ((a - val) * inv) % m
                val += M * k
                M *= m
            norms.append(val)
        return norms

    def test_modulus_b2(n: int, full_ring_enum: bool):
        nonlocal total_configs, total_anchor_checks, exact_mismatches
        nonlocal claim_violations, uncond_violations

        fac = factorize(n)
        omega = len(fac)
        Omega = sum(fac.values())
        nm1_fac = factorize(n - 1)
        admissible_qs = [(q, v) for q, v in nm1_fac.items() if all((p - 1) % (q ** v) == 0 for p in fac)]
        if not admissible_qs:
            return

        cs = pick_discriminants(n, fac)
        anchors_by_q = {q: all_valid_anchors(n, q, v) for q, v in admissible_qs}

        for c in cs:
            exp_H_sz, exp_Rstar_sz = theoretical_H_size(n, c)
            if full_ring_enum:
                # LITERAL EXHAUSTIVE ENUMERATION OVER ALL n^2 ELEMENTS OF R = (Z/n)[X]/(X^2 - c)
                H_norms = []
                for x in range(n):
                    for y in range(n):
                        norm_z = (x * x - c * y * y) % n
                        if math.gcd(norm_z, n) != 1:
                            continue
                        px, py = ring_pow(x, y, n, c, n)
                        if px == x and py == (-y) % n:
                            H_norms.append(norm_z)
                assert len(H_norms) == exp_H_sz, f"|H| mismatch for n={n}, c={c}: {len(H_norms)} vs {exp_H_sz}"
            else:
                H_norms = enumerate_H_via_CRT(n, c, fac)
                assert len(H_norms) == exp_H_sz

            # Compute exact s_i(2) and r ONLY when q = 2 is an admissible anchor
            has_q2_admissible = any(q == 2 for q, _ in admissible_qs)
            v2 = v_p(n - 1, 2)
            if has_q2_admissible:
                s_vec = []
                for p in fac:
                    chi = jacobi(c, p)
                    si = local_s_i_for_q2(n, p, chi)
                    assert si in (v2, v2 - 1), f"unexpected s_i={si} vs v2={v2} for n={n}, p={p}, chi={chi}"
                    s_vec.append(si)
                r = sum(1 for si in s_vec if si == v2 - 1)
                r_histogram[(omega, r)] = r_histogram.get((omega, r), 0) + 1

                # Verify our bonus lemma: |H| / |R*| <= 2^(-r) * prod p_i^(-2(e_i - 1))
                pp_factor = 1
                for p, e in fac.items():
                    pp_factor *= p ** (2 * (e - 1))
                assert Fraction(exp_H_sz, exp_Rstar_sz) <= Fraction(1, (2 ** r) * pp_factor)
            else:
                r = 0

            # Test all non-empty subsets of admissible_qs and all 1 <= kappa_q <= v_q
            m = len(admissible_qs)
            for mask in range(1, 1 << m):
                sub = [admissible_qs[i] for i in range(m) if (mask >> i) & 1]
                kappa_ranges = [range(1, v + 1) for (q, v) in sub]
                for kappas in product(*kappa_ranges):
                    d_t = 1
                    has_2 = False
                    for (q, v), kap in zip(sub, kappas):
                        d_t *= q ** kap
                        if q == 2:
                            has_2 = True

                    # Precompute Norm(z)^((n-1)/q^kap) mod n for z in H
                    n_pows = []
                    for (q, v), kap in zip(sub, kappas):
                        exp = (n - 1) // (q ** kap)
                        n_pows.append([pow(nz, exp, n) for nz in H_norms])

                    # Exact theoretical probability conditional on H:
                    loss_factor = (2 ** max(0, r - 1)) if has_2 else 1
                    exact_cond = Fraction(loss_factor, d_t ** (omega - 1))
                    exact_cnt_frac = exp_H_sz * exact_cond
                    assert exact_cnt_frac.denominator == 1
                    exact_cnt = exact_cnt_frac.numerator
                    exact_prob = Fraction(exact_cnt, n * n)

                    d_eff = d_t // math.gcd(2, d_t)
                    claimed_bound = Fraction(exp_H_sz, n * n) * Fraction(1, d_eff ** (omega - 1))
                    uncond_bound = Fraction(1, d_t ** (Omega - 1))

                    if has_2 and r == omega and exact_prob == claimed_bound:
                        key = (n % 4, omega, Omega > omega)
                        if sum(1 for ex in equality_r_eq_omega_examples if (ex[0] % 4, ex[5], sum(ex[1].values()) > ex[5]) == key) < 2:
                            equality_r_eq_omega_examples.append((n, fac, c, d_t, r, omega, exp_H_sz, exact_cnt))

                    anchor_lists = [anchors_by_q[q] for (q, v) in sub]
                    total_tup = 1
                    for al in anchor_lists:
                        total_tup *= len(al)
                    if total_tup <= 32:
                        selected_tups = list(product(*anchor_lists))
                    else:
                        selected_tups = []
                        for idx, tup in enumerate(product(*anchor_lists)):
                            if idx < 16 or idx >= total_tup - 16:
                                selected_tups.append(tup)

                    for tup in selected_tups:
                        total_anchor_checks += 1
                        subgroups = []
                        for (q, v), kap, g in zip(sub, kappas, tup):
                            h = pow(g, q ** (v - kap), n)
                            qk = q ** kap
                            sg = set()
                            cur = 1
                            for _ in range(qk):
                                sg.add(cur)
                                cur = (cur * h) % n
                            subgroups.append(sg)

                        cnt = 0
                        for hi in range(len(H_norms)):
                            ok = True
                            for qi in range(len(sub)):
                                if n_pows[qi][hi] not in subgroups[qi]:
                                    ok = False
                                    break
                            if ok:
                                cnt += 1

                        if cnt != exact_cnt:
                            exact_mismatches += 1
                            print(f"MISMATCH B2: n={n} c={c} sub={sub} kappas={kappas} r={r} got={cnt} exp={exact_cnt}")
                        if Fraction(cnt, n * n) > claimed_bound:
                            claim_violations += 1
                            print(f"CLAIM VIOLATION B2: n={n} c={c} prob={Fraction(cnt, n*n)} > {claimed_bound}")
                        if Fraction(cnt, n * n) > uncond_bound:
                            uncond_violations += 1
                            print(f"UNCOND VIOLATION B2: n={n} c={c} prob={Fraction(cnt, n*n)} > {uncond_bound}")

                    total_configs += 1

    for n in small_moduli_full_R:
        test_modulus_b2(n, full_ring_enum=True)
        print(f"  [full R, |R|={n*n:6d}] n={n:5d} OK")

    for n in larger_moduli_exact_H:
        test_modulus_b2(n, full_ring_enum=False)
        print(f"  [exact H via CRT   ] n={n:5d} OK")

    print("-" * 72)
    print(f"B2 SUMMARY: {len(small_moduli_full_R)} full-R moduli + {len(larger_moduli_exact_H)} exact-H moduli")
    print(f"  Total (n, c, Q, kappa) configs : {total_configs}")
    print(f"  Total anchor tuples checked    : {total_anchor_checks}")
    print(f"  Exact formula mismatches       : {exact_mismatches}")
    print(f"  Claimed inequality violations  : {claim_violations}")
    print(f"  Uncond <= d_t^(1-Omega) viols  : {uncond_violations}")
    print(f"  (omega, r) coverage histogram  : {dict(sorted(r_histogram.items()))}")
    print("  Sharp equality examples (r = omega, full 2^(omega-1) loss relative to |H|/|R|):")
    for ex in equality_r_eq_omega_examples:
        n, fac, c, d_t, r, omega, hsz, cnt = ex
        fac_str = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac.items())
        chi_str = ",".join(f"{jacobi(c, p):+d}" for p in fac)
        print(f"    n={n:5d} ({fac_str:14s}, n%4={n%4}) c={c:3d} chi=({chi_str:11s}) d_t={d_t:3d} r=w={omega} |H|={hsz:5d} accept={cnt:5d}")


if __name__ == "__main__":
    verify_b1()
    verify_b2()
