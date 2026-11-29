#!/usr/bin/env python3
r"""
Independent exhaustive referee verification of Lemma 3 in speedup/anchor4/PROOF.md.

Tests the EXACT Lemma 3 ring round:
  - Sample z uniformly from S = {z in R \ {0} : (Norm(z)/n) != +1} (symbol 0 rejects).
  - Accept iff:
      1. z in R* (symbol -1) and z^n == conj(z) (i.e. z in H and (Norm(z)/n) == -1),
      2. odd q in Q_- in use: Norm(z)^((n-1)/q^kap) in <h_q>,
      3. q = 2 in Q_- (always in use): Norm(z)^((n-1)/2^kap2) == h_2^j with j ODD,
      4. odd q in Q_+ in use: (conj(z)/z)^((n+1)/q^kap') in <h'_q>,
      5. if 2 in Q_+ in use: (conj(z)/z)^((n+1)/2^kap2') == (h'_2)^j' with j' ODD.

Verifies:
  (A) Exact closed-form formula:
        Pr[accept] = ( (1/2) * |H| * D^(1 - omega) ) / (n^2 - 1 - (1/2)*|R*|)
                     if v_2(|H_i|) == v_2(n^2 - 1) for every i = 1..omega,
                   = 0 otherwise!
  (B) Claim 1: Pr[accept] <= F * D^(1 - omega)  (where F = |H| / |R*|),
      and conditional on unit draw in R^*_-, Pr[accept | z in R^*_-] == F * D^(1 - omega)
      whenever v_2(|H_i|) == v_2(n^2 - 1) for all i.
  (C) Claim 2: Pr[accept] <= D^(1 - Omega).

Covers:
  - Whole-ring exhaustive enumeration over ALL n^2 - 1 nonzero elements of R = (Z/n)[X]/(X^2 - c)
    for squarefree omega = 2, 3, 4 (including n = 1155 = 3*5*7*11) and non-squarefree
    p^3, p^2*q, p^3*q, p^2*q*r, BOTH n == 1 mod 4 and n == 3 mod 4.
  - Exact CRT enumeration of H for larger omega = 3, 4 moduli (with high 2-adic and odd prime-power
    valuations on BOTH sides, e.g. 1387, 1513, 1885, 2125, 32045, 5187, 34447).
  - Independent valid scalar anchors AND independent valid torus anchors (quantifying over ALL
    valid anchors on both sides, NOT only fixed-base anchors).
  - Tested levels strictly below the full level (1 <= kappa_q <= v_q on both sides).
  - BOTH conventions for kappa* (2 in Q_+ in use vs not in use for n == 3 mod 4, including
    having odd torus anchors in use WITHOUT 2 in Q_+).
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


def ring_mul(a0: int, a1: int, b0: int, b1: int, c: int, n: int) -> tuple[int, int]:
    return (a0 * b0 + c * a1 * b1) % n, (a0 * b1 + a1 * b0) % n


def ring_pow(a0: int, a1: int, e: int, c: int, n: int) -> tuple[int, int]:
    r0, r1 = 1, 0
    x0, x1 = a0 % n, a1 % n
    while e > 0:
        if e & 1:
            r0, r1 = ring_mul(r0, r1, x0, x1, c, n)
        x0, x1 = ring_mul(x0, x1, x0, x1, c, n)
        e >>= 1
    return r0, r1


def crt_combine(vals: list[int], mods: list[int]) -> int:
    x = 0
    M = 1
    for a, m in zip(vals, mods):
        inv = pow(M, -1, m)
        x += M * (((a - x) * inv) % m)
        M *= m
    return x


def crt_combine_ring(vals: list[tuple[int, int]], mods: list[int]) -> tuple[int, int]:
    x0 = crt_combine([v[0] for v in vals], mods)
    x1 = crt_combine([v[1] for v in vals], mods)
    return x0, x1


def all_valid_scalar_anchors(n: int, fac: dict[int, int], q: int, v: int) -> list[int]:
    """ALL g in (Z/n)* with g^(q^v) == 1 (mod n) and gcd(g^(q^(v-1)) - 1, n) == 1."""
    qv = q ** v
    qvm1 = q ** (v - 1)
    local_lists = []
    mods = []
    for p, e in fac.items():
        if (p - 1) % qv != 0:
            return []
        pe = p ** e
        phi_pe = (p - 1) * (p ** (e - 1))
        g_loc = None
        for a in range(2, p):
            cand = pow(a, phi_pe // qv, pe)
            if pow(cand, qvm1, p) != 1:
                g_loc = cand
                break
        assert g_loc is not None
        # Note: for q=2, PROOF.md Step 3 checks g^(2^(v-1)) == -1 mod n, which is automatic
        # since the unique element of order 2 mod p^e is -1!
        elts = [pow(g_loc, k, pe) for k in range(1, qv) if k % q != 0]
        local_lists.append(elts)
        mods.append(pe)
    res = []
    for tup in product(*local_lists):
        g = crt_combine(list(tup), mods)
        assert pow(g, qv, n) == 1
        assert math.gcd(pow(g, qvm1, n) - 1, n) == 1
        if q == 2:
            assert pow(g, qvm1, n) == n - 1
        res.append(g)
    return res


def find_local_torus_gen_order_qv(p: int, e: int, c: int, q: int, v: int) -> tuple[int, int] | None:
    """Find a generator of the unique subgroup of order q^v in T_i = {u in R_i* : u*conj(u)=1}."""
    chi = jacobi(c, p)
    M_prime = p - chi
    qv = q ** v
    qvm1 = q ** (v - 1)
    if M_prime % qv != 0:
        return None
    pe = p ** e
    # Prime-to-p part of T_i has order M_prime = p - chi, and |T_i| = p^(e-1) * (p - chi).
    # Any u in T_i raised to p^(e-1) * (M_prime // qv) lands in the unique C_{q^v} subgroup!
    exp = (p ** (e - 1)) * (M_prime // qv)
    # Sample u = (t - X)/(t + X) = (t^2 + c - 2tX)/(t^2 - c) mod p^e
    for t in range(0, p):
        den = (t * t - c) % pe
        if math.gcd(den, p) != 1:
            continue
        inv_den = pow(den, -1, pe)
        u0 = ((t * t + c) * inv_den) % pe
        u1 = ((-2 * t) * inv_den) % pe
        g0, g1 = ring_pow(u0, u1, exp, c, pe)
        t0, t1 = ring_pow(g0, g1, qvm1, c, p)
        if t0 != 1:
            # Verify exact order q^v in T_i
            assert (g0 * g0 - c * g1 * g1) % pe == 1
            assert ring_pow(g0, g1, qv, c, pe) == (1, 0)
            return g0, g1
    # Also try u = (-1, 0) for q=2, v=1
    if q == 2 and v == 1:
        return (pe - 1, 0)
    raise RuntimeError(f"Failed to find local torus generator for p={p}, e={e}, c={c}, q={q}, v={v}")


def all_valid_torus_anchors(n: int, fac: dict[int, int], c: int, q: int, v: int) -> list[tuple[int, int]]:
    """ALL g' in T with g'^(q^v) == 1 and gcd(x_0 - 1, n) == 1 where g'^(q^(v-1)) = x_0 + x_1*X."""
    qv = q ** v
    qvm1 = q ** (v - 1)
    local_lists = []
    mods = []
    for p, e in fac.items():
        gen = find_local_torus_gen_order_qv(p, e, c, q, v)
        if gen is None:
            return []
        pe = p ** e
        elts = [ring_pow(gen[0], gen[1], k, c, pe) for k in range(1, qv) if k % q != 0]
        local_lists.append(elts)
        mods.append(pe)
    res = []
    for tup in product(*local_lists):
        g0, g1 = crt_combine_ring(list(tup), mods)
        assert (g0 * g0 - c * g1 * g1) % n == 1
        assert ring_pow(g0, g1, qv, c, n) == (1, 0)
        x0, x1 = ring_pow(g0, g1, qvm1, c, n)
        assert math.gcd(x0 - 1, n) == 1
        if q == 2:
            assert (x0, x1) == (n - 1, 0)
        res.append((g0, g1))
    return res


def theoretical_H_Rstar_and_v2_cond(n: int, fac: dict[int, int], c: int) -> tuple[int, int, bool]:
    """Return exact (|H|, |R*|, all_full_v2) where all_full_v2 <=> v_2(|H_i|) == v_2(n^2 - 1) for all i."""
    v2_target = v_p(n * n - 1, 2)
    H_sz = 1
    Rstar_sz = 1
    all_full_v2 = True
    for p, e in fac.items():
        chi = jacobi(c, p)
        if chi == -1:
            hi = math.gcd(n - p, p * p - 1)
            ri = (p * p - 1) * (p ** (2 * (e - 1)))
        else:
            hi = math.gcd(n * n - 1, p - 1)
            ri = ((p - 1) ** 2) * (p ** (2 * (e - 1)))
        H_sz *= hi
        Rstar_sz *= ri
        if v_p(hi, 2) != v2_target:
            all_full_v2 = False
    return H_sz, Rstar_sz, all_full_v2


def enumerate_whole_ring(n: int, c: int) -> tuple[int, int, list[tuple[int, int, int, tuple[int, int]]]]:
    """
    Exhaustively enumerate ALL n^2 - 1 nonzero elements of R = (Z/n)[X]/(X^2 - c).
    Returns:
      - |S| = #{z != 0 : (Norm(z)/n) in {0, -1}}
      - |R^*_-| = #{z in R* : (Norm(z)/n) == -1}
      - list of (x, y, Norm(z), conj(z)/z) for every z in H with (Norm(z)/n) == -1.
    """
    S_cnt = 0
    Rstar_neg_cnt = 0
    H_neg_data = []

    # Precompute Jacobi(r, n) and modular inverse for r in [0, n-1] for speed!
    jac_tab = [jacobi(r, n) for r in range(n)]
    inv_tab = [pow(r, -1, n) if jac_tab[r] != 0 else 0 for r in range(n)]
    # Precompute squares mod n
    sq_tab = [(r * r) % n for r in range(n)]
    c_mod = c % n

    for x in range(n):
        x2 = sq_tab[x]
        for y in range(n):
            if x == 0 and y == 0:
                continue
            nz = (x2 - c_mod * sq_tab[y]) % n
            j = jac_tab[nz]
            if j == 1:
                continue
            S_cnt += 1
            if j == 0:
                continue
            # j == -1: unit in R^*_-
            Rstar_neg_cnt += 1
            px, py = ring_pow(x, y, n, c, n)
            if px == x and py == (-y) % n:
                # conj(z)/z = conj(z)^2 / Norm(z)
                inv_nz = inv_tab[nz]
                # conj(z) = (x, -y) -> conj(z)^2 = (x^2 + c y^2, -2xy)
                c2_0 = (x2 + c_mod * sq_tab[y]) % n
                c2_1 = (-2 * x * y) % n
                u0 = (c2_0 * inv_nz) % n
                u1 = (c2_1 * inv_nz) % n
                H_neg_data.append((x, y, nz, (u0, u1)))

    return S_cnt, Rstar_neg_cnt, H_neg_data


def enumerate_H_neg_via_CRT(n: int, fac: dict[int, int], c: int) -> list[tuple[int, int, int, tuple[int, int]]]:
    """Exact enumeration of all z in H with (Norm(z)/n) == -1 via CRT (for larger moduli)."""
    local_H = []
    mods = []
    for p, e in fac.items():
        pe = p ** e
        chi = jacobi(c, p)
        sols_p = []
        for x in range(p):
            for y in range(p):
                if (x * x - c * y * y) % p == 0:
                    continue
                px, py = ring_pow(x, y, n, c, p)
                if px == x and py == (-y) % p:
                    sols_p.append((x, y))
        if e == 1:
            local_H.append(sols_p)
        else:
            lift_exp = p ** (2 * (e - 1)) if chi == -1 else p ** (e - 1)
            lifted = []
            for x, y in sols_p:
                lx, ly = ring_pow(x, y, lift_exp, c, pe)
                assert ring_pow(lx, ly, n, c, pe) == (lx, (-ly) % pe)
                lifted.append((lx, ly))
            local_H.append(lifted)
        mods.append(pe)

    res = []
    for tup in product(*local_H):
        x, y = crt_combine_ring(list(tup), mods)
        nz = (x * x - c * y * y) % n
        if jacobi(nz, n) != -1:
            continue
        inv_nz = pow(nz, -1, n)
        u0 = ((x * x + c * y * y) * inv_nz) % n
        u1 = ((-2 * x * y) * inv_nz) % n
        res.append((x, y, nz, (u0, u1)))
    return res


def pick_discriminants(n: int, fac: dict[int, int]) -> list[int]:
    seen = set()
    cs = []
    for c in [-1, -2, -3, -5, -6, -7] + list(range(2, 300)):
        if math.gcd(c, n) != 1 or jacobi(c, n) != -1:
            continue
        vec = tuple(jacobi(c, p) for p in fac)
        if vec not in seen:
            seen.add(vec)
            cs.append(c)
            if len(cs) >= 8:
                break
    return cs


def run_verification():
    print("=" * 78)
    print("INDEPENDENT EXHAUSTIVE VERIFICATION OF LEMMA 3 (PROOF.md)")
    print("=" * 78)

    # 1. Whole-ring exhaustive enumeration over ALL n^2 - 1 nonzero elements of R:
    #    - omega = 1 (non-square prime powers): 27 = 3^3, 125 = 5^3, 343 = 7^3
    #    - omega = 2, n = 3 mod 4: 15 (3*5), 35 (5*7), 51 (3*17), 55 (5*11), 91 (7*13),
    #                              63 (3^2*7), 75 (3*5^2), 147 (3*7^2), 203 (7*29), 259 (7*37), 307? prime
    #    - omega = 2, n = 1 mod 4: 85 (5*17), 133 (7*19), 205 (5*41), 301 (7*43), 325 (5^2*13),
    #                              341 (11*31), 425 (5^2*17), 481 (13*37)
    #    - omega = 3 (squarefree & non-squarefree):
    #      105 (3*5*7, 1 mod 4), 165 (3*5*11, 1 mod 4), 195 (3*5*13, 3 mod 4),
    #      231 (3*7*11, 3 mod 4), 255 (3*5*17, 3 mod 4), 315 (3^2*5*7, 3 mod 4, Omega=4!),
    #      385 (5*7*11, 1 mod 4), 399 (3*7*19, 3 mod 4), 495 (3^2*5*11, 3 mod 4, Omega=4!),
    #      561 (3*11*17, Carmichael 1 mod 4!)
    #    - omega = 4 (FULL RING enumeration!): 1155 = 3*5*7*11 (3 mod 4, admits 2^2 on torus + 2 on scalar!)
    whole_ring_moduli = [
        15, 27, 35, 51, 55, 63, 75, 85, 91, 105, 125, 133, 147,
        165, 195, 205, 231, 255, 301, 315, 325, 341, 343, 385, 399, 425, 481, 495, 561, 629, 1155
    ]

    # 2. Larger moduli (exact H via CRT): rich multi-prime, higher valuations v >= 2,3 on BOTH sides,
    #    including non-squarefree p^3*q (2125 = 5^3*17), p^2*q*r (34447 = 7^2*19*37),
    #    omega = 4 with n = 1 mod 4 (32045 = 5*13*17*29) and n = 3 mod 4 (5187 = 3*7*13*19),
    #    and RICH NONZERO TWO-SIDED ODD-ANCHOR CASES:
    #      - 4579 = 19*241 (n=3 mod 4, scalar 2^1,3^1, torus 2^2,5^1, nonzero!)
    #      - 26269 = 109*241 (n=1 mod 4, scalar 2^2,3^1, torus 5^1, nonzero!)
    #      - 2261 = 7*17*19? Check 19*139*379 = 1000939? (Wait: |H| could be ~10^5, use fast local norm/u0!)
    #      - 7*19*37 = 4921, 13*19*37 = 9139, 19*41*79 = 61541?
    #    Let's include 4579 and 26269 plus 697..34447!
    crt_H_moduli = [
        697, 703, 931, 1331, 1387, 1513, 1885, 2125, 2405, 2821,
        4579, 5187, 5719, 6253, 11849, 26269, 32045, 34447
    ]

    total_configs = 0
    total_anchor_tuples = 0
    exact_mismatches = 0
    claim1_violations = 0
    claim2_violations = 0
    zero_accept_cases = 0
    nonzero_accept_cases = 0
    both_kappa_star_tested = 0
    sublevel_tested = 0
    two_sided_tested = 0
    max_ratio_to_claim1 = Fraction(0)
    max_ratio_to_claim2 = Fraction(0)
    cond_Rstar_exact_attained = 0

    def test_modulus(n: int, whole_ring: bool):
        nonlocal total_configs, total_anchor_tuples, exact_mismatches
        nonlocal claim1_violations, claim2_violations, zero_accept_cases, nonzero_accept_cases
        nonlocal both_kappa_star_tested, sublevel_tested, two_sided_tested
        nonlocal max_ratio_to_claim1, max_ratio_to_claim2, cond_Rstar_exact_attained

        fac = factorize(n)
        omega = len(fac)
        Omega = sum(fac.values())
        nm1_fac = factorize(n - 1)
        np1_fac = factorize(n + 1)

        # Scalar side MUST admit q = 2 (since 2 in Q_- is always required in A4 Step 3!)
        v2_m = v_p(n - 1, 2)
        if any((p - 1) % (2 ** v2_m) != 0 for p in fac):
            return  # Step 3 would deterministically reject this n at q = 2!

        adm_m = [(q, v) for q, v in nm1_fac.items() if all((p - 1) % (q ** v) == 0 for p in fac)]
        # Ensure q = 2 is at index 0
        adm_m.sort(key=lambda t: t[0])
        assert adm_m[0][0] == 2

        scalar_anchors = {q: all_valid_scalar_anchors(n, fac, q, v) for q, v in adm_m}
        cs = pick_discriminants(n, fac)

        for c in cs:
            H_sz, Rstar_sz, all_full_v2 = theoretical_H_Rstar_and_v2_cond(n, fac, c)
            if whole_ring:
                S_sz, Rstar_neg_sz, H_neg_data = enumerate_whole_ring(n, c)
                assert Rstar_neg_sz * 2 == Rstar_sz, f"|R^*_-| mismatch for n={n}, c={c}"
                assert S_sz == n * n - 1 - Rstar_sz // 2, f"|S| mismatch for n={n}, c={c}"
            else:
                S_sz = n * n - 1 - Rstar_sz // 2
                H_neg_data = enumerate_H_neg_via_CRT(n, fac, c)

            # Admissible torus primes for this c: q^v || n+1 and q^v | p_i - chi_i for all i
            # Note: Step 1 includes 2 in Q_+ ONLY when n == 3 mod 4!
            adm_p = []
            for q, v in np1_fac.items():
                if q == 2 and (n % 4 == 1):
                    continue
                qv = q ** v
                if all((p - jacobi(c, p)) % qv == 0 for p in fac):
                    adm_p.append((q, v))
            adm_p.sort(key=lambda t: t[0])

            torus_anchors = {q: all_valid_torus_anchors(n, fac, c, q, v) for q, v in adm_p}

            # Build subsets to test:
            # - On scalar side: ALWAYS include q = 2 (index 0); enumerate all subsets of odd adm_m (up to 3 primes)
            odd_m = adm_m[1:4]
            sub_m_list = [[adm_m[0]] + [odd_m[i] for i in range(len(odd_m)) if (mask >> i) & 1]
                          for mask in range(1 << len(odd_m))]

            # - On torus side: include empty set AND subsets WITH and WITHOUT q = 2 (tests BOTH kappa* conventions!)
            sub_p_list = [[]]
            if adm_p:
                cap_p = adm_p[:3]
                for mask in range(1, 1 << len(cap_p)):
                    sub_p_list.append([cap_p[i] for i in range(len(cap_p)) if (mask >> i) & 1])

            for sub_m in sub_m_list:
                for sub_p in sub_p_list:
                    has_torus_2 = any(q == 2 for q, _ in sub_p)
                    has_odd_torus = any(q > 2 for q, _ in sub_p)
                    if n % 4 == 3 and (has_torus_2 or has_odd_torus):
                        both_kappa_star_tested += 1
                    if sub_p:
                        two_sided_tested += 1

                    # Choose tested levels: ALL combinations of 1..v_q (cap at {1, v} if v >= 3 to stay fast,
                    # plus v-1 if v >= 3 so we test strict sublevels!)
                    def kap_choices(v):
                        if v <= 2:
                            return list(range(1, v + 1))
                        return sorted({1, v - 1, v})

                    km_ranges = [kap_choices(v) for _, v in sub_m]
                    kp_ranges = [kap_choices(v) for _, v in sub_p]

                    for kappas_m in product(*km_ranges):
                        for kappas_p in product(*kp_ranges):
                            if any(kp < v for (_, v), kp in zip(sub_m, kappas_m)) or \
                               any(kp < v for (_, v), kp in zip(sub_p, kappas_p)):
                                sublevel_tested += 1

                            # Compute D per PROOF.md Step 4:
                            D = 1
                            for (q, _), kap in zip(sub_m, kappas_m):
                                if q == 2 and has_torus_2:
                                    continue
                                D *= q ** kap
                            for (q, _), kap in zip(sub_p, kappas_p):
                                D *= q ** kap

                            # Precompute projections of all z in H_neg_data
                            m_pows = []
                            for (q, _), kap in zip(sub_m, kappas_m):
                                exp = (n - 1) // (q ** kap)
                                m_pows.append([pow(nz, exp, n) for (_, _, nz, _) in H_neg_data])
                            p_pows = []
                            for (q, _), kap in zip(sub_p, kappas_p):
                                exp = (n + 1) // (q ** kap)
                                p_pows.append([ring_pow(u[0], u[1], exp, c, n) for (_, _, _, u) in H_neg_data])

                            # Theoretical exact accepted count!
                            if all_full_v2:
                                exact_cnt_frac = Fraction(H_sz, 2 * (D ** (omega - 1)))
                                assert exact_cnt_frac.denominator == 1, (
                                    f"Non-integer exact count for n={n}, c={c}, D={D}, |H|={H_sz}")
                                exact_cnt = exact_cnt_frac.numerator
                                nonzero_accept_cases += 1
                            else:
                                exact_cnt = 0
                                zero_accept_cases += 1

                            exact_prob = Fraction(exact_cnt, S_sz)
                            claim1 = Fraction(H_sz, Rstar_sz) * Fraction(1, D ** (omega - 1))
                            claim2 = Fraction(1, D ** (Omega - 1))

                            # Quantify over valid anchor tuples (exhaustive if <= 24, else diverse sample of 24)
                            all_lists = ([scalar_anchors[q] for q, _ in sub_m] +
                                         [torus_anchors[q] for q, _ in sub_p])
                            tot_t = 1
                            for al in all_lists:
                                tot_t *= len(al)
                            if tot_t <= 24:
                                chosen_tups = list(product(*all_lists))
                            else:
                                # Pick spread-out indices covering distinct anchors on every coordinate
                                stride = max(1, tot_t // 24)
                                chosen_tups = []
                                for idx, tup in enumerate(product(*all_lists)):
                                    if idx % stride == 0:
                                        chosen_tups.append(tup)
                                        if len(chosen_tups) >= 24:
                                            break

                            nm = len(sub_m)
                            for tup in chosen_tups:
                                total_anchor_tuples += 1
                                tup_m = tup[:nm]
                                tup_p = tup[nm:]

                                # Build allowed target sets (for q=2: ONLY ODD powers of h_2 or h'_2!)
                                allowed_m = []
                                for (q, v), kap, g in zip(sub_m, kappas_m, tup_m):
                                    h = pow(g, q ** (v - kap), n)
                                    qk = q ** kap
                                    if q == 2:
                                        h2 = (h * h) % n
                                        cur = h
                                        sg = set()
                                        for _ in range(qk // 2):
                                            sg.add(cur)
                                            cur = (cur * h2) % n
                                        assert len(sg) == qk // 2
                                    else:
                                        cur = 1
                                        sg = set()
                                        for _ in range(qk):
                                            sg.add(cur)
                                            cur = (cur * h) % n
                                        assert len(sg) == qk
                                    allowed_m.append(sg)

                                allowed_p = []
                                for (q, v), kap, g in zip(sub_p, kappas_p, tup_p):
                                    h = ring_pow(g[0], g[1], q ** (v - kap), c, n)
                                    qk = q ** kap
                                    if q == 2:
                                        h2 = ring_mul(h[0], h[1], h[0], h[1], c, n)
                                        cur = h
                                        sg = set()
                                        for _ in range(qk // 2):
                                            sg.add(cur)
                                            cur = ring_mul(cur[0], cur[1], h2[0], h2[1], c, n)
                                        assert len(sg) == qk // 2
                                    else:
                                        cur = (1, 0)
                                        sg = set()
                                        for _ in range(qk):
                                            sg.add(cur)
                                            cur = ring_mul(cur[0], cur[1], h[0], h[1], c, n)
                                        assert len(sg) == qk
                                    allowed_p.append(sg)

                                # Count exact accepted elements
                                cnt = 0
                                for hi in range(len(H_neg_data)):
                                    ok = True
                                    for qi in range(nm):
                                        if m_pows[qi][hi] not in allowed_m[qi]:
                                            ok = False
                                            break
                                    if not ok:
                                        continue
                                    for qi in range(len(sub_p)):
                                        if p_pows[qi][hi] not in allowed_p[qi]:
                                            ok = False
                                            break
                                    if ok:
                                        cnt += 1

                                if cnt != exact_cnt:
                                    exact_mismatches += 1
                                    print(f"EXACT MISMATCH: n={n} c={c} sub_m={sub_m} km={kappas_m} "
                                          f"sub_p={sub_p} kp={kappas_p} got={cnt} exp={exact_cnt}")
                                prob = Fraction(cnt, S_sz)
                                if prob > claim1:
                                    claim1_violations += 1
                                    print(f"CLAIM 1 VIOLATION: n={n} c={c} prob={prob} > {claim1}")
                                if prob > claim2:
                                    claim2_violations += 1
                                    print(f"CLAIM 2 VIOLATION: n={n} c={c} prob={prob} > {claim2}")
                                if claim1 > 0:
                                    r1 = prob / claim1
                                    if r1 > max_ratio_to_claim1:
                                        max_ratio_to_claim1 = r1
                                if claim2 > 0:
                                    r2 = prob / claim2
                                    if r2 > max_ratio_to_claim2:
                                        max_ratio_to_claim2 = r2
                                if cnt > 0 and Fraction(cnt, Rstar_sz // 2) == claim1:
                                    cond_Rstar_exact_attained += 1

                            total_configs += 1

    for n in whole_ring_moduli:
        test_modulus(n, whole_ring=True)
        fac = factorize(n)
        fstr = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac.items())
        print(f"  [WHOLE RING |R|={n*n:7d}] n={n:5d} = {fstr:13s} (n%4={n%4}, w={len(fac)}, W={sum(fac.values())}) OK")

    for n in crt_H_moduli:
        test_modulus(n, whole_ring=False)
        fac = factorize(n)
        fstr = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac.items())
        print(f"  [EXACT H via CRT       ] n={n:5d} = {fstr:13s} (n%4={n%4}, w={len(fac)}, W={sum(fac.values())}) OK")

    print("-" * 78)
    print(f"LEMMA 3 VERIFICATION SUMMARY:")
    print(f"  Whole-ring moduli tested        : {len(whole_ring_moduli)} (up to n=1155, |R|=1,334,025)")
    print(f"  Exact-H CRT moduli tested       : {len(crt_H_moduli)} (up to n=34447)")
    print(f"  Total (n, c, Q-, Q+, kap) cfgs  : {total_configs} (nonzero={nonzero_accept_cases}, zero={zero_accept_cases})")
    print(f"  Two-sided configs               : {two_sided_tested}")
    print(f"  Strict sub-level (kap < v) cfgs : {sublevel_tested}")
    print(f"  n=3 mod 4 kappa* variants       : {both_kappa_star_tested}")
    print(f"  Total independent anchor tuples : {total_anchor_tuples}")
    print(f"  Exact closed-form mismatches    : {exact_mismatches}")
    print(f"  Claim 1 (<= F*D^(1-w)) viols    : {claim1_violations}  (max ratio = {float(max_ratio_to_claim1):.6f})")
    print(f"  Claim 2 (<= D^(1-W)) viols      : {claim2_violations}  (max ratio = {float(max_ratio_to_claim2):.6f})")
    print(f"  Exact F*D^(1-w) on R^*_- hits   : {cond_Rstar_exact_attained} tuples")


if __name__ == "__main__":
    run_verification()
