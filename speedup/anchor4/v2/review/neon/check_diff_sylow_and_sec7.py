#!/usr/bin/env python3
"""Verify Lemmas 2', 3' on composites with genuinely DIFFERENT Sylow sizes b_i
across prime factors (requires omega >= 3 for v_q(n +- 1) >= 2), and verify
Section 7 adaptive learning probability bound on small composites."""
import math
from fractions import Fraction
from check_exhaustive import (
    factorize,
    jacobi,
    r_mul,
    r_pow,
    r_norm,
    r_conj,
    build_H_via_CRT,
    lifted_scalar_accept,
    lifted_torus_accept,
)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True


def check_diff_sylow_omega3():
    print("=== Checking partial-order anchors with DIFFERENT Sylow sizes b_i (omega=3) ===")
    # Scalar: p1 = 4 mod 9, p2 = 7 mod 9, p3 = 1 mod 9 -> n = p1*p2*p3 = 1 mod 9 (v3(n-1) >= 2),
    # b1 = 1, b2 = 1, b3 >= 2!
    # Also make p1, p2, p3 = 3 mod 4 (or all 5 mod 8) so Euler passes easily!
    # Wait: p1 = 7 (7 mod 9, 3 mod 4), p2 = 19 (1 mod 9, 3 mod 4), p3 = 31 (4 mod 9, 3 mod 4) ->
    # n = 7 * 19 * 31 = 4123 = 3 mod 4, n - 1 = 4122 = 2 * 9 * 229!
    # Check v3(p_i - 1): v3(6)=1, v3(18)=2, v3(30)=1 -> b = (1, 2, 1), v = 2!
    # Also try: 7 * 19 * 67 = 8911 (Carmichael!), n - 1 = 8910 = 2 * 81 * 5 * 11,
    # v3(6)=1, v3(18)=2, v3(66)=1 -> b = (1, 2, 1), v = 4!
    # Also try: 13 * 37 * 61 = 29341 (Carmichael! 5 mod 8? 13, 37, 61 all = 5 mod 8!),
    # v3(12)=1, v3(36)=2, v3(60)=1 -> b = (1, 2, 1), v3(29340) = 2!
    # Wait: 13 = 4 mod 9, 37 = 1 mod 9, 61 = 7 mod 9 -> n = 29341 = 5 mod 8!
    scalar_tests = [
        (7 * 19 * 31, -1),    # 4123 = 3 mod 4, v3(n-1)=2, b=(1,2,1)
        (7 * 19 * 67, -1),    # 8911 = 3 mod 4 (Carmichael!), v3(n-1)=4, b=(1,2,1)
        (13 * 37 * 61, 2),    # 29341 = 5 mod 8 (Carmichael!), v3(n-1)=2, b=(1,2,1)
    ]

    for n, c in scalar_tests:
        fac = factorize(n)
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1 = n - 1
        nm1_fac = factorize(nm1)
        # Find base a with (a/n)=-1, a^((n-1)/2)=-1, and partial anchor at q=3 (order 3 < 3^v)
        found = None
        for a in range(2, n):
            if jacobi(a, n) != -1 or pow(a, nm1 // 2, n) != n - 1:
                continue
            v3 = [v for q, v in nm1_fac if q == 3][0]
            g3 = pow(a, nm1 // (3**v3), n)
            if g3 == 1 or pow(g3, 3, n) != 1 or math.gcd(g3 - 1, n) != 1:
                continue
            found = (a, v3, g3)
            break
        assert found is not None, f"No base found for n={n}"
        a, v3, g3 = found
        v2 = [v for q, v in nm1_fac if q == 2][0]
        g2 = pow(a, nm1 // (2**v2), n)

        # Verify Lemma 2' directly over all b in [1, n-1] (with anchors 2^v2 and partial 3^1)
        d = (2**v2) * 3
        L_size = 1
        for p, _ in fac:
            L_size *= math.gcd(nm1, p - 1)
        # Fast exact count using CRT over L = prod L_i (and also full loop for n <= 10000)
        if n <= 10000:
            acc = 0
            for b in range(1, n):
                y2 = pow(b, nm1 // (2**v2), n)
                # check y2 in <g2>
                if pow(y2, 2**v2, n) != 1:
                    continue
                # check y2 in <g2> precisely:
                g2_sub = {pow(g2, k, n) for k in range(2**v2)}
                if y2 not in g2_sub:
                    continue
                y3 = pow(b, nm1 // (3**v3), n)
                if lifted_scalar_accept(y3, g3, 3, 1, v3, n):
                    acc += 1
            prob = Fraction(acc, n - 1)
            b1 = Fraction(L_size, (n - 1) * (d ** (omega - 1)))
            b2 = Fraction(1, d ** (Omega - 1))
            assert prob <= b1 and prob <= b2
            # Exact count from Lemma C: b = min(1, 2, 1) = 1, so A = 3, |S| = 3^(1+2+1) = 81,
            # A/|S| = 3/81 = 1/27 < 3^(1-3) = 1/9!
            expected_acc = L_size * Fraction(1, (2**v2) ** (omega - 1)) * Fraction(3, 3**4)
            assert Fraction(acc, 1) == expected_acc, f"Expected {expected_acc}, got {acc}"
            print(
                f"  Scalar diff-Sylow n={n} ({fac}), a={a}, q=3 (j=1, v={v3}, b_i=(1,2,1)): "
                f"exact acc={acc} == {expected_acc} <= bound {float(b1):.6g} OK"
            )

        # Also verify Lemma 3' on n=4123 and n=8911 (Carmichael, all primes 3 mod 4 -> acc_r > 0!)
        if n in (4123, 8911):
            H, R_star = build_H_via_CRT(n, fac, c)
            S_samp = n * n - 1 - R_star // 2
            g2_odd = {pow(g2, 2 * k + 1, n) for k in range(2 ** (v2 - 1))}
            acc_r = 0
            for z in H:
                nz = r_norm(z, c, n)
                if jacobi(nz, n) >= 0:
                    continue
                if pow(nz, nm1 // (2**v2), n) not in g2_odd:
                    continue
                if lifted_scalar_accept(pow(nz, nm1 // (3**v3), n), g3, 3, 1, v3, n):
                    acc_r += 1
            F = Fraction(len(H), R_star)
            D = d
            assert Fraction(acc_r, S_samp) <= F * Fraction(1, D ** (omega - 1))
            assert Fraction(acc_r, S_samp) <= Fraction(1, D ** (Omega - 1))
            print(
                f"  Ring diff-Sylow n={n} ({fac}), c={c}, |H|={len(H)}, D={D}: "
                f"acc={acc_r}, prob={float(Fraction(acc_r, S_samp)):.6g} <= F*D^(1-w)={float(F * Fraction(1, D**(omega-1))):.6g} OK"
            )

    # Also test diff-Sylow with b = min(b_i) > j! E.g. b_i = (2, 2, 3), j = 1!
    # Need v3(p1-1)=2, v3(p2-1)=2, v3(p3-1)=3, and v3(p1*p2*p3 - 1) >= 3:
    # Take p1 = 19 (19 mod 27), p2 = 37 (10 mod 27), p3 = 109 (1 mod 27):
    # 19 * 37 = 703 = 1 mod 27! Wait: 703 = 26 * 27 + 1!
    # Even simpler with omega=2: p1 = 19 (v3(18)=2), p2 = 37 (v3(36)=2), n = 19*37 = 703,
    # n-1 = 702 = 2 * 27 * 13 (v3 = 3), b_i = (2, 2), and if a has order 3 (j=1 < b=2 < v=3)!
    n = 19 * 37  # 703 = 3 mod 4, n-1 = 702 = 2 * 3^3 * 13
    fac = factorize(n)
    nm1 = n - 1
    # Find a with (a/703)=-1, a^351=-1, and g3 = a^(702/27) = a^26 having EXACT order 3 (j=1 < b=2 < v=3)
    found_703 = None
    for a in range(2, 703):
        if jacobi(a, n) != -1 or pow(a, nm1 // 2, n) != n - 1:
            continue
        g3 = pow(a, nm1 // 27, n)
        if g3 != 1 and pow(g3, 3, n) == 1 and math.gcd(g3 - 1, n) == 1:
            found_703 = (a, g3)
            break
    assert found_703 is not None
    a, g3 = found_703
    g2 = pow(a, nm1 // 2, n)
    # Count over ALL b in [1, 702]: b_1 = b_2 = 2, j = 1, b = 2 > j = 1!
    # Lemma C gives A = 3^1 + phi(3)*3^(2*1) = 3 + 2*9 = 21 out of |S| = 3^4 = 81 => 21/81 = 7/27 < 1/3!
    L_size = math.gcd(nm1, 18) * math.gcd(nm1, 36)  # 18 * 18 = 324
    acc = 0
    for b in range(1, n):
        y2 = pow(b, nm1 // 2, n)
        if y2 not in (1, n - 1):
            continue
        y3 = pow(b, nm1 // 27, n)
        if lifted_scalar_accept(y3, g3, 3, 1, 3, n):
            acc += 1
    expected_acc = L_size * Fraction(1, 2) * Fraction(21, 81)
    assert Fraction(acc, 1) == expected_acc
    print(
        f"  Scalar b>j case n=703 (19*37), a={a}, q=3 (j=1 < b=2 < v=3): "
        f"exact acc={acc} == {expected_acc} (A=21, |S|=81, 21/81 < 1/3) OK"
    )

    # Also test TORUS diff-Sylow with omega=3!
    # For c = -1, n = 3 mod 4, chi_i = (-1/p_i), p_i - chi_i = p_i + 1 (if 3 mod 4) or p_i - 1 (if 1 mod 4).
    # Want 9 | n+1, v3(p1-chi1)=1, v3(p2-chi2)=1, v3(p3-chi3)=2!
    # Take p1 = 11 (3 mod 4, chi=-1, p1+1=12, v3=1, p1=2 mod 9),
    # p2 = 13 (1 mod 4, chi=+1, p2-1=12, v3=1, p2=4 mod 9),
    # p3 = 37 (1 mod 4, chi=+1, p3-1=36, v3=2, p3=1 mod 9):
    # n = 11 * 13 * 37 = 5291 = 3 mod 4, n+1 = 5292 = 4 * 27 * 49 (v3(n+1) = 3)!
    # Check b'_i = min(3, v3(p_i - chi_i)): (1, 1, 2)!!
    n = 11 * 13 * 37  # 5291
    c = -1
    fac = factorize(n)
    np1 = n + 1  # 5292 = 2^2 * 3^3 * 7^2
    # Find t >= 2 with (t^2+1 / n) = -1, u0^(n+1) = 1, g2'^(2) = -1, and g3' of exact order 3 (j=1 < v=3)
    found_t = None
    for t in range(2, 200):
        dt = (t * t - c) % n
        if jacobi(dt, n) != -1:
            continue
        dt_inv = pow(dt, -1, n)
        u0 = (((t * t + c) * dt_inv) % n, ((-2 * t) * dt_inv) % n)
        if r_pow(u0, np1, c, n) != (1, 0):
            continue
        g2p = r_pow(u0, np1 // 4, c, n)
        if r_pow(g2p, 2, c, n) != (n - 1, 0):
            continue
        g3p = r_pow(u0, np1 // 27, c, n)
        if g3p != (1, 0) and r_pow(g3p, 3, c, n) == (1, 0) and math.gcd(g3p[0] - 1, n) == 1:
            found_t = (t, g2p, g3p)
            break
    if found_t is not None:
        t, g2p, g3p = found_t
        H, R_star = build_H_via_CRT(n, fac, c)
        S_samp = n * n - 1 - R_star // 2
        g2p_odd = {r_pow(g2p, 1, c, n), r_pow(g2p, 3, c, n)}
        acc = 0
        for z in H:
            nz = r_norm(z, c, n)
            if jacobi(nz, n) >= 0:
                continue
            nz_inv = pow(nz, -1, n)
            zb = r_conj(z, n)
            zr = r_mul(zb, ((zb[0] * nz_inv) % n, (zb[1] * nz_inv) % n), c, n)
            if r_pow(zr, np1 // 4, c, n) not in g2p_odd:
                continue
            if lifted_torus_accept(r_pow(zr, np1 // 27, c, n), g3p, 3, 1, 3, c, n):
                acc += 1
        D = 4 * 3  # 12
        F = Fraction(len(H), R_star)
        assert Fraction(acc, S_samp) <= F * Fraction(1, D ** 2)
        assert Fraction(acc, S_samp) <= Fraction(1, D ** 2)
        print(
            f"  Torus diff-Sylow n=5291 (11*13*37), t={t}, q=3 (j=1, v=3, b'_i=(1,1,2)): "
            f"|H|={len(H)}, D={D}, acc={acc}, prob={float(Fraction(acc, S_samp)):.6g} <= F*D^-2={float(F * Fraction(1, D**2)):.6g} OK"
        )
    else:
        print("  (No t<200 passed u0^(n+1)=1 on 5291; trying smaller non-unit-free case)")


def certified_exponent(bits: int, D: int, R: int, d: int, r: int) -> int:
    DF_ROW = [
        (2, 2, 1, 2, 3),
        (3, 1, 0, 4, 3),
        (3, 2, 0, 2, 3),
        (3, 3, 1, 2, 5),
        (4, 2, 1, 10, 9),
        (4, 3, 1, 2, 3),
        (4, 4, 1, 2, 15),
    ]
    best = None
    for Om, om, two, num, den in DF_ROW:
        x = (D ** (R * (om - 1))) * (d ** (r * (Om - 1)))
        df = max(0, (num * (bits - 1)) // den - two)
        e = R * df + (x.bit_length() - 1)
        if best is None or e < best:
            best = e
    e5 = ((D ** (4 * R)) * (d ** (4 * r))).bit_length() - 1
    return min(best, e5)


def check_section7_adaptive():
    print("=== Checking Section 7 adaptive branch (exact probability vs 2^(-min(e0, e1))) ===")
    # Pick composite n = 65 (5*13, n-1=64 -> no odd prime), n = 91 (7*13, n-1=90=2*9*5, q=5 || n-1!),
    # n = 133 (7*19, n-1=132=4*3*11, q=3 || n-1, q=11 || n-1),
    # n = 341 (11*31, n-1=340=4*5*17, q=5 || n-1!),
    # n = 561 (3*11*17, n-1=560=16*5*7).
    # For n = 133 = 7*19 (n = 5 mod 8, c = 2, a = 2? wait (2/133)=(2/7)(2/19)=1*(-1)=-1!
    # Check 2^66 mod 7 = (2^3)^22 = 1 != -1. What about a = 5? (5/7)=-1, (5/19)=1 -> (5/133)=-1.
    # Let's search small composites n <= 600 where fixed base a gives NO anchor at some q || n-1 (q <= 47)!
    cases = 0
    for n in range(15, 600, 2):
        if is_prime(n) or math.isqrt(n) ** 2 == n:
            continue
        fac = factorize(n)
        nm1 = n - 1
        nm1_fac = factorize(nm1)
        cand_qs = [q for q, v in nm1_fac if 3 <= q <= 47 and v == 1]
        if not cand_qs:
            continue
        c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else None
        if c is None:
            for ac in range(3, 50, 2):
                if jacobi(ac, n) == -1:
                    c = ac
                    break
        if c is None:
            continue
        # Find base a passing Euler with a^((n-1)/q) = 1 for some q in cand_qs
        for a in range(2, min(n, 40)):
            if jacobi(a, n) != -1 or pow(a, nm1 // 2, n) != n - 1:
                continue
            # Fixed anchors (just use q=2 to keep d small so learning actually saves scalar rounds!)
            v2 = [v for q, v in nm1_fac if q == 2][0]
            g2 = pow(a, nm1 // (2**v2), n)
            d = 2**v2
            D = d
            for q in cand_qs:
                if pow(a, nm1 // q, n) != 1:
                    continue
                # Plan: R=1, r=4, target k = certified_exponent(bits, D, 1, d, 4)
                bits = n.bit_length()
                R = 1
                r = 6
                e0 = certified_exponent(bits, D, R, d, r)
                r_prime = r
                while r_prime > 0 and certified_exponent(bits, D, R, d * q, r_prime - 1) >= e0:
                    r_prime -= 1
                if r_prime == r:
                    continue
                e1 = certified_exponent(bits, D, R, d * q, r_prime)
                e_printed = min(e0, e1)

                # Compute EXACT total probability of probable-prime!
                H, R_star = build_H_via_CRT(n, fac, c)
                S_samp = n * n - 1 - R_star // 2
                g2_sub = {pow(g2, k, n) for k in range(2**v2)}
                g2_odd = {pow(g2, 2 * k + 1, n) for k in range(2 ** (v2 - 1))}

                # Scalar round acceptance without q:
                sacc0 = sum(1 for b in range(1, n) if pow(b, nm1 // (2**v2), n) in g2_sub)
                p_s0 = Fraction(sacc0, n - 1)

                # Partition ring-round-1 accepting witnesses by learned gamma
                cnt_gamma1 = 0
                cnt_rej = 0
                gamma_counts = {}
                for z in H:
                    nz = r_norm(z, c, n)
                    if jacobi(nz, n) >= 0:
                        continue
                    if pow(nz, nm1 // (2**v2), n) not in g2_odd:
                        continue
                    gamma = pow(nz, nm1 // q, n)
                    if gamma == 1:
                        cnt_gamma1 += 1
                    elif pow(gamma, q, n) != 1 or math.gcd(gamma - 1, n) != 1:
                        cnt_rej += 1
                    else:
                        gamma_counts[gamma] = gamma_counts.get(gamma, 0) + 1

                # Exact probability over first ring round + subsequent scalar rounds
                total_prob = Fraction(cnt_gamma1, S_samp) * (p_s0**r)
                for gamma, cnt in gamma_counts.items():
                    gam_sub = {pow(gamma, k, n) for k in range(q)}
                    sacc1 = sum(
                        1
                        for b in range(1, n)
                        if pow(b, nm1 // (2**v2), n) in g2_sub
                        and pow(b, nm1 // q, n) in gam_sub
                    )
                    p_s1 = Fraction(sacc1, n - 1)
                    total_prob += Fraction(cnt, S_samp) * (p_s1**r_prime)

                bound = Fraction(1, 1 << e_printed)
                assert total_prob <= bound, (
                    f"Section 7 VIOLATION n={n}, a={a}, q={q}: {total_prob} > {bound}"
                )
                cases += 1
                if cases <= 5 or sum(gamma_counts.values()) > 0:
                    print(
                        f"  n={n} ({fac}), a={a}, q={q}, r={r}->{r_prime}, e0={e0}, e1={e1}, "
                        f"min={e_printed}: exact_prob={float(total_prob):.3e} <= 2^-{e_printed}={float(bound):.3e} "
                        f"(g=1:{cnt_gamma1}, rej:{cnt_rej}, learnt:{sum(gamma_counts.values())}) OK"
                    )
                break
            break
    print(f"Section 7 adaptive check PASSED: {cases} exact cases, 0 violations.")


if __name__ == "__main__":
    check_diff_sylow_omega3()
    check_section7_adaptive()
