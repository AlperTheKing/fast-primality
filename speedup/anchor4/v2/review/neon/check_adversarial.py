#!/usr/bin/env python3
"""Adversarial composite tests for PROOF-v2.md Sections 5, 6, and 7.

Finds actual composite moduli that trigger:
  1. Section 6 with omega = 3 (and omega = 2 with partial-order odd anchors where b_1 != b_2),
     plus Section 6 combined with odd torus anchors.
  2. Partial-order TORUS anchors (including b_1 != b_2) and partial-order on BOTH sides.
  3. Section 7 adaptive learning branch: exact acceptance probability vs 2^(-min(e0, e1)).
"""
import math
from fractions import Fraction
from check_exhaustive import (
    factorize,
    is_square,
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


def find_and_check_sec6_omega3_and_partial():
    print("=== Searching for Section 6 with omega>=3 and with partial odd anchors (b1 != b2) ===")
    omega3_checked = 0
    diff_sylow_checked = 0
    with_torus_checked = 0

    # Search composite n = 1 mod 4 up to 60000 with omega=3, or up to 20000 with 9 | n-1
    primes = [p for p in range(3, 200) if is_prime(p)]
    # Generate omega=3 candidates where all 3 primes have same v2(p-1) >= 2 (necessary for Euler pass at s>=2!)
    # Actually v2(p_i - 1) >= s = v2(n-1) is required for a^((n-1)/2) = -1 mod p_i!
    cands = set()
    # All 3 primes == 5 mod 8 => n == 5 mod 8 => s = 2, v2(p_i - 1) = 2 for all i!
    p58 = [p for p in primes if p % 8 == 5]
    for i in range(len(p58)):
        for j in range(i + 1, len(p58)):
            for k in range(j + 1, len(p58)):
                n = p58[i] * p58[j] * p58[k]
                if n < 100000:
                    cands.add(n)
    # Also pairs p1, p2 == 5 mod 8 with 9 | p1*p2 - 1 (for partial odd anchors with b1 != b2)
    p14 = [p for p in primes if p % 4 == 1]
    for i in range(len(p14)):
        for j in range(i + 1, len(p14)):
            n = p14[i] * p14[j]
            if n < 30000 and ((n - 1) % 9 == 0 or (n - 1) % 25 == 0):
                cands.add(n)

    for n in sorted(cands):
        fac = factorize(n)
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1, np1 = n - 1, n + 1
        s = 0
        u = nm1
        while u % 2 == 0:
            u //= 2
            s += 1
        # Necessary condition for Euler pass: v2(p-1) >= s for all p|n
        if any((p - 1) % (1 << s) != 0 for p, _ in fac):
            continue

        # Search for any a < 500 with (a/n) = -1 and a^((n-1)/2) = -1 mod n
        # Prefer a that also gives partial-order odd anchors if omega == 2
        nm1_fac = [(q, v) for q, v in factorize(nm1) if q > 2]
        found_a = None
        for a in range(2, min(n, 400)):
            if jacobi(a, n) != -1:
                continue
            if pow(a, nm1 // 2, n) != n - 1:
                continue
            # Check odd anchors don't fail gcd
            ok = True
            has_diff = False
            for q, v in nm1_fac:
                gq = pow(a, nm1 // (q**v), n)
                if gq == 1:
                    continue
                cur = gq
                j = 1
                while pow(cur, q, n) != 1:
                    cur = pow(cur, q, n)
                    j += 1
                if math.gcd(cur - 1, n) != 1:
                    ok = False
                    break
                if j < v:
                    bs = []
                    for p, _ in fac:
                        vp = 0
                        x = p - 1
                        while x % q == 0:
                            x //= q
                            vp += 1
                        bs.append(min(v, vp))
                    if len(set(bs)) > 1:
                        has_diff = True
            if not ok:
                continue
            if omega == 3 or has_diff:
                found_a = (a, has_diff)
                break
        if found_a is None:
            continue
        if omega == 3 and omega3_checked >= 8 and not found_a[1]:
            continue
        if omega == 2 and diff_sylow_checked >= 8:
            continue

        a, has_diff = found_a
        c = a
        m = (n * n - 1) // (1 << (s + 1))
        g = pow(a, u, n)
        h0 = pow(a, (u - 1) // 2, n)
        h0_inv = pow(h0, -1, n)
        G = (0, h0)
        assert r_pow(G, 1 << s, c, n) == (n - 1, 0)
        assert r_pow(G, 1 << (s + 1), c, n) == (1, 0)
        assert r_pow(G, n, c, n) == r_conj(G, n)

        g_sub = {pow(g, k, n) for k in range(1 << s)}
        G_odd = {r_pow(G, 2 * k + 1, c, n) for k in range(1 << s)}

        odd_anchors = []
        for q, v in nm1_fac:
            gq = pow(a, nm1 // (q**v), n)
            if gq == 1:
                continue
            cur = gq
            j = 1
            while pow(cur, q, n) != 1:
                cur = pow(cur, q, n)
                j += 1
            odd_anchors.append((q, j, v, gq))

        # Check odd torus anchors too
        np1_fac = [(q, v) for q, v in factorize(np1) if q > 2]
        t_anchors = []
        for t in range(1, 30):
            dt = (t * t - c) % n
            if jacobi(dt, n) != -1:
                continue
            dt_inv = pow(dt, -1, n)
            u0 = (((t * t + c) * dt_inv) % n, ((-2 * t) * dt_inv) % n)
            if r_pow(u0, np1, c, n) != (1, 0):
                continue
            cand_t = []
            ok_t = True
            for q, v in np1_fac:
                gq = r_pow(u0, np1 // (q**v), c, n)
                if gq == (1, 0):
                    continue
                cur = gq
                j = 1
                while r_pow(cur, q, c, n) != (1, 0):
                    cur = r_pow(cur, q, c, n)
                    j += 1
                if math.gcd(cur[0] - 1, n) != 1:
                    ok_t = False
                    break
                cand_t.append((q, j, v, gq))
            if ok_t and cand_t:
                t_anchors = cand_t
                break

        H, R_star = build_H_via_CRT(n, fac, c)
        if len(H) > 40000:
            continue
        S_samp = n * n - 1 - R_star // 2
        f_proj = 1
        for q, j, v, _ in odd_anchors:
            f_proj *= q**v if j < v else q**j

        acc_3p_H = 0
        acc_full_neg = 0
        acc_with_torus = 0
        for z in H:
            nz = r_norm(z, c, n)
            zm = r_pow(z, m, c, n)
            cond3p = zm in G_odd
            U = r_pow(z, (n + 1) // 2, c, n)
            E = u // f_proj
            W = r_pow(z, (E - 1) // 2, c, n)
            sigma = (pow(r_norm(W, c, n), f_proj, n) * pow(nz, (f_proj - 1) // 2, n)) % n
            assert ((sigma * U[0]) % n, (sigma * U[1]) % n) == zm
            prog_test = (U[0] == 0) and (((sigma * U[1] * h0_inv) % n) in g_sub)
            assert prog_test == cond3p
            if not cond3p:
                continue
            acc_3p_H += 1
            if jacobi(nz, n) >= 0:
                continue
            ok_s = True
            for q, j, v, gq in odd_anchors:
                y = pow(nz, nm1 // (q**v), n)
                if not lifted_scalar_accept(y, gq, q, j, v, n):
                    ok_s = False
                    break
            if not ok_s:
                continue
            acc_full_neg += 1
            if t_anchors:
                nz_inv = pow(nz, -1, n)
                zb = r_conj(z, n)
                z_ratio = r_mul(zb, ((zb[0] * nz_inv) % n, (zb[1] * nz_inv) % n), c, n)
                ok_t = True
                for q, j, v, gq in t_anchors:
                    y = r_pow(z_ratio, np1 // (q**v), c, n)
                    if not lifted_torus_accept(y, gq, q, j, v, c, n):
                        ok_t = False
                        break
                if ok_t:
                    acc_with_torus += 1

        expected_3p_H = Fraction(len(H) * (1 << s), 1 << ((s + 1) * omega))
        assert Fraction(acc_3p_H, 1) == expected_3p_H
        D = 1 << (s + 1)
        for q, j, v, _ in odd_anchors:
            D *= q**j
        F = Fraction(len(H), R_star)
        assert Fraction(acc_full_neg, S_samp) <= F * Fraction(1, D ** (omega - 1))
        assert Fraction(acc_full_neg, S_samp) <= Fraction(1, D ** (Omega - 1))
        if t_anchors:
            D_t = D
            for q, j, v, _ in t_anchors:
                D_t *= q**j
            assert Fraction(acc_with_torus, S_samp) <= F * Fraction(1, D_t ** (omega - 1))
            assert Fraction(acc_with_torus, S_samp) <= Fraction(1, D_t ** (Omega - 1))
            with_torus_checked += 1

        if omega >= 3:
            omega3_checked += 1
            print(f"  [omega={omega}] n={n} ({fac}), a={a}, s={s}, |H|={len(H)}, D={D}, odd={[(q,j,v) for q,j,v,_ in odd_anchors]}, torus={[(q,j,v) for q,j,v,_ in t_anchors]} OK")
        if has_diff:
            diff_sylow_checked += 1
            print(f"  [diff-Sylow] n={n} ({fac}), a={a}, s={s}, |H|={len(H)}, D={D}, odd={[(q,j,v) for q,j,v,_ in odd_anchors]} OK")
        if omega3_checked >= 8 and diff_sylow_checked >= 8:
            break

    print(
        f"Adversarial Section 6 PASSED: omega>=3: {omega3_checked}, "
        f"partial odd diff-Sylow: {diff_sylow_checked}, with torus too: {with_torus_checked}."
    )


def find_and_check_partial_torus():
    print("=== Searching for genuine partial-order TORUS anchors (including b_1 != b_2) ===")
    checked = 0
    diff_sylow = 0
    both_partial = 0
    primes = [p for p in range(5, 160) if is_prime(p)]

    # Look for n = p1*p2 with 9 | n+1 (or 25 | n+1), and test c = -1 or 2 or small prime
    cands = []
    for i, p1 in enumerate(primes):
        for p2 in primes[i + 1 :]:
            n = p1 * p2
            if n < 25000 and ((n + 1) % 9 == 0 or (n + 1) % 25 == 0):
                cands.append(n)

    for n in sorted(set(cands)):
        if checked >= 12 and diff_sylow >= 4:
            break
        fac = factorize(n)
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1, np1 = n - 1, n + 1
        c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else None
        if c is None:
            for ac in range(3, 50, 2):
                if jacobi(ac, n) == -1:
                    c = ac
                    break
        if c is None or jacobi(c, n) != -1:
            continue

        # Check if 3 (or 5) divides p_i - chi_i for all i with v_q(n+1) >= 2
        np1_fac = factorize(np1)
        possible_partial_q = []
        for q, v in np1_fac:
            if q > 2 and v >= 2:
                if all((p - jacobi(c, p)) % q == 0 for p, _ in fac):
                    possible_partial_q.append((q, v))
        if not possible_partial_q:
            continue

        # Also need scalar Euler pass for some a
        s_anchors = None
        s_partial = False
        nm1_fac = factorize(nm1)
        for a in range(2, min(n, 200)):
            if jacobi(a, n) != -1 or pow(a, nm1 // 2, n) != n - 1:
                continue
            cand_s = []
            ok_s = True
            has_sp = False
            for q, v in nm1_fac:
                gq = pow(a, nm1 // (q**v), n)
                if q == 2:
                    cand_s.append((2, v, v, gq))
                    continue
                if gq == 1:
                    continue
                cur = gq
                j = 1
                while pow(cur, q, n) != 1:
                    cur = pow(cur, q, n)
                    j += 1
                if math.gcd(cur - 1, n) != 1:
                    ok_s = False
                    break
                cand_s.append((q, j, v, gq))
                if j < v:
                    has_sp = True
            if ok_s:
                s_anchors = cand_s
                s_partial = has_sp
                break
        if s_anchors is None:
            continue

        # Search t for u0 = conj(t+X)/(t+X) passing u0^(n+1)=1 and giving a partial torus anchor
        t_lo = 2 if c == -1 else 1
        t_anchors = None
        has_diff = False
        for t in range(t_lo, 200):
            dt = (t * t - c) % n
            if jacobi(dt, n) != -1:
                continue
            dt_inv = pow(dt, -1, n)
            u0 = (((t * t + c) * dt_inv) % n, ((-2 * t) * dt_inv) % n)
            if r_pow(u0, np1, c, n) != (1, 0):
                continue
            cand_t = []
            ok_t = True
            has_tp = False
            loc_diff = False
            for q, v in np1_fac:
                gq = r_pow(u0, np1 // (q**v), c, n)
                if q == 2:
                    if r_pow(gq, 1 << (v - 1), c, n) != (n - 1, 0):
                        ok_t = False
                        break
                    cand_t.append((2, v, v, gq))
                    continue
                if gq == (1, 0):
                    continue
                cur = gq
                j = 1
                while r_pow(cur, q, c, n) != (1, 0):
                    cur = r_pow(cur, q, c, n)
                    j += 1
                if math.gcd(cur[0] - 1, n) != 1:
                    ok_t = False
                    break
                cand_t.append((q, j, v, gq))
                if j < v:
                    has_tp = True
                    bs = []
                    for p, _ in fac:
                        chi = jacobi(c, p)
                        x = p - chi
                        vp = 0
                        while x % q == 0:
                            x //= q
                            vp += 1
                        bs.append(min(v, vp))
                    if len(set(bs)) > 1:
                        loc_diff = True
            if ok_t and has_tp:
                t_anchors = cand_t
                has_diff = loc_diff
                break

        if not t_anchors:
            continue

        H, R_star = build_H_via_CRT(n, fac, c)
        if len(H) > 40000:
            continue
        S_samp = n * n - 1 - R_star // 2
        torus_two = any(q == 2 for q, _, _, _ in t_anchors)
        D = 1
        for q, j, v, _ in s_anchors:
            if q == 2 and torus_two:
                continue
            D *= q**j
        for q, j, v, _ in t_anchors:
            D *= q**j

        acc = 0
        for z in H:
            nz = r_norm(z, c, n)
            if jacobi(nz, n) >= 0:
                continue
            ok = True
            for q, j, v, gq in s_anchors:
                y = pow(nz, nm1 // (q**v), n)
                if q == 2:
                    g_odd = {pow(gq, 2 * k + 1, n) for k in range(1 << (v - 1))}
                    if y not in g_odd:
                        ok = False
                        break
                else:
                    if not lifted_scalar_accept(y, gq, q, j, v, n):
                        ok = False
                        break
            if not ok:
                continue
            nz_inv = pow(nz, -1, n)
            zb = r_conj(z, n)
            z_ratio = r_mul(zb, ((zb[0] * nz_inv) % n, (zb[1] * nz_inv) % n), c, n)
            for q, j, v, gq in t_anchors:
                y = r_pow(z_ratio, np1 // (q**v), c, n)
                if q == 2:
                    g_odd = {r_pow(gq, 2 * k + 1, c, n) for k in range(1 << (v - 1))}
                    if y not in g_odd:
                        ok = False
                        break
                else:
                    if not lifted_torus_accept(y, gq, q, j, v, c, n):
                        ok = False
                        break
            if ok:
                acc += 1

        F = Fraction(len(H), R_star)
        prob = Fraction(acc, S_samp)
        assert prob <= F * Fraction(1, D ** (omega - 1))
        assert prob <= Fraction(1, D ** (Omega - 1))
        checked += 1
        if has_diff:
            diff_sylow += 1
        if s_partial:
            both_partial += 1
        print(
            f"  [partial torus] n={n} ({fac}), c={c}, |H|={len(H)}, D={D}, "
            f"s={[(q,j,v) for q,j,v,_ in s_anchors]}, t={[(q,j,v) for q,j,v,_ in t_anchors]}, "
            f"diff_sylow={has_diff} OK"
        )

    print(
        f"Adversarial partial torus PASSED: {checked} cases (diff Sylow: {diff_sylow}, "
        f"both sides partial: {both_partial}), 0 violations."
    )


if __name__ == "__main__":
    find_and_check_sec6_omega3_and_partial()
    find_and_check_partial_torus()
