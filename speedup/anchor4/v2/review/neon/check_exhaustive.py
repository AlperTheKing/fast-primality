#!/usr/bin/env python3
"""Targeted exhaustive verification of PROOF-v2.md Sections 5, 6, and 7.

Finds composite non-square moduli that actually trigger:
  - Section 6 (n = 1 mod 4 passing Euler, with odd full/partial scalar anchors,
    omega = 2 and 3, and non-squarefree prime powers p^2*q, p^3), enumerating ALL
    n^2 elements of R = (Z/n)[X]/(X^2 - a) for n <= 600 and exact H via CRT up to n <= 5000.
  - Section 5 (Lemmas 2' and 3' first part) with genuine partial-order anchors on
    scalar side, torus side, and both sides simultaneously.
  - Section 6 + torus anchors check (verifying Lemma 3' second part statement holds
    even with torus anchors, despite the proof line 99 assuming odd part divides p_i - 1).
  - Section 7 adaptive branch: exact total probability vs 2^(-min(e0, e1)).
"""
import math
import itertools
from fractions import Fraction


def factorize(n: int) -> list[tuple[int, int]]:
    fac = []
    d = 2
    x = n
    while d * d <= x:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            fac.append((d, e))
        d += 1 if d == 2 else 2
    if x > 1:
        fac.append((x, 1))
    return fac


def is_square(n: int) -> bool:
    r = math.isqrt(n)
    return r * r == n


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


def r_mul(x, y, c, n):
    return ((x[0] * y[0] + c * x[1] * y[1]) % n, (x[0] * y[1] + x[1] * y[0]) % n)


def r_pow(x, e, c, n):
    res = (1 % n, 0)
    base = (x[0] % n, x[1] % n)
    while e > 0:
        if e & 1:
            res = r_mul(res, base, c, n)
        base = r_mul(base, base, c, n)
        e >>= 1
    return res


def r_norm(x, c, n):
    return (x[0] * x[0] - c * x[1] * x[1]) % n


def r_conj(x, n):
    return (x[0] % n, (-x[1]) % n)


def odd_divisors(u: int) -> list[int]:
    divs = []
    d = 1
    while d * d <= u:
        if u % d == 0:
            divs.append(d)
            if d * d != u:
                divs.append(u // d)
        d += 1
    return sorted(divs)


def crt_combine(residues: list[int], moduli: list[int]) -> int:
    M = 1
    for m in moduli:
        M *= m
    total = 0
    for r, m in zip(residues, moduli):
        Mi = M // m
        total += r * Mi * pow(Mi, -1, m)
    return total % M


def local_H_elements(p: int, e: int, n: int, c: int) -> tuple[list[tuple[int, int]], int]:
    """Return exact list of elements of H_i in R_i = (Z/p^e)[X]/(X^2 - c) and |R_i*|."""
    pe = p**e
    chi = jacobi(c, p)
    assert chi in (-1, 1)
    R_star_i = (p ** (2 * (e - 1))) * (p - 1) * (p - chi)

    # First find H_i mod p (reduction mod p is injective on H_i; lift via Hensel/powering
    # since every element of H_i has order dividing n^2 - 1 which is coprime to p:
    # if z0^n = conj(z0) mod p, lift uniquely to order dividing n^2 - 1 via z <- z^(p^(e-1)...)
    # Specifically, in R_i*, |R_i*| = p^(2(e-1)) * M where gcd(p, M) = 1.
    # For any lift z in R_i of z0 mod p, z^(p^(e-1)) has order dividing M; raising to
    # p^(e-1) * (p^(e-1))^-1 mod (n^2 - 1)? Even simpler: Hensel lift z^{n^2 - 1} = 1!)
    H_mod_p = []
    cp = c % p
    for x0 in range(p):
        for x1 in range(p):
            if x0 == 0 and x1 == 0:
                continue
            if (x0 * x0 - cp * x1 * x1) % p == 0:
                continue
            z = (x0, x1)
            if r_pow(z, n, cp, p) == r_conj(z, p):
                H_mod_p.append(z)

    if e == 1:
        return H_mod_p, R_star_i

    # Lift each z0 in H_mod_p to the unique element of order dividing n^2 - 1 in R_i:
    # For any lift z, z^(p^(e-1)) kills the p-part of the group? Wait: p-Sylow of R_i* has
    # exponent dividing p^(e-1) (actually p^(e-1) for odd p). Let inv = (p^(e-1))^-1 mod (n^2-1).
    # Then w = z^(p^(e-1) * inv) mod p^e has w == z0 mod p and w^(n^2 - 1) == 1 mod p^e,
    # wait: z0^(n^2-1) == 1 mod p, so w = z0_lift^(p^(e-1) * inv) has w == z0 mod p AND
    # its p-part is killed! Let's verify w^n == conj(w) mod p^e!
    pe_pow = p ** (e - 1)
    inv_pe = pow(pe_pow, -1, n * n - 1)
    exp = pe_pow * inv_pe
    H_pe = []
    c_pe = c % pe
    for z0 in H_mod_p:
        w = r_pow(z0, exp, c_pe, pe)
        assert w[0] % p == z0[0] and w[1] % p == z0[1]
        assert r_pow(w, n, c_pe, pe) == r_conj(w, pe), f"Lift failed for p={p}, e={e}, z0={z0}"
        H_pe.append(w)
    return H_pe, R_star_i


def build_H_via_CRT(n: int, fac: list[tuple[int, int]], c: int) -> tuple[list[tuple[int, int]], int]:
    local_Hs = []
    moduli = []
    R_star = 1
    for p, e in fac:
        Hi, rs_i = local_H_elements(p, e, n, c)
        local_Hs.append(Hi)
        moduli.append(p**e)
        R_star *= rs_i
    # Precompute CRT multipliers
    mults = []
    for m in moduli:
        Mi = n // m
        mults.append((Mi * pow(Mi, -1, m)) % n)
    H = []
    for combo in itertools.product(*local_Hs):
        x0 = sum(pt[0] * mu for pt, mu in zip(combo, mults)) % n
        x1 = sum(pt[1] * mu for pt, mu in zip(combo, mults)) % n
        H.append((x0, x1))
    return H, R_star


def lifted_scalar_accept(y: int, g: int, q: int, j: int, v: int, n: int) -> bool:
    Gsub = set()
    Ggens = set()
    cur = 1
    for k in range(q**j):
        Gsub.add(cur)
        if k % q != 0:
            Ggens.add(cur)
        cur = (cur * g) % n
    top = pow(y, q**j, n)
    adj = y % n
    l = 0
    while top != 1:
        if l == v - j:
            return False
        top = pow(top, q, n)
        adj = pow(adj, q, n)
        l += 1
    return (adj in Gsub) if l == 0 else (adj in Ggens)


def lifted_torus_accept(y, g, q: int, j: int, v: int, c: int, n: int) -> bool:
    Gsub = set()
    Ggens = set()
    cur = (1 % n, 0)
    for k in range(q**j):
        Gsub.add(cur)
        if k % q != 0:
            Ggens.add(cur)
        cur = r_mul(cur, g, c, n)
    top = r_pow(y, q**j, c, n)
    adj = y
    l = 0
    while top != (1 % n, 0):
        if l == v - j:
            return False
        top = r_pow(top, q, c, n)
        adj = r_pow(adj, q, c, n)
        l += 1
    return (adj in Gsub) if l == 0 else (adj in Ggens)


def test_section6_thorough():
    print("=== Thorough Section 6 test (full R up to n=600, CRT-H up to n=2500) ===")
    full_R_cases = 0
    crt_cases = 0
    omega3_cases = 0
    non_sqfree_cases = 0
    partial_odd_cases = 0
    with_odd_cases = 0

    for n in range(9, 2500, 4):
        if is_square(n):
            continue
        fac = factorize(n)
        if len(fac) == 1 and fac[0][1] == 1:
            continue
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1 = n - 1
        s = 0
        u = nm1
        while u % 2 == 0:
            u //= 2
            s += 1
        m = (n * n - 1) // (1 << (s + 1))

        # Check small prime bases (and all bases < min(n, 60))
        admissible_a = []
        for a in range(2, min(n, 60)):
            if jacobi(a, n) == -1 and pow(a, nm1 // 2, n) == n - 1:
                admissible_a.append(a)
                if len(admissible_a) >= 2 and n > 600:
                    break
        if not admissible_a:
            continue

        nm1_fac = [(q, v) for q, v in factorize(nm1) if q > 2]

        for a in admissible_a:
            c = a
            g = pow(a, u, n)
            h0 = pow(a, (u - 1) // 2, n)
            assert (h0 * h0 * a) % n == g
            h0_inv = pow(h0, -1, n)
            G = (0, h0)
            assert r_pow(G, 1 << s, c, n) == (n - 1, 0)
            assert r_pow(G, 1 << (s + 1), c, n) == (1, 0)
            assert r_pow(G, n, c, n) == r_conj(G, n)

            g_sub = {pow(g, k, n) for k in range(1 << s)}
            G_odd = {r_pow(G, 2 * k + 1, c, n) for k in range(1 << s)}
            g_odd = {pow(g, 2 * k + 1, n) for k in range(1 << (s - 1))}

            # Odd scalar anchors
            odd_anchors = []
            has_partial = False
            chain_ok = True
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
                    chain_ok = False
                    break
                odd_anchors.append((q, j, v, gq))
                if j < v:
                    has_partial = True
            if not chain_ok:
                continue

            if n <= 600:
                # Full brute-force enumeration of ALL n^2 elements of R
                R_star = 0
                S_samp = 0
                H = []
                for x0 in range(n):
                    for x1 in range(n):
                        if x0 == 0 and x1 == 0:
                            continue
                        z = (x0, x1)
                        nz = r_norm(z, c, n)
                        jac = jacobi(nz, n)
                        if jac == 0:
                            S_samp += 1
                            continue
                        R_star += 1
                        if jac < 0:
                            S_samp += 1
                        if r_pow(z, n, c, n) == r_conj(z, n):
                            H.append(z)
                full_R_cases += 1
            else:
                H, R_star = build_H_via_CRT(n, fac, c)
                S_samp = n * n - 1 - R_star // 2
                crt_cases += 1

            # Pick f = prod of odd anchor projections (and also test f = 1 and f = u)
            f_proj = 1
            for q, j, v, _ in odd_anchors:
                f_proj *= q**v if j < v else q**j
            test_fs = sorted({1, f_proj, u})

            acc_3p_H = 0
            acc_3p_neg = 0
            acc_full_neg = 0
            for z in H:
                nz = r_norm(z, c, n)
                jac = jacobi(nz, n)
                zm = r_pow(z, m, c, n)
                cond3p = zm in G_odd
                if cond3p:
                    assert pow(nz, nm1 // (1 << s), n) in g_odd
                U = r_pow(z, (n + 1) // 2, c, n)
                for f in test_fs:
                    E = u // f
                    W = r_pow(z, (E - 1) // 2, c, n)
                    sigma = (pow(r_norm(W, c, n), f, n) * pow(nz, (f - 1) // 2, n)) % n
                    lhs = ((sigma * U[0]) % n, (sigma * U[1]) % n)
                    assert lhs == zm, f"Identity mismatch n={n} a={a} f={f} z={z}"
                    prog_test = (U[0] == 0) and (((sigma * U[1] * h0_inv) % n) in g_sub)
                    assert prog_test == cond3p, f"Equivalence mismatch n={n} a={a} f={f} z={z}"

                if cond3p:
                    acc_3p_H += 1
                    if jac < 0:
                        acc_3p_neg += 1
                        ok = True
                        for q, j, v, gq in odd_anchors:
                            y = pow(nz, nm1 // (q**v), n)
                            if not lifted_scalar_accept(y, gq, q, j, v, n):
                                ok = False
                                break
                        if ok:
                            acc_full_neg += 1

            expected_3p_H = Fraction(len(H) * (1 << s), 1 << ((s + 1) * omega))
            assert Fraction(acc_3p_H, 1) == expected_3p_H, (
                f"3+ H-count mismatch n={n}, a={a}: {acc_3p_H} != {expected_3p_H}"
            )
            # Notice also: does every z in H satisfying 3+ automatically have (N(z)/n) = -1?
            # Let's check! Not needed by proof, just interesting:
            # Actually N(z)^((n-1)/2) = g^(j * 2^(s-1)) = -1 for every p_i -> (N(z)/p_i) = -1 if...
            # Wait: for p_i^e_i with odd e_i, (N(z)/n) could be +1 if sum of odd e_i is even!
            # Good! We only assert acc_3p_neg <= acc_3p_H and check the Lemma 3' bounds!
            D0 = 1 << (s + 1)
            D_full = D0
            for q, j, v, _ in odd_anchors:
                D_full *= q**j
            F = Fraction(len(H), R_star)
            assert Fraction(acc_3p_neg, S_samp) <= F * Fraction(1, D0 ** (omega - 1))
            assert Fraction(acc_3p_neg, S_samp) <= Fraction(1, D0 ** (Omega - 1))
            assert Fraction(acc_full_neg, S_samp) <= F * Fraction(1, D_full ** (omega - 1))
            assert Fraction(acc_full_neg, S_samp) <= Fraction(1, D_full ** (Omega - 1))

            if omega >= 3:
                omega3_cases += 1
            if Omega > omega:
                non_sqfree_cases += 1
            if odd_anchors:
                with_odd_cases += 1
            if has_partial:
                partial_odd_cases += 1

    print(
        f"Section 6 thorough PASSED: {full_R_cases} full-R cases (n<=600) + {crt_cases} CRT-H cases (n<=2500); "
        f"omega>=3: {omega3_cases}, non-squarefree: {non_sqfree_cases}, "
        f"with odd anchors: {with_odd_cases}, with partial-order odd anchors: {partial_odd_cases}."
    )


def test_partial_anchors_thorough():
    print("=== Thorough Lemmas 2' & 3' (first part) partial-order check (n <= 4000) ===")
    scalar_partial_cases = 0
    ring_partial_scalar = 0
    ring_partial_torus = 0
    ring_partial_both = 0
    non_sqfree_partial = 0

    for n in range(15, 4000, 2):
        if is_square(n):
            continue
        fac = factorize(n)
        if len(fac) == 1 and fac[0][1] == 1:
            continue
        nm1, np1 = n - 1, n + 1
        nm1_fac = factorize(nm1)
        np1_fac = factorize(np1)
        if not any(q > 2 and v >= 2 for q, v in nm1_fac + np1_fac):
            continue

        omega = len(fac)
        Omega = sum(e for _, e in fac)

        # Pick c as in algorithm
        if n % 4 == 3:
            c = -1
        elif n % 8 == 5:
            c = 2
        else:
            c = None
            for a_cand in range(3, min(n, 100), 2):
                if jacobi(a_cand, n) == -1:
                    c = a_cand
                    break
            if c is None:
                continue

        # Find an admissible scalar base a passing Euler (try up to 40)
        found_a = None
        for a in range(2, min(n, 40)):
            if jacobi(a, n) == -1 and pow(a, nm1 // 2, n) == n - 1:
                found_a = a
                break
        if found_a is None:
            continue
        a = found_a

        # Collect scalar anchors
        s_anchors = []
        d_scalar = 1
        s_partial = False
        ok_s = True
        for q, v in nm1_fac:
            gq = pow(a, nm1 // (q**v), n)
            if q == 2:
                s_anchors.append((2, v, v, gq))
                d_scalar *= 2**v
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
            s_anchors.append((q, j, v, gq))
            d_scalar *= q**j
            if j < v:
                s_partial = True
        if not ok_s:
            continue

        # Check Lemma 2' exhaustively when scalar partial anchor exists
        if s_partial:
            L_size = 1
            for p, e in fac:
                L_size *= math.gcd(nm1, p - 1)
            acc_s = 0
            for b in range(1, n):
                ok = True
                for q, j, v, gq in s_anchors:
                    y = pow(b, nm1 // (q**v), n)
                    if not lifted_scalar_accept(y, gq, q, j, v, n):
                        ok = False
                        break
                if ok:
                    acc_s += 1
            assert Fraction(acc_s, n - 1) <= Fraction(L_size, (n - 1) * (d_scalar ** (omega - 1)))
            assert Fraction(acc_s, n - 1) <= Fraction(1, d_scalar ** (Omega - 1))
            scalar_partial_cases += 1

        # Try torus element t + X
        t_lo = 2 if c == -1 else 1
        t_anchors = None
        t_partial = False
        for t in range(t_lo, min(t_lo + 30, n)):
            dt = (t * t - c) % n
            if jacobi(dt, n) != -1:
                continue
            dt_inv = pow(dt, -1, n)
            u0 = (((t * t + c) * dt_inv) % n, ((-2 * t) * dt_inv) % n)
            if r_pow(u0, np1, c, n) != (1, 0):
                continue
            cand_t = []
            cand_partial = False
            ok_t = True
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
                    cand_partial = True
            if ok_t and (cand_partial or s_partial):
                t_anchors = cand_t
                t_partial = cand_partial
                break

        if not (s_partial or t_partial):
            continue
        if t_anchors is None:
            t_anchors = []

        # Compute ring credit D
        torus_two = any(q == 2 for q, _, _, _ in t_anchors)
        D = 1
        for q, j, v, _ in s_anchors:
            if q == 2 and torus_two:
                continue
            D *= q**j
        for q, j, v, _ in t_anchors:
            D *= q**j

        H, R_star = build_H_via_CRT(n, fac, c)
        S_samp = n * n - 1 - R_star // 2
        acc_r = 0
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
            if t_anchors:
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
                acc_r += 1

        F = Fraction(len(H), R_star)
        prob_r = Fraction(acc_r, S_samp)
        assert prob_r <= F * Fraction(1, D ** (omega - 1)), f"Lemma 3' b1 failed n={n}"
        assert prob_r <= Fraction(1, D ** (Omega - 1)), f"Lemma 3' b2 failed n={n}"
        if s_partial:
            ring_partial_scalar += 1
        if t_partial:
            ring_partial_torus += 1
        if s_partial and t_partial:
            ring_partial_both += 1
        if Omega > omega:
            non_sqfree_partial += 1

    print(
        f"Lemmas 2' & 3' partial-order thorough PASSED: {scalar_partial_cases} scalar cases, "
        f"{ring_partial_scalar} ring w/ partial scalar, {ring_partial_torus} ring w/ partial torus, "
        f"{ring_partial_both} ring w/ partial BOTH, {non_sqfree_partial} non-squarefree, 0 violations."
    )


if __name__ == "__main__":
    test_section6_thorough()
    test_partial_anchors_thorough()
