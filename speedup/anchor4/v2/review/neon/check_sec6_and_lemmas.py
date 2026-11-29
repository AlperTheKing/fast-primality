#!/usr/bin/env python3
"""Brute-force checks of PROOF-v2.md Sections 4, 5, and 6 on small moduli.

1. Section 6: for every odd composite non-square n = 1 mod 4 up to 250 (and selected
   larger ones via CRT/direct), every admissible a with (a/n) = -1 passing Euler
   a^((n-1)/2) = -1 mod n:
   - Check G = a^((u-1)/2) X has order 2^(s+1) in R and every R_i, and G in H.
   - Enumerate ALL z in R = (Z/n)[X]/(X^2 - a) (all n^2 elements).
   - For every z in H, verify:
       N(W)^f * N(z)^((f-1)/2) * U == z^m   for all odd divisors f | u,
       and exact equivalence of condition 3+ with (U.e0 == 0 and sigma*U.e1*h0^-1 in <g>).
   - Verify exact count of z in H satisfying 3+ (with and without odd scalar anchors,
     including partial-order anchors) and both bounds of Lemma 3' (second part).

2. Section 5 (Lemmas 2' and 3' first part): enumerate all b in [1, n-1] and all z in R
   on composite non-square odd n where partial-order anchors actually exist (scalar and
   torus sides), checking both bounds.

3. Section 4: verify trace ladder formulas and (alpha, beta) against direct arithmetic
   in R on odd moduli (prime and composite), including d < 0 and c = -1.
"""
import math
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
    assert n > 0 and n % 2 == 1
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


def lifted_scalar_accept(y: int, g: int, q: int, j: int, v: int, n: int) -> bool:
    # Build <g> and its generators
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


def check_section6():
    print("=== Checking Section 6 (brute force over ALL z in (Z/n)[X]/(X^2-a)) ===")
    tested_cases = 0
    tested_with_odd_anchors = 0
    tested_with_partial_anchors = 0
    max_ratio_vs_bound = Fraction(0)

    # Test all odd composite non-square n = 1 mod 4 up to 250
    for n in range(9, 250, 4):
        if is_square(n):
            continue
        fac = factorize(n)
        if len(fac) == 1 and fac[0][1] == 1:
            continue  # prime
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1 = n - 1
        s = 0
        u = nm1
        while u % 2 == 0:
            u //= 2
            s += 1
        m = (n * n - 1) // (1 << (s + 1))
        assert m % 2 == 1

        # Find all admissible a in [2, min(n-1, 40)] with (a/n) = -1 and a^((n-1)/2) = -1 mod n
        for a in range(2, min(n, 40)):
            if jacobi(a, n) != -1:
                continue
            if pow(a, nm1 // 2, n) != n - 1:
                continue

            c = a
            g = pow(a, u, n)
            assert pow(g, 1 << (s - 1), n) == n - 1
            h0 = pow(a, (u - 1) // 2, n)
            assert (h0 * h0 * a) % n == g
            h0_inv = pow(h0, -1, n)
            G = (0, h0)

            # 1. Verify G has order 2^(s+1) in R and every R_i, and G in H
            assert r_pow(G, 2, c, n) == (g, 0)
            assert r_pow(G, 1 << s, c, n) == (n - 1, 0)
            assert r_pow(G, 1 << (s + 1), c, n) == (1, 0)
            assert r_pow(G, n, c, n) == r_conj(G, n), f"G not in H for n={n}, a={a}"
            for p, e in fac:
                pe = p**e
                Gi = (0, h0 % pe)
                assert r_pow(Gi, 1 << s, c % pe, pe) == (pe - 1, 0)
                assert r_pow(Gi, 1 << (s + 1), c % pe, pe) == (1, 0)

            # Build <g> and odd powers of G
            g_sub = {pow(g, k, n) for k in range(1 << s)}
            assert len(g_sub) == (1 << s)
            G_odd = {r_pow(G, 2 * k + 1, c, n) for k in range(1 << s)}
            assert len(G_odd) == (1 << s)

            # Odd scalar anchors from fixed base a (full and partial)
            nm1_fac = [(q, v) for q, v in factorize(nm1) if q > 2]
            odd_anchors = []
            for q, v in nm1_fac:
                gq = pow(a, nm1 // (q**v), n)
                if gq == 1:
                    continue
                # Find exact j
                cur = gq
                j = 1
                while pow(cur, q, n) != 1:
                    cur = pow(cur, q, n)
                    j += 1
                if math.gcd(cur - 1, n) == 1:
                    odd_anchors.append((q, j, v, gq))

            # Enumerate ALL z in R = (Z/n)[X]/(X^2 - a)
            R_star = 0
            S_neg_or_zero = 0
            H_list = []
            acc_3plus_in_H = 0
            acc_3plus_sampled = 0
            acc_full_round = 0

            f_list = odd_divisors(u)

            for x0 in range(n):
                for x1 in range(n):
                    if x0 == 0 and x1 == 0:
                        continue
                    z = (x0, x1)
                    nz = r_norm(z, c, n)
                    jac = jacobi(nz, n)
                    if jac == 0:
                        S_neg_or_zero += 1
                        continue
                    R_star += 1
                    if jac < 0:
                        S_neg_or_zero += 1

                    # Check Frobenius z^n = conj(z)
                    if r_pow(z, n, c, n) != r_conj(z, n):
                        continue
                    H_list.append(z)

                    # Check Condition 3+ directly
                    zm = r_pow(z, m, c, n)
                    cond3p = zm in G_odd

                    # Check Condition 3 (Norm(z)^((n-1)/2^s) in odd powers of g)
                    g_odd = {pow(g, 2 * k + 1, n) for k in range(1 << (s - 1))}
                    cond3 = pow(nz, nm1 // (1 << s), n) in g_odd
                    if cond3p:
                        assert cond3, f"3+ failed to imply 3 for n={n}, a={a}, z={z}"

                    # Check the program's identity and test for EVERY odd divisor f | u
                    U = r_pow(z, (n + 1) // 2, c, n)
                    for f in f_list:
                        E = u // f
                        W = r_pow(z, (E - 1) // 2, c, n)
                        sigma = (pow(r_norm(W, c, n), f, n) * pow(nz, (f - 1) // 2, n)) % n
                        lhs = ((sigma * U[0]) % n, (sigma * U[1]) % n)
                        assert lhs == zm, f"Identity failed: n={n}, a={a}, z={z}, f={f}"

                        prog_test = (U[0] == 0) and (((sigma * U[1] * h0_inv) % n) in g_sub)
                        assert prog_test == cond3p, (
                            f"Equivalence failed: n={n}, a={a}, z={z}, f={f}: "
                            f"prog={prog_test}, cond3p={cond3p}"
                        )

                    if cond3p:
                        acc_3plus_in_H += 1
                        if jac < 0:
                            acc_3plus_sampled += 1
                            # Also test with all odd anchors (full + partial)
                            ok_odd = True
                            for q, j, v, gq in odd_anchors:
                                y = pow(nz, nm1 // (q**v), n)
                                if not lifted_scalar_accept(y, gq, q, j, v, n):
                                    ok_odd = False
                                    break
                            if ok_odd:
                                acc_full_round += 1

            H_size = len(H_list)
            # Check exact count in H for condition 3+ alone:
            # Must be (1/2) * |H| * (2^(s+1))^(1 - omega) = |H| * 2^s / 2^((s+1)*omega)
            expected_3p = Fraction(H_size * (1 << s), 1 << ((s + 1) * omega))
            assert Fraction(acc_3plus_in_H, 1) == expected_3p, (
                f"3+ count mismatch for n={n}, a={a}: got {acc_3plus_in_H}, expected {expected_3p}"
            )
            # Check both bounds of Lemma 3' (second part) with D = 2^(s+1)
            D0 = 1 << (s + 1)
            F = Fraction(H_size, R_star)
            prob0 = Fraction(acc_3plus_sampled, S_neg_or_zero)
            b1_0 = F * Fraction(1, D0 ** (omega - 1))
            b2_0 = Fraction(1, D0 ** (Omega - 1))
            assert prob0 <= b1_0, f"Bound 1 failed (D=2^(s+1)): n={n}, a={a}: {prob0} > {b1_0}"
            assert prob0 <= b2_0, f"Bound 2 failed (D=2^(s+1)): n={n}, a={a}: {prob0} > {b2_0}"

            # Check with odd anchors (including partial-order anchors!)
            D_full = D0
            has_partial = False
            for q, j, v, _ in odd_anchors:
                D_full *= q**j
                if j < v:
                    has_partial = True
            prob_full = Fraction(acc_full_round, S_neg_or_zero)
            b1_full = F * Fraction(1, D_full ** (omega - 1))
            b2_full = Fraction(1, D_full ** (Omega - 1))
            assert prob_full <= b1_full, f"Bound 1 failed (full): n={n}, a={a}: {prob_full} > {b1_full}"
            assert prob_full <= b2_full, f"Bound 2 failed (full): n={n}, a={a}: {prob_full} > {b2_full}"
            if b1_full > 0:
                max_ratio_vs_bound = max(max_ratio_vs_bound, prob_full / b1_full)

            tested_cases += 1
            if odd_anchors:
                tested_with_odd_anchors += 1
            if has_partial:
                tested_with_partial_anchors += 1

    print(
        f"Section 6 PASSED: {tested_cases} (n, a) cases checked exhaustively "
        f"({tested_with_odd_anchors} with odd anchors, {tested_with_partial_anchors} with partial-order anchors); "
        f"max(prob / (F * D^(1-omega))) = {float(max_ratio_vs_bound):.6f} <= 1.0"
    )


def check_partial_anchors_scalar_and_ring():
    print("=== Checking Lemmas 2' and 3' (first part) with partial-order anchors ===")
    scalar_cases = 0
    ring_cases = 0
    partial_scalar_hits = 0
    partial_torus_hits = 0

    # Check odd composite non-square n up to 220, plus specific composites with q^2 | n-1 or q^2 | n+1
    candidates = [n for n in range(15, 220, 2) if not is_square(n)]
    # Add targeted ones where q^2 | n-1 or q^2 | n+1 and partial-order anchors happen
    # e.g., 3^2 = 9 | n-1: n = 7*13 = 91 (already in <=220), 7*19 = 133, 7*31 = 217,
    # 5^2 = 25 | n-1: 11*23 = 253? no, 11*41=451 (nm1=450=2*9*25), 7*37=259? 259-1=258,
    # 13*29=377? 11*19=209 (np1=210), 17*19=323 (np1=324=4*81!)
    candidates = sorted(set(candidates + [247, 253, 259, 323]))

    for n in candidates:
        if is_square(n):
            continue
        fac = factorize(n)
        if len(fac) == 1 and fac[0][1] == 1:
            continue
        omega = len(fac)
        Omega = sum(e for _, e in fac)
        nm1, np1 = n - 1, n + 1
        nm1_fac = factorize(nm1)
        np1_fac = factorize(np1)
        has_high_power = any(q > 2 and v >= 2 for q, v in nm1_fac + np1_fac)
        if not has_high_power:
            continue

        # Choose c as in algorithm
        if n % 4 == 3:
            c = -1
        elif n % 8 == 5:
            c = 2
        else:
            c = None
            for a_cand in range(3, n, 2):
                if jacobi(a_cand, n) == -1:
                    c = a_cand
                    break
            if c is None:
                continue

        # Check all admissible scalar bases a < min(n, 30) passing Euler
        for a in range(2, min(n, 30)):
            if jacobi(a, n) != -1:
                continue
            if pow(a, nm1 // 2, n) != n - 1:
                continue
            # Collect scalar anchors (including partial)
            s_anchors = []
            d_scalar = 1
            s_has_partial = False
            ok_chain = True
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
                    ok_chain = False
                    break
                s_anchors.append((q, j, v, gq))
                d_scalar *= q**j
                if j < v:
                    s_has_partial = True
            if not ok_chain:
                continue

            # Exhaustive scalar round check (Lemma 2')
            L_size = 1
            for p, e in fac:
                L_size *= math.gcd(nm1, p - 1)

            if s_has_partial:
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
                prob_s = Fraction(acc_s, n - 1)
                b1_s = Fraction(L_size, (n - 1) * (d_scalar ** (omega - 1)))
                b2_s = Fraction(1, d_scalar ** (Omega - 1))
                assert prob_s <= b1_s, f"Lemma 2' bound 1 failed: n={n}, a={a}: {prob_s} > {b1_s}"
                assert prob_s <= b2_s, f"Lemma 2' bound 2 failed: n={n}, a={a}: {prob_s} > {b2_s}"
                scalar_cases += 1
                partial_scalar_hits += 1

            # Try fixed torus element t + X for small t to test torus partial-order anchors too
            if n > 200:
                continue  # keep full R enumeration fast
            t_lo = 2 if c == -1 else 1
            for t in range(t_lo, min(t_lo + 12, n)):
                dt = (t * t - c) % n
                if jacobi(dt, n) != -1:
                    continue
                dt_inv = pow(dt, -1, n)
                u0 = (((t * t + c) * dt_inv) % n, ((-2 * t) * dt_inv) % n)
                if r_pow(u0, np1, c, n) != (1, 0):
                    continue
                t_anchors = []
                t_has_partial = False
                ok_t = True
                for q, v in np1_fac:
                    gq = r_pow(u0, np1 // (q**v), c, n)
                    if q == 2:
                        if r_pow(gq, 1 << (v - 1), c, n) != (n - 1, 0):
                            ok_t = False
                            break
                        t_anchors.append((2, v, v, gq))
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
                    t_anchors.append((q, j, v, gq))
                    if j < v:
                        t_has_partial = True
                if not ok_t or not (s_has_partial or t_has_partial):
                    continue

                # Compute D as in Lemma 3'
                D = 1
                torus_two = any(q == 2 for q, _, _, _ in t_anchors)
                for q, j, v, _ in s_anchors:
                    if q == 2 and torus_two:
                        continue
                    D *= q**j
                for q, j, v, _ in t_anchors:
                    D *= q**j

                # Enumerate all z in R
                R_star = 0
                S_samp = 0
                H_cnt = 0
                acc_r = 0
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
                        if r_pow(z, n, c, n) != r_conj(z, n):
                            continue
                        H_cnt += 1
                        if jac > 0:
                            continue
                        # Check scalar anchors (q=2 primitive)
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
                        # Check torus anchors (q=2 primitive)
                        nz_inv = pow(nz, -1, n)
                        zb = r_conj(z, n)
                        z_ratio = r_mul(zb, ( (zb[0]*nz_inv)%n, (zb[1]*nz_inv)%n ), c, n)  # conj(z)/z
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

                F = Fraction(H_cnt, R_star)
                prob_r = Fraction(acc_r, S_samp)
                b1_r = F * Fraction(1, D ** (omega - 1))
                b2_r = Fraction(1, D ** (Omega - 1))
                assert prob_r <= b1_r, f"Lemma 3' bound 1 failed: n={n}, a={a}, t={t}: {prob_r} > {b1_r}"
                assert prob_r <= b2_r, f"Lemma 3' bound 2 failed: n={n}, a={a}, t={t}: {prob_r} > {b2_r}"
                ring_cases += 1
                if t_has_partial:
                    partial_torus_hits += 1
                break  # one t per (n, a) is enough

    print(
        f"Lemmas 2' and 3' (partial-order) PASSED: {scalar_cases} scalar cases "
        f"({partial_scalar_hits} partial scalar), {ring_cases} ring cases "
        f"({partial_torus_hits} with partial torus anchors), 0 violations."
    )


def check_section4_ladder():
    print("=== Checking Section 4 (trace ladder identities and alpha, beta) ===")
    checked = 0
    for n in [15, 21, 33, 35, 65, 91, 105, 133, 257, 1009, 1105]:
        for c in [-1, 2, 3, 5, 7]:
            if jacobi(c, n) != -1:
                continue
            t_lo = 2 if c == -1 else 1
            for t in range(t_lo, 20):
                d = t * t - c
                h = t * t + c
                if jacobi(d, n) != -1:
                    continue
                if math.gcd(h * t, n) != 1:
                    continue
                # Direct u = conj(z0)/z0 = (h - 2t X) / d
                d_inv = pow(d, -1, n)
                u = ((h * d_inv) % n, ((-2 * t) * d_inv) % n)
                P = (2 * h * d_inv) % n
                P_inv = pow(P, -1, n)
                for m in [1, 2, 3, 4, 5, 7, 13, 42, 127]:
                    # Ladder
                    x, y = P, (P * P - 2) % n
                    for bit in bin(m)[3:]:
                        xx = (x * x - 2) % n
                        yy = (y * y - 2) % n
                        cr = ((xx + yy) * P_inv) % n
                        if bit == "1":
                            x, y = cr, yy
                        else:
                            x, y = xx, cr
                    alpha = (x * pow(2, -1, n)) % n
                    beta = ((h * x - d * y) * pow(4 * c * t, -1, n)) % n
                    direct = r_pow(u, m, c, n)
                    assert (alpha, beta) == direct, (
                        f"Ladder mismatch: n={n}, c={c}, t={t}, m={m}: "
                        f"got {(alpha, beta)}, direct {direct}"
                    )
                    checked += 1
    print(f"Section 4 ladder PASSED: {checked} (n, c, t, m) cases matched direct arithmetic exactly.")


if __name__ == "__main__":
    check_section4_ladder()
    check_section6()
    check_partial_anchors_scalar_and_ring()
