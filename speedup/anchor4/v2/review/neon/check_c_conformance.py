#!/usr/bin/env python3
"""Cross-check actual a4v2-san `count` outputs against an independent Python
implementation of PROOF-v2.md on small composites exercising:
  - partial-order anchors (scalar and torus)
  - Section 6 dyadic condition 3+ (J2=1)
  - Section 7 adaptive learning (q>0, with lacq, lnot, lrej, and rootacc)
"""
import math
import subprocess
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
from check_diff_sylow_and_sec7 import certified_exponent


def parse_kv(line: str) -> dict[str, str]:
    d = {}
    for tok in line.strip().split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            d[k] = v
    return d


def parse_anchor_str(s: str) -> list[tuple[int, int, int]]:
    """Parse '2^2.3^1~1+J2' -> list of (q, kap, gap)."""
    if s == "-":
        return []
    # strip +J2 or +L...
    s = s.split("+")[0]
    res = []
    for part in s.split("."):
        if "~" in part:
            qk, gap_s = part.split("~")
            gap = int(gap_s)
        else:
            qk, gap = part, 0
        q_s, k_s = qk.split("^")
        res.append((int(q_s), int(k_s), gap))
    return res


def verify_count_line(kv: dict[str, str]):
    n = int(kv["n"])
    bits = int(kv["bits"])
    a = int(kv["a"])
    c = int(kv["c"])
    tfix = int(kv["t"])
    chain = int(kv["chain"])
    sa = parse_anchor_str(kv["sa"])
    ta = parse_anchor_str(kv["ta"])
    D = int(kv["D"])
    dm = int(kv["dm"])
    em = int(kv["em"])
    dp = int(kv["dp"])
    ep = int(kv["ep"])
    J2 = int(kv["J2"])
    R = int(kv["ring"])
    r = int(kv["scalar"])
    q_learn = int(kv["q"])
    fewer = int(kv["fewer"])
    exponent = int(kv["exponent"])
    racc = int(kv["racc"])
    racc2 = int(kv["racc2"])
    sacc = int(kv["sacc"])
    lacq = int(kv["lacq"])
    lnot = int(kv["lnot"])
    lrej = int(kv["lrej"])
    frob_c = int(kv["frob"])

    fac = factorize(n)
    nm1, np1 = n - 1, n + 1

    # Check dm, em, dp, ep, D
    dm_exp = 1
    em_exp = 1
    for q, kap, gap in sa:
        dm_exp *= q**kap
        em_exp *= q ** (kap + gap)
    assert dm == dm_exp, f"dm mismatch: {dm} != {dm_exp}"
    assert em == em_exp, f"em mismatch: {em} != {em_exp}"

    dp_exp = 1
    ep_exp = 1
    for q, kap, gap in ta:
        dp_exp *= q**kap
        ep_exp *= q ** (kap + gap)
    assert dp == dp_exp
    assert ep == ep_exp

    D_exp = 1
    torus_two = any(q == 2 for q, _, _ in ta)
    for q, kap, gap in sa:
        if q == 2 and (n % 4 == 3) and torus_two:
            continue
        D_exp *= q**kap
    for q, kap, gap in ta:
        if q == 2 and (n % 4 == 1):
            continue
        D_exp *= q**kap
    if J2:
        assert n % 4 == 1 and chain == 0 and c == a and not ta
        D_exp *= 2
    assert D == D_exp, f"D mismatch: {D} != {D_exp} on {kv}"

    # Check exponent
    e0 = certified_exponent(bits, D, R, dm, r)
    if q_learn:
        e1 = certified_exponent(bits, D, R, dm * q_learn, fewer)
        assert exponent == min(e0, e1), f"exponent mismatch: {exponent} != min({e0}, {e1})"
    else:
        assert exponent == e0, f"exponent mismatch: {exponent} != {e0}"

    # Reconstruct fixed scalar base
    if chain == 1:
        base_s = (tfix * tfix - c) % n
    else:
        base_s = a

    # Build scalar anchor generators
    s_gens = []
    for q, kap, gap in sa:
        v = 0
        tmp = nm1
        while tmp % q == 0:
            tmp //= q
            v += 1
        g = pow(base_s, nm1 // (q**v), n)
        if gap == 0:
            h = pow(g, q ** (v - kap), n)
            s_gens.append((q, kap, 0, h, v))
        else:
            assert kap + gap == v
            s_gens.append((q, kap, gap, g, v))

    # Build torus anchor generators
    t_gens = []
    if ta:
        dt = (tfix * tfix - c) % n
        dt_inv = pow(dt, -1, n)
        u0 = (((tfix * tfix + c) * dt_inv) % n, ((-2 * tfix) * dt_inv) % n)
        for q, kap, gap in ta:
            v = 0
            tmp = np1
            while tmp % q == 0:
                tmp //= q
                v += 1
            g = r_pow(u0, np1 // (q**v), c, n)
            if gap == 0:
                h = r_pow(g, q ** (v - kap), c, n)
                t_gens.append((q, kap, 0, h, v))
            else:
                assert kap + gap == v
                t_gens.append((q, kap, gap, g, v))

    # Exact scalar count
    py_sacc = 0
    for b in range(1, n):
        ok = True
        for q, kap, gap, h, v in s_gens:
            if gap == 0:
                y = pow(b, nm1 // (q**kap), n)
                # membership in <h>
                sub = {pow(h, k, n) for k in range(q**kap)}
                if y not in sub:
                    ok = False
                    break
            else:
                y = pow(b, nm1 // (q**v), n)
                if not lifted_scalar_accept(y, h, q, kap, v, n):
                    ok = False
                    break
        if ok:
            py_sacc += 1
    assert py_sacc == sacc, f"sacc mismatch n={n} a={a}: py={py_sacc} != c={sacc}"

    # Precompute subgroups for fast ring check
    s_subs = []
    for q, kap, gap, h, v in s_gens:
        sub = {pow(h, k, n) for k in range(q**kap)}
        odd = {pow(h, 2 * k + 1, n) for k in range(1 << (kap - 1))} if q == 2 else None
        s_subs.append((q, kap, gap, h, v, sub, odd))

    t_subs = []
    for q, kap, gap, h, v in t_gens:
        sub = {r_pow(h, k, c, n) for k in range(q**kap)}
        odd = {r_pow(h, 2 * k + 1, c, n) for k in range(1 << (kap - 1))} if q == 2 else None
        t_subs.append((q, kap, gap, h, v, sub, odd))

    G_odd = None
    m_3p = None
    if J2:
        s = 0
        u = nm1
        while u % 2 == 0:
            u //= 2
            s += 1
        m_3p = (n * n - 1) // (1 << (s + 1))
        G = (0, pow(a, (u - 1) // 2, n))
        G_odd = {r_pow(G, 2 * k + 1, c, n) for k in range(1 << s)}

    # Exact ring count over H
    H, R_star = build_H_via_CRT(n, fac, c)
    assert len(H) == frob_c, f"frob mismatch n={n}: py={len(H)} != c={frob_c}"

    py_racc = 0
    py_lacq = 0
    py_lnot = 0
    py_lrej = 0
    py_roots = {}
    for z in H:
        nz = r_norm(z, c, n)
        if jacobi(nz, n) >= 0:
            continue
        ok = True
        for q, kap, gap, h, v, sub, odd in s_subs:
            if gap == 0:
                y = pow(nz, nm1 // (q**kap), n)
                if (q == 2 and y not in odd) or (q != 2 and y not in sub):
                    ok = False
                    break
            else:
                y = pow(nz, nm1 // (q**v), n)
                if not lifted_scalar_accept(y, h, q, kap, v, n):
                    ok = False
                    break
        if not ok:
            continue
        if J2:
            if r_pow(z, m_3p, c, n) not in G_odd:
                continue
        if t_subs:
            nz_inv = pow(nz, -1, n)
            zb = r_conj(z, n)
            zr = r_mul(zb, ((zb[0] * nz_inv) % n, (zb[1] * nz_inv) % n), c, n)
            for q, kap, gap, h, v, sub, odd in t_subs:
                if gap == 0:
                    y = r_pow(zr, np1 // (q**kap), c, n)
                    if (q == 2 and y not in odd) or (q != 2 and y not in sub):
                        ok = False
                        break
                else:
                    y = r_pow(zr, np1 // (q**v), c, n)
                    if not lifted_torus_accept(y, h, q, kap, v, c, n):
                        ok = False
                        break
            if not ok:
                continue
        py_racc += 1
        if q_learn:
            gam = pow(nz, nm1 // q_learn, n)
            if gam == 1:
                py_lnot += 1
            elif pow(gam, q_learn, n) != 1 or math.gcd(gam - 1, n) != 1:
                py_lrej += 1
            else:
                py_lacq += 1
                py_roots[gam] = py_roots.get(gam, 0) + 1

    assert py_racc == racc and py_racc == racc2, (
        f"racc mismatch n={n} a={a}: py={py_racc}, c=({racc},{racc2})"
    )
    if q_learn:
        assert (py_lacq, py_lnot, py_lrej) == (lacq, lnot, lrej), (
            f"learn counts mismatch n={n} a={a}: py={(py_lacq, py_lnot, py_lrej)} != c={(lacq, lnot, lrej)}"
        )
        # Check learned roots and rootacc
        c_roots = {}
        if kv["roots"] != "-":
            for item in kv["roots"].split(","):
                g_s, cnt_s, acc_s = item.split(":")
                c_roots[int(g_s)] = (int(cnt_s), int(acc_s))
        assert set(c_roots.keys()) == set(py_roots.keys())
        for g_val, (cnt_c, acc_c) in c_roots.items():
            assert cnt_c == py_roots[g_val]
            # Check scalar count with learned anchor g_val
            gam_sub = {pow(g_val, k, n) for k in range(q_learn)}
            py_r_sacc = 0
            for b in range(1, n):
                if pow(b, nm1 // q_learn, n) not in gam_sub:
                    continue
                ok = True
                for q, kap, gap, h, v, sub, _ in s_subs:
                    if gap == 0:
                        if pow(b, nm1 // (q**kap), n) not in sub:
                            ok = False
                            break
                    else:
                        if not lifted_scalar_accept(pow(b, nm1 // (q**v), n), h, q, kap, v, n):
                            ok = False
                            break
                if ok:
                    py_r_sacc += 1
            assert py_r_sacc == acc_c, f"rootacc mismatch n={n} g={g_val}: py={py_r_sacc} != c={acc_c}"

    return {
        "partial_s": any(gap > 0 for _, _, gap in sa),
        "partial_t": any(gap > 0 for _, _, gap in ta),
        "J2": bool(J2),
        "learn": bool(q_learn),
        "lacq": lacq > 0,
        "racc_pos": racc > 0,
    }


def main():
    # Composites + selected primes that hit J2=1, partial_t, partial_s, and lacq>0
    comp_moduli = ["65", "85", "91", "117", "125", "133", "185", "205", "245", "325", "341", "485", "561", "703"]
    option_sets = [
        (["--no-trial", "--no-fallback", "--force-dyadic", "-S", "-B", "100", "-k", "40", "--all-bases", "--base-limit", "40"], comp_moduli),
        (["--no-trial", "--no-fallback", "--no-dyadic", "-S", "-B", "100", "-k", "40", "--all-bases", "--base-limit", "40"], comp_moduli),
        (["--no-trial", "--no-fallback", "-J", "-B", "100", "-k", "40", "--all-bases", "--base-limit", "25"], comp_moduli),
        (["--no-trial", "--no-fallback", "-P", "-J", "-B", "100", "-k", "40", "--all-bases", "--base-limit", "25"], comp_moduli),
        # Specific J2=1 composite (n=1513, a=77), partial_t prime (n=199), and learning primes (n=43, 157, 229)
        (["--no-trial", "--no-fallback", "--force-dyadic", "-S", "-B", "100", "-k", "40", "-a", "77"], ["1513"]),
        (["--no-trial", "--no-fallback", "-J", "-B", "100", "-k", "40"], ["199"]),
        (["--no-trial", "--no-fallback", "--no-dyadic", "-S", "-B", "100", "-k", "40"], ["43", "157", "229"]),
        (["--no-trial", "--no-fallback", "--force-dyadic", "-S", "-B", "100", "-k", "40"], ["17", "241", "257"]),
    ]
    total = 0
    stats = {"partial_s": 0, "partial_t": 0, "J2": 0, "learn": 0, "lacq": 0, "racc_pos": 0}
    for opts, mods in option_sets:
        cmd = ["./target/a4v2-san"] + opts + ["count"] + mods
        out = subprocess.check_output(cmd, text=True)
        for line in out.splitlines():
            if "verdict=" in line:
                continue
            kv = parse_kv(line)
            st = verify_count_line(kv)
            total += 1
            for k in stats:
                if st[k]:
                    stats[k] += 1
    print(f"C conformance cross-check PASSED: {total} counted (n, a, opts) instances matched 100% exactly.")
    print(f"Coverage: {stats}")


if __name__ == "__main__":
    main()
