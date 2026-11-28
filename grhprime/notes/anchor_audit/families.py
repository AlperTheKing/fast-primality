#!/usr/bin/env python3
"""families.py CARM3FILE [SECTIONS] - structured families beyond the exhaustive sweeps.
(SECTIONS: comma-separated subset of 1,2,3,4,5; default all.)

Everything here uses exact integer / rational arithmetic.  For every listed
example the acceptance statistics are computed by struct_stats (linear
congruences in the cyclic factors) and, when the prime powers are small enough,
again by crt_stats (CRT brute force over the units of each prime power); both
are compared with the closed formulas.

Sections printed (markdown):
  1. three-prime Carmichael numbers with smallest prime factor in the range of
     CARM3FILE (output of carm3.c; complete for that range): how many fall in
     each branch, how many attain the bound, smallest eligible examples,
     smallest examples above 2^64;
  2. the family (x+1)(3x+1)(5x+1);
  3. semiprime families q - 1 = (c/a)(p - 1), p >= 1009;
  4. prime powers and non-squarefree numbers;
  5. generalised anchoring at level k for numbers with large s.
"""
import sys
from fractions import Fraction
from math import isqrt, prod

from phi_exact import (C_level, accept_prob, closed_form, crt_stats, fmt_line, is_square,
                       struct_stats, v2)

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
CRT_LIMIT = 300_000            # largest prime power for which crt_stats is run


def is_prime(n):
    """deterministic Miller-Rabin, valid for n < 3.3e24 (bases = first 12 primes)."""
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in SMALL:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def branch(N):
    return "S7" if N % 4 == 3 else ("Phi4" if N % 8 == 5 else "Phi8")


def screens(N):
    """(square, 8N+1 square, 16N+9 square)"""
    return is_square(N), is_square(8 * N + 1), is_square(16 * N + 9)


def rejected(N):
    sq, tri, q16 = screens(N)
    return sq or tri or (N % 8 == 1 and q16)


def exact(fac, want_crt=True, crt_limit=CRT_LIMIT):
    """acceptance probability of the applicable procedure, with cross-checks.
    returns (branch, P exact, per-round description, methods used)"""
    N = prod(p ** e for p, e in fac)
    br = branch(N)
    cf = closed_form(fac)
    st = struct_stats(fac, kmax=min(cf["s"], 6))
    methods = "struct"
    if want_crt and max(p ** e for p, e in fac) <= crt_limit:
        st2 = crt_stats(fac, kmax=min(cf["s"], 6))
        assert fmt_line(st) == fmt_line(st2), (fac, fmt_line(st), fmt_line(st2))
        methods = "struct+crt"
    assert st["L"] == cf["L"], fac                      # Monier
    assert st["Fp"] == 0
    assert st["L"] * cf["idx"] <= st["phi"]
    if N % 4 == 1 and not is_square(N):
        assert Fraction(st["F"], st["M"]) == cf["A"], fac
        for k, lv in st["levels"].items():
            assert lv[2] == lv[3] and Fraction(lv[3], st["M"]) == C_level(cf, k), (fac, k)
            assert lv[0] == 2 ** ((k - 1) * len(fac)) and lv[1] == st["F"]
    if br == "S7":
        dens = Fraction(st["L"], st["phi"])
        return br, dens ** 7, f"L/phi = {dens}", methods
    k, m = (2, 4) if br == "Phi4" else (3, 3)
    P = accept_prob(st, k, m)
    assert P == cf["A"] * C_level(cf, k) ** (m - 1)
    return br, P, f"A = {cf['A']}, {'B' if k == 2 else 'C'} = {C_level(cf, k)}", methods


def facs(ps):
    return [(p, 1) for p in ps]


def show(P):
    return f"{P.numerator}/{P.denominator}" if P.denominator < 10 ** 12 else f"{float(P):.4e}"


# ------------------------------------------------------------------ 1 ----
def section_carm3(fn):
    rows = []
    for ln in open(fn):
        p, q, r, N = map(int, ln.split())
        assert p * q * r == N
        rows.append((N, p, q, r))
    rows.sort()
    pmin, pmax = min(r[1] for r in rows), max(r[1] for r in rows)
    print(f"## 1. Three-prime Carmichael numbers with smallest prime factor in [{pmin}, {pmax}]\n")
    print(f"{len(rows)} numbers (complete list for these smallest prime factors; "
          f"smallest N = {rows[0][0]}, largest N = {rows[-1][0]}).\n")
    stats = {}
    for N, p, q, r in rows:
        br = branch(N)
        cf = closed_form(facs((p, q, r)))
        if br == "S7":
            top = Fraction(cf["L"], (p - 1) * (q - 1) * (r - 1)) == Fraction(1, 4)
        else:
            top = cf["D"] == 1
        rej = rejected(N)
        s = stats.setdefault(br, dict(n=0, top=0, rej=0, ex=[], big=[]))
        s["n"] += 1
        s["rej"] += rej
        if top and not rej:
            s["top"] += 1
            if len(s["ex"]) < 4:
                s["ex"].append((N, p, q, r))
            if N > 2 ** 64 and len(s["big"]) < 2:
                s["big"].append((N, p, q, r))
    print("| branch | count | rejected by a polygonal screen | eligible and attaining the bound |")
    print("|---|---:|---:|---:|")
    for br in ("S7", "Phi4", "Phi8"):
        s = stats[br]
        print(f"| {br} | {s['n']} | {s['rej']} | {s['top']} |")
    print("\nSmallest eligible examples attaining the bound (all prime factors >= 1009, no screen fires), "
          "and the smallest ones above 2^64:\n")
    print("| branch | N | factorisation | s | exact acceptance probability | per-round data | checked by |")
    print("|---|---:|---|---:|---:|---|---|")
    for br in ("S7", "Phi4", "Phi8"):
        s = stats[br]
        for N, p, q, r in s["ex"] + s["big"]:
            b2, P, desc, meth = exact(facs((p, q, r)))
            assert b2 == br and not rejected(N) and min(p, q, r) > 997
            assert P == Fraction(1, 4 ** 7)
            print(f"| {br} | {N} | {p}·{q}·{r} | {v2(N - 1)} | {show(P)} | {desc} | {meth} |")
    print()


# ------------------------------------------------------------------ 2 ----
def section_135():
    print("## 2. The family N = (x+1)(3x+1)(5x+1)\n")
    print("N - 1 = x(9 + 23x + 15x^2), so N is a Carmichael number whenever the three factors are prime, "
          "3 | x and x = 2 (mod 5).  With x = 2^s * odd all three factors have v2(p-1) = s = v2(N-1).  "
          "Listed: the first eligible member (all factors > 997, no screen fires) and the first one "
          "with x > 1.1e6 (N > 2^64).\n")
    print("| branch | residue condition on x | x | N | bits | s | exact acceptance probability | per-round data | checked by |")
    print("|---|---|---:|---:|---:|---:|---:|---|---|")
    for br, (res, mod), big_crt in (("S7", (42, 60), True), ("Phi4", (12, 120), True),
                                    ("Phi8", (72, 240), True), ("Phi8", (432, 480), False),
                                    ("Phi8", (192, 1920), False)):
        assert res % 3 == 0 and res % 5 == 2
        for start in (res, res + mod * ((1_100_000 - res) // mod + 1)):
            x = start
            for _ in range(2_000_000):
                ps = (x + 1, 3 * x + 1, 5 * x + 1)
                if min(ps) > 997 and all(is_prime(p) for p in ps) and not rejected(prod(ps)):
                    break
                x += mod
            else:
                raise SystemExit("no member found")
            N = prod(ps)
            for p in ps:
                assert (N - 1) % (p - 1) == 0
            big = start > res
            b2, P, desc, meth = exact(facs(ps), want_crt=(not big or big_crt), crt_limit=6_000_000)
            assert b2 == br and P == Fraction(1, 4 ** 7) and (not big or N > 2 ** 64)
            print(f"| {br} | x = {res} (mod {mod}) | {x} | {N} | {N.bit_length()} | {v2(N - 1)} | "
                  f"{show(P)} | {desc} | {meth} |")
    print()


# ------------------------------------------------------------------ 3 ----
def section_semiprimes():
    print("## 3. Semiprime families a(q - 1) = c(p - 1)\n")
    print("N = pq with p = 1 + a w, q = 1 + c w.  Then 4acN + (c - a)^2 = (2acw + a + c)^2.  "
          "With a odd, c even, gcd(a, c) = 1 and p = 1 (mod 4): D = a c.\n")
    fams = [(1, 2, "q = 2p - 1", "8N+1"), (1, 4, "q = 4p - 3", "16N+9"), (1, 6, "q = 6p - 5", "24N+25"),
            (3, 2, "3q = 2p + 1", "24N+1"), (1, 8, "q = 8p - 7", "32N+49"), (1, 3, "q = 3p - 2", "12N+4")]
    print("| family | square discriminant | branch | first example with p, q >= 1009 | exact acceptance | per-round data | screen fires | example above 2^64 | its acceptance |")
    print("|---|---|---|---|---:|---|---|---|---:|")
    for a, c, name, disc in fams:
        for br in ("S7", "Phi4", "Phi8"):
            small = big = None
            for start in (1009 // a + 1, (2 ** 32) // a + 1):
                w = start + (start % 2)                    # w even
                tries = 0
                while tries < 400000:
                    p, q = 1 + a * w, 1 + c * w
                    N = p * q
                    if branch(N) == br and min(p, q) >= 1009 and is_prime(p) and is_prime(q):
                        if start < 2 ** 20:
                            small = (p, q)
                        else:
                            big = (p, q)
                        break
                    w += 2
                    tries += 1
            if small is None:
                continue
            p, q = small
            N = p * q
            y = 2 * a * c * ((p - 1) // a) + a + c
            assert 4 * a * c * N + (c - a) ** 2 == y * y
            b2, P, desc, meth = exact(facs(sorted(small)))
            rej = rejected(N)
            cell = ""
            pb = ""
            if big:
                b3, P3, desc3, _ = exact(facs(sorted(big)), want_crt=False)
                assert P3 == P and b3 == br
                cell, pb = f"{big[0]}·{big[1]}", show(P3)
            print(f"| {name} | {disc} | {br} | {N} = {p}·{q} | {show(P)} | {desc} | "
                  f"{'yes' if rej else 'no'} | {cell} | {pb} |")
    print()


# ------------------------------------------------------------------ 4 ----
def section_powers():
    print("## 4. Prime powers and non-squarefree numbers\n")
    print("| N | factorisation | branch | square | exact acceptance probability | per-round data | checked by |")
    print("|---:|---|---|---|---:|---|---|")
    cases = [[(3, 3)], [(5, 3)], [(7, 3)], [(13, 3)], [(17, 3)], [(5, 2), (13, 1)], [(17, 2), (97, 1)],
             [(3, 2), (7, 1)], [(7, 2), (43, 1)],
             [(1009, 3)], [(1013, 3)], [(1019, 3)], [(1009, 5)], [(1013, 5)], [(1019, 5)],
             [(1009, 2), (1013, 1)], [(1013, 2), (1009, 1)], [(1013, 2), (1021, 1)],
             [(1009, 2), (2017, 1)], [(1013, 2), (12157, 1)], [(1019, 2), (1031, 1)],
             [(1009, 2), (1129, 1)], [(1009, 3), (1013, 1)], [(1009, 2)], [(1013, 2)]]
    for fac in cases:
        N = prod(p ** e for p, e in fac)
        name = "·".join(f"{p}^{e}" if e > 1 else str(p) for p, e in fac)
        if is_square(N):
            st = struct_stats(fac, kmax=3)
            assert st["M"] == 0
            print(f"| {N} | {name} | {branch(N)} | yes | rejected; no unit has Jacobi symbol -1 (M = 0) | "
                  f"L/phi = {Fraction(st['L'], st['phi'])} | struct |")
            continue
        br, P, desc, meth = exact(fac)
        print(f"| {N} | {name} | {br} | no | {show(P)} | {desc} | {meth} |")
    print()


# ------------------------------------------------------------------ 5 ----
def section_levels():
    print("## 5. Anchoring at level k (z = a^((N-1)/2^k)) for numbers with large s\n")
    print("Exact acceptance of the m-round level-k test is S_m / M^m; the table lists c_k / M "
          "(later-round conditional acceptance, the same for every anchor) against 2^(k(1-r)) / D.\n")
    print("| N | factorisation | s | r | D | A = F/M | k: c_k/M (all anchors equal) | checked by |")
    print("|---:|---|---:|---:|---:|---:|---|---|")
    cases = [(257, 641), (97, 193), (193, 257), (769, 12289), (257, 769, 1153), (97, 673, 8161),
             (193, 577, 5569), (241, 1201, 2161), (65537, 65537 * 2 - 1), (12289, 40961)]
    for ps in cases:
        if not all(is_prime(p) for p in ps):
            continue
        fac = facs(ps)
        N = prod(ps)
        cf = closed_form(fac)
        kmax = min(cf["s"], 8 if len(ps) == 2 else 4)      # (2^(k-1))^r anchors are enumerated
        st = struct_stats(fac, kmax=kmax)
        meth = "struct"
        if max(ps) <= 70000:
            assert fmt_line(crt_stats(fac, kmax=kmax)) == fmt_line(st)
            meth = "struct+crt"
        if st["F"] == 0:
            print(f"| {N} | {'·'.join(map(str, ps))} | {cf['s']} | {len(ps)} | - | 0 | first round cannot pass | {meth} |")
            continue
        cells = []
        for k in sorted(st["levels"]):
            lv = st["levels"][k]
            assert lv[2] == lv[3] and Fraction(lv[3], st["M"]) == C_level(cf, k)
            cells.append(f"{k}: {Fraction(lv[3], st['M'])}")
        print(f"| {N} | {'·'.join(map(str, ps))} | {cf['s']} | {len(ps)} | {cf['D']} | "
              f"{Fraction(st['F'], st['M'])} | {', '.join(cells)} | {meth} |")
    print()


if __name__ == "__main__":
    which = sys.argv[2].split(",") if len(sys.argv) > 2 else ["1", "2", "3", "4", "5"]
    if "1" in which:
        section_carm3(sys.argv[1])
    if "2" in which:
        section_135()
    if "3" in which:
        section_semiprimes()
    if "4" in which:
        section_powers()
    if "5" in which:
        section_levels()
