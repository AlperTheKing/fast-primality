#!/usr/bin/env python3
"""
Independent exhaustive check of PROOF.md Lemma 3 (ring round of A4).

Written from PROOF.md sections 1-3 and 5 only (before reading ref/).

For one odd composite non-square n and one c with (c/n) = -1 the script enumerates the
whole ring R = (Z/n)[X]/(X^2 - c):

  * H = {z unit : z^n = conj z} by testing every z whose norm r satisfies r^(n-1) = 1
    (necessary by fact (f)); with --direct every unit of R is tested instead;
  * the sample space S = {z != 0 : Jacobi(N z / n) != +1};
  * ALL scalar anchors (definition of section 2) at every prime of n-1, by brute force
    over (Z/n)^*; ALL torus anchors at every prime of n+1, by brute force over the
    norm-one group T;
  * every tested level 1..v, every distinct subgroup <h> an anchor can generate;
  * every combination "anchor in use or not", for the prime 2 on the n+1 side as well.

For each configuration it computes Pr[accept] exactly as in step 5 of the algorithm
and compares with F * D^(1-omega) and D^(1-Omega), D with the kappa* rule of step 4.
It also checks the intermediate claims of the proof (see the list in `analyze`).
"""
import sys, math, random, itertools, time
from fractions import Fraction


def factor(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        f.append((n, 1))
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


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def is_square(n):
    r = math.isqrt(n)
    return r * r == n


class Ring:
    def __init__(self, n, c):
        self.n = n
        self.c = c % n

    def mul(self, a, b):
        n = self.n
        return ((a[0] * b[0] + self.c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)

    def pow(self, a, e):
        r = (1, 0)
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def conj(self, a):
        return (a[0], (-a[1]) % self.n)

    def norm(self, a):
        return (a[0] * a[0] - self.c * a[1] * a[1]) % self.n


def analyze(n, c, direct=False, cap=3000, rng=None, verbose=False, extended=False, crt=False, hcap=200000):
    """Returns a dict with counters and a list of violations (strings)."""
    out = {"n": n, "c": c, "viol": [], "configs": 0, "eligible": False, "attained": 0, "zero": 0}
    V = out["viol"]
    fac = factor(n)
    om = len(fac)
    Om = sum(e for _, e in fac)
    out["omega"], out["Omega"] = om, Om
    assert n % 2 == 1 and not is_square(n) and (om > 1 or Om > 1)
    assert jacobi(c, n) == -1
    chi = [legendre(c, p) for p, _ in fac]
    out["chi"] = chi
    R = Ring(n, c)
    cm = c % n
    pe = [p ** e for p, e in fac]

    if crt:
        # H through fact (a): H = prod H_i, each H_i by brute force over R_i = R / p_i^e_i
        # (exponent n, the global one).  |R^*| and |S_-| from the formulas that the
        # global enumeration confirmed for every n <= 2000.
        unit = [math.gcd(r, n) == 1 for r in range(n)]
        inL = [unit[r] and pow(r, n - 1, n) == 1 for r in range(n)]
        units = 1
        for (p, e), x in zip(fac, chi):
            units *= p ** (2 * (e - 1)) * (p - 1) * (p - x)
        s_minus = units // 2
        S = s_minus + (n * n - 1 - units)
        out["units"], out["S"] = units, S
        loc = []
        for (p, e), m in zip(fac, pe):
            cmm = c % m
            okn = [r % p != 0 and pow(r, n - 1, m) == 1 for r in range(m)]
            Hi = []
            nb = bin(n)[3:]
            for x1 in range(m):
                cx = cmm * x1 * x1 % m
                for x0 in range(m):
                    if not okn[(x0 * x0 - cx) % m]:
                        continue
                    a0, a1 = x0, x1
                    for b in nb:
                        a0, a1 = (a0 * a0 + cmm * a1 * a1) % m, 2 * a0 * a1 % m
                        if b == "1":
                            a0, a1 = (a0 * x0 + cmm * a1 * x1) % m, (a0 * x1 + a1 * x0) % m
                    if a0 == x0 and (a1 + x1) % m == 0:
                        Hi.append((x0, x1))
            loc.append(Hi)
        out["Hloc"] = [len(h) for h in loc]
        if math.prod(len(h) for h in loc) > hcap:
            out["skipped"] = True
            return out
        basis = [(n // m) * pow(n // m, -1, m) % n for m in pe]
        H = []
        for combo in itertools.product(*loc):
            H.append((sum(z[0] * b for z, b in zip(combo, basis)) % n,
                      sum(z[1] * b for z, b in zip(combo, basis)) % n))
        Hn = len(H)
        out["H"] = Hn
        dfc = 1
        for (p, e), x in zip(fac, chi):
            dfc *= math.gcd(abs(n - p), p * p - 1) if x == -1 else math.gcd(n * n - 1, p - 1)
        if dfc != Hn:
            V.append(f"|H| = {Hn} differs from the product of local counts {dfc}")
        F = Fraction(Hn, units)
        out["F"] = F
        if F > Fraction(1, math.prod(p ** (2 * (e - 1)) for p, e in fac)):
            V.append("F exceeds prod p^(-2(e-1))")
        jcache = {}

        class _J:
            def __getitem__(self, r):
                if r not in jcache:
                    jcache[r] = jacobi(r, n)
                return jcache[r]

        jac = _J()
        # every anchor lies in H (fact (e)): scan H for the norm-one elements
        T = [z for z in H if R.norm(z) == 1]
    else:
        # ---- squares and their roots
        roots = {}
        for x in range(n):
            roots.setdefault(x * x % n, []).append(x)
        dsq = sorted(roots)
        jac = [jacobi(r, n) for r in range(n)]
        unit = [math.gcd(r, n) == 1 for r in range(n)]
        inL = [unit[r] and pow(r, n - 1, n) == 1 for r in range(n)]
        L = [r for r in range(n) if inL[r]]

        # ---- norm histogram over the whole ring
        hist = [0] * n
        cand = []  # (d, d2) pairs of squares with norm in L
        tpairs = []
        for d2 in dsq:
            cd = cm * d2 % n
            w2 = len(roots[d2])
            for d in dsq:
                r = (d - cd) % n
                hist[r] += len(roots[d]) * w2
                if direct:
                    if unit[r]:
                        cand.append((d, d2))
                elif inL[r]:
                    cand.append((d, d2))
                if r == 1:
                    tpairs.append((d, d2))
        assert sum(hist) == n * n
        units = sum(hist[r] for r in range(n) if jac[r] != 0)
        s_minus = sum(hist[r] for r in range(n) if jac[r] == -1)
        s_plus = sum(hist[r] for r in range(n) if jac[r] == 1)
        nonunits_nz = n * n - 1 - units
        S = s_minus + nonunits_nz  # sample space of step 5
        out["units"], out["S"] = units, S
        # |R^*| formula of section 1
        form = 1
        for (p, e), x in zip(fac, chi):
            form *= p ** (2 * (e - 1)) * (p - 1) * (p - x)
        if form != units:
            V.append(f"|R^*| formula: counted {units} formula {form}")
        if 2 * s_minus != units:
            V.append(f"|S_-| = {s_minus} is not |R^*|/2 = {units}/2")

        # ---- H
        nbits = bin(n)[3:]
        H = []
        for d, d2 in cand:
            for x1 in roots[d2]:
                for x0 in roots[d]:
                    a0, a1 = x0, x1
                    for b in nbits:
                        a0, a1 = (a0 * a0 + cm * a1 * a1) % n, 2 * a0 * a1 % n
                        if b == "1":
                            a0, a1 = (a0 * x0 + cm * a1 * x1) % n, (a0 * x1 + a1 * x0) % n
                    if a0 == x0 and (a1 + x1) % n == 0:
                        H.append((x0, x1))
        Hn = len(H)
        out["H"] = Hn
        # DF local counts
        dfc = 1
        for (p, e), x in zip(fac, chi):
            dfc *= math.gcd(abs(n - p), p * p - 1) if x == -1 else math.gcd(n * n - 1, p - 1)
        if dfc != Hn:
            V.append(f"|H| = {Hn} differs from the product of local counts {dfc}")
        F = Fraction(Hn, units)
        out["F"] = F
        # facts (b), (f): exponent divides n^2-1; N(z)^(n-1) = 1; all units
        for z in H:
            nz = R.norm(z)
            if not unit[nz] or not inL[nz]:
                V.append(f"fact (f) fails at z={z}")
                break
        # second-bound ingredient: |H_i| <= |(R_i/p_i)^*|  (checked through the product only)
        if F > Fraction(1, math.prod(p ** (2 * (e - 1)) for p, e in fac)):
            V.append("F exceeds prod p^(-2(e-1))")

        # ---- norm-one group T
        T = []
        for d, d2 in tpairs:
            for x1 in roots[d2]:
                for x0 in roots[d]:
                    T.append((x0, x1))
        tform = math.prod(p ** (e - 1) * (p - x) for (p, e), x in zip(fac, chi))
        if len(T) != tform:
            V.append(f"|T| = {len(T)} formula {tform}")

    # ---- anchors, all of them
    def pfac(m):
        return factor(m)

    scal = {}  # q -> (v, list of anchors g)
    for q, v in pfac(n - 1):
        A = []
        qv = q ** v
        for g in range(1, n):
            if unit[g] and pow(g, qv, n) == 1 and math.gcd(pow(g, qv // q, n) - 1, n) == 1:
                A.append(g)
        exists = all((p - 1) % qv == 0 for p, _ in fac)
        if bool(A) != exists:
            V.append(f"Lemma 1 scalar existence q={q}: anchors {len(A)} criterion {exists}")
        for g in A:  # exact local order q^v
            for m in pe:
                if pow(g, qv // q, m) == 1 or pow(g, qv, m) != 1:
                    V.append(f"Lemma 1 scalar order q={q} g={g}")
        if A:
            scal[q] = (v, A)
    tor = {}
    for q, v in pfac(n + 1):
        A = []
        qv = q ** v
        for g in T:
            if R.pow(g, qv) == (1, 0):
                x = R.pow(g, qv // q)
                if math.gcd(x[0] - 1, n) == 1:
                    A.append(g)
        exists = all((p - x) % qv == 0 for (p, _), x in zip(fac, chi))
        if bool(A) != exists:
            V.append(f"Lemma 1 torus existence q={q}: anchors {len(A)} criterion {exists}")
        for g in A:
            x = R.pow(g, qv // q)
            for m in pe:
                if (x[0] % m, x[1] % m) == (1, 0):
                    V.append(f"Lemma 1 torus order q={q} g={g}")
        if A:
            tor[q] = (v, A)
    out["scal"] = {q: (v, len(A)) for q, (v, A) in scal.items()}
    out["tor"] = {q: (v, len(A)) for q, (v, A) in tor.items()}
    if 2 not in scal:
        return out  # the fixed chain rejects n: the lemma does not apply
    out["eligible"] = True

    # ---- labels of H
    normH = [R.norm(z) for z in H]
    invc = {}
    uH = []
    for z, nz in zip(H, normH):
        if nz not in invc:
            invc[nz] = pow(nz, -1, n)
        zb = R.conj(z)
        w = R.mul(zb, zb)
        uH.append((w[0] * invc[nz] % n, w[1] * invc[nz] % n))
    jac_minus_mask = 0
    for i, nz in enumerate(normH):
        if jac[nz] == -1:
            jac_minus_mask |= 1 << i

    def group_masks(labels):
        d = {}
        for i, y in enumerate(labels):
            d[y] = d.get(y, 0) | (1 << i)
        return d

    # options[(side, q)] = list of (kappa, mask, description); side 0 scalar, 1 torus
    options = {}
    for q, (v, A) in scal.items():
        opts = []
        for kap in range(1, v + 1):
            cache = {}
            lab = []
            e = (n - 1) // q ** kap
            for nz in normH:
                if nz not in cache:
                    cache[nz] = pow(nz, e, n)
                lab.append(cache[nz])
            bylab = group_masks(lab)
            subs = set()
            for g in A:
                h = pow(g, q ** (v - kap), n)
                grp = [1]
                while True:
                    y = grp[-1] * h % n
                    if y == 1:
                        break
                    grp.append(y)
                if len(grp) != q ** kap:
                    V.append(f"scalar h order q={q} kap={kap}")
                subs.add(frozenset(grp))
            # claim: the values lie locally in <h>
            for sub in subs:
                for m in pe:
                    loc = {x % m for x in sub}
                    if any(y % m not in loc for y in bylab):
                        V.append(f"psi_{q} leaves the local image of <h> (kap={kap}, mod {m})")
                    if len(loc) != q ** kap:
                        V.append(f"local image of <h> has order {len(loc)} != {q**kap}")
            for sub in sorted(subs, key=lambda s: sorted(s)):
                if q == 2:
                    sqs = {x * x % n for x in sub}
                    good = sub - sqs  # odd powers of h
                else:
                    good = sub
                mask = 0
                for y in good:
                    mask |= bylab.get(y, 0)
                opts.append((kap, mask, f"s{q}^{kap}"))
        options[(0, q)] = opts
    for q, (v, A) in tor.items():
        opts = []
        for kap in range(1, v + 1):
            cache = {}
            lab = []
            e = (n + 1) // q ** kap
            for u in uH:
                if u not in cache:
                    cache[u] = R.pow(u, e)
                lab.append(cache[u])
            bylab = group_masks(lab)
            subs = set()
            for g in A:
                h = R.pow(g, q ** (v - kap))
                grp = [(1, 0)]
                while True:
                    y = R.mul(grp[-1], h)
                    if y == (1, 0):
                        break
                    grp.append(y)
                if len(grp) != q ** kap:
                    V.append(f"torus h order q={q} kap={kap}")
                subs.add(frozenset(grp))
            for sub in subs:
                for m in pe:
                    loc = {(x[0] % m, x[1] % m) for x in sub}
                    if any((y[0] % m, y[1] % m) not in loc for y in bylab):
                        V.append(f"psi'_{q} leaves the local image of <h'> (kap={kap}, mod {m})")
                    if len(loc) != q ** kap:
                        V.append(f"local image of <h'> has order {len(loc)} != {q**kap}")
            for sub in sorted(subs, key=lambda s: sorted(s)):
                if q == 2:
                    sqs = {R.mul(x, x) for x in sub}
                    good = sub - sqs
                else:
                    good = sub
                mask = 0
                for y in good:
                    mask |= bylab.get(y, 0)
                opts.append((kap, mask, f"t{q}^{kap}"))
        options[(1, q)] = opts
    out["nopts"] = {k: len(v) for k, v in options.items()}

    # ---- proof-level check: labels uniform on the product of the local targets (odd q,
    #      full level), jointly over all primes of both sides
    lab_full = []
    sizes = 1
    for q, (v, A) in scal.items():
        if q == 2:
            continue
        e = (n - 1) // q ** v
        lab_full.append([tuple(pow(nz, e, m) for m in pe) for nz in normH])
        sizes *= q ** (v * om)
    for q, (v, A) in tor.items():
        if q == 2:
            continue
        e = (n + 1) // q ** v
        col = []
        cache = {}
        for u in uH:
            if u not in cache:
                y = R.pow(u, e)
                cache[u] = tuple((y[0] % m, y[1] % m) for m in pe)
            col.append(cache[u])
        lab_full.append(col)
        sizes *= q ** (v * om)
    if lab_full:
        cnt = {}
        for i in range(Hn):
            key = tuple(col[i] for col in lab_full)
            cnt[key] = cnt.get(key, 0) + 1
        if len(cnt) != sizes or len(set(cnt.values())) != 1:
            V.append(f"odd labels not uniform on the product: {len(cnt)} classes of {sizes}, sizes {sorted(set(cnt.values()))[:5]}")

    # ---- all configurations
    keys = sorted(options)
    two_s = (0, 2)
    n4 = n % 4
    choice_lists = []
    for k in keys:
        if k == two_s:
            choice_lists.append(list(range(len(options[k]))))  # always in use
        elif k == (1, 2) and n4 == 1 and not extended:
            choice_lists.append([None])  # the algorithm never puts 2 in Q+ when n = 1 mod 4
        else:
            choice_lists.append([None] + list(range(len(options[k]))))
    total = math.prod(len(c) for c in choice_lists)
    if total <= cap:
        it = itertools.product(*choice_lists)
    else:
        rng = rng or random.Random(n * 1000003 + (c % n))

        def sampler():
            for _ in range(cap):
                yield tuple(rng.choice(cl) for cl in choice_lists)

        it = sampler()
    out["total_configs"] = total
    worst = Fraction(0)
    all_mask = (1 << Hn) - 1
    for combo in it:
        mask = all_mask
        D = 1
        k2s = k2t = None
        for k, ch in zip(keys, combo):
            if ch is None:
                continue
            kap, m, _ = options[k][ch]
            mask &= m
            side, q = k
            if q == 2:
                if side == 0:
                    k2s = kap
                else:
                    k2t = kap
            else:
                D *= q ** kap
        D *= 2 ** (k2t if k2t is not None else k2s)
        accH = mask.bit_count()
        acc = (mask & jac_minus_mask).bit_count()
        out["configs"] += 1
        pr = Fraction(acc, S)
        b1 = F * Fraction(1, D ** (om - 1))
        b2 = Fraction(1, D ** (Om - 1))
        desc = None
        if pr > b1 or pr > b2:
            desc = ".".join(options[k][ch][2] for k, ch in zip(keys, combo) if ch is not None)
            V.append(f"BOUND VIOLATED config {desc}: Pr={pr} F*D^(1-om)={b1} D^(1-Om)={b2} D={D}")
        # finer structure predicted by the proof
        if acc != accH:
            V.append("an element of H passing 2-5 has Jacobi symbol +1 (harmless, noted)")
        if accH * 2 * D ** (om - 1) not in (0, Hn):
            desc = ".".join(options[k][ch][2] for k, ch in zip(keys, combo) if ch is not None)
            V.append(f"count {accH} is neither 0 nor |H| D^(1-om)/2 (|H|={Hn}, D={D}, config {desc})")
        if accH:
            out["attained"] += 1
        else:
            out["zero"] += 1
        for p, _ in fac:
            if (p * p - 1) % D:
                V.append(f"D={D} does not divide p^2-1 for p={p}")
        if b1 > 0 and pr / b1 > worst:
            worst = pr / b1
    out["worst_ratio"] = worst
    return out


def patterns_c(n, fac):
    """one c per sign pattern (chi_i) with (c/n) = -1, plus the algorithm's own c"""
    seen = {}
    own = None
    if n % 4 == 3:
        own = -1
    elif n % 8 == 5:
        own = 2
    else:
        for a in range(2, 4096):
            if all(a % d for d in range(2, int(a ** 0.5) + 1)) and jacobi(a, n) == -1:
                own = a
                break
    res = []
    if own is not None:
        seen[tuple(legendre(own, p) for p, _ in fac)] = own
        res.append(own)
    want = sum(1 for s in itertools.product((1, -1), repeat=len(fac))
               if math.prod(x ** e for x, (_, e) in zip(s, fac)) == -1)
    for cc in range(2, n):
        if len(seen) >= want:
            break
        if jacobi(cc, n) != -1:
            continue
        pat = tuple(legendre(cc, p) for p, _ in fac)
        if pat not in seen:
            seen[pat] = cc
            res.append(cc)
    return res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("lo", type=int)
    ap.add_argument("hi", type=int)
    ap.add_argument("--direct", action="store_true", help="test every unit, no norm pruning")
    ap.add_argument("--cap", type=int, default=3000)
    ap.add_argument("--only", choices=["all", "rich"], default="all",
                    help="rich: only n with an anchor beyond the scalar 2 at level 1")
    ap.add_argument("--extended", action="store_true", help="also 2 on the torus side for n = 1 mod 4")
    ap.add_argument("--list", type=str, default="")
    ap.add_argument("--maxsec", type=float, default=1e9)
    ap.add_argument("--allc", action="store_true", help="every c in [2, n) with (c/n) = -1 and c = -1")
    ap.add_argument("--crt", action="store_true", help="H as the CRT product of the local groups H_i")
    args = ap.parse_args()
    t0 = time.time()
    tot = dict(pairs=0, eligible=0, configs=0, viol=0, attained=0, zero=0)
    worst = (Fraction(0), None)
    ns = [int(x) for x in args.list.split(",")] if args.list else range(args.lo, args.hi + 1)
    by_omega = {}
    for n in ns:
        if n < 9 or n % 2 == 0 or is_square(n):
            continue
        fac = factor(n)
        if len(fac) == 1 and fac[0][1] == 1:
            continue
        if args.allc:
            cs = [c for c in range(2, n) if jacobi(c, n) == -1]
            if n % 4 == 3:
                cs.append(-1)
        else:
            cs = patterns_c(n, fac)
        for c in cs:
            if args.only == "rich":
                chi = [legendre(c, p) for p, _ in fac]
                rich = False
                for q, v in factor(n - 1):
                    if all((p - 1) % q ** v == 0 for p, _ in fac) and (q != 2 or v > 1):
                        rich = True
                if not all((p - 1) % (2 ** factor(n - 1)[0][1]) == 0 for p, _ in fac):
                    continue
                for q, v in factor(n + 1):
                    if all((p - x) % q ** v == 0 for (p, _), x in zip(fac, chi)):
                        if q != 2 or n % 4 == 3:
                            rich = True
                if not rich:
                    continue
            r = analyze(n, c, direct=args.direct, cap=args.cap, extended=args.extended, crt=args.crt)
            tot["pairs"] += 1
            tot["viol"] += len(r["viol"])
            if r["eligible"]:
                tot["eligible"] += 1
                tot["configs"] += r["configs"]
                tot["attained"] += r["attained"]
                tot["zero"] += r["zero"]
                key = (r["omega"], r["Omega"])
                by_omega[key] = by_omega.get(key, 0) + 1
                if r["worst_ratio"] > worst[0]:
                    worst = (r["worst_ratio"], (n, c))
                print(f"n={n} c={c} fac={fac} chi={r['chi']} |H|={r['H']} F={float(r['F']):.3e} "
                      f"scal={r['scal']} tor={r['tor']} configs={r['configs']}/{r['total_configs']} "
                      f"nonzero={r['attained']} worst Pr/(F D^(1-om))={float(r['worst_ratio']):.4f} "
                      f"viol={len(r['viol'])}", flush=True)
            for v in r["viol"][:20]:
                print(f"  VIOLATION n={n} c={c}: {v}", flush=True)
            if time.time() - t0 > args.maxsec:
                print("time limit reached at n =", n)
                break
        else:
            continue
        break
    print("TOTAL", tot, "by (omega,Omega):", dict(sorted(by_omega.items())),
          "worst ratio", float(worst[0]), worst[1], f"time {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
