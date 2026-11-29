#!/usr/bin/env python3
"""recount.py -- independent recount of the acceptance counts printed by `a4v2 ... count N`.

Written from the notes only: ../../../PROOF.md (Sections 1-3, 6) and ../../PROOF-v2.md
(Sections 1, 5, 6, 7).  Plain Python integers, no code or check taken from ref/.

From a printed line this program takes n, a, c, t, chain and WHICH anchors are in use
(the primes of the sa / ta lists, J2, q).  Everything else is recomputed:

  fixed chains     scalar chain with base a (base N(t+X) when chain=1), torus chain
                   u = (conj(z0)/z0)^((n+1)/F+), anchors, anchors of partial order,
                   tested levels (largest kappa <= v with q^kappa <= 2^20, 2^16 for q=2)
  credits          D, dm, em, dp, ep  (compared with the printed ones)
  ring             units, neg, zero, frob by enumeration of all n^2-1 nonzero elements
  rounds           racc (= racc2), sacc, and for q != 0  lacq / lnot / lrej and the table
                   root:count:scalar-bases-accepted-with-the-extra-anchor
  exponent         e(n; D, R, d, r) of the Theorem (min with e(n; D, R, dq, r') if q != 0)

Enumeration of R, two modes:
  brute     every nonzero z = x + yX is raised to the n-th power and compared with conj z
  filtered  z is raised to the n-th power only if N(z)^(n-1) = 1 (table over the residues).
            This is exact: z^n = conj z with z a unit gives N(z)^n = N(conj z) = N(z).
  both      runs the two and requires identical results (used below a size limit)

usage: recount.py [-j 4] [--brute-max 450] [--both-max 0] [--nmin A] [--nmax B]
                  [--out FILE.jsonl] LINES.txt [LINES.txt ...]
"""
import argparse, json, sys, time
from math import gcd
from multiprocessing import Pool

PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61]  # primes up to 64


def primes_upto(B):
    """the primes up to the bound of option -B (the logs use -B 64)"""
    return [p for p in range(2, B + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


# ------------------------------------------------------------------ small number theory
def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def val(m, q):
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v


def factor(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1
    if n > 1:
        out.append((n, 1))
    return out


# ------------------------------------------------------------------ R = (Z/n)[X]/(X^2 - c)
class Ring:
    def __init__(self, n, c):
        self.n, self.c = n, c
        self.one = (1, 0)
        self.minus_one = (n - 1, 0)

    def mul(self, a, b):
        n, c = self.n, self.c
        return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)

    def pow(self, z, e):
        r = (1, 0)
        while e:
            if e & 1:
                r = self.mul(r, z)
            z = self.mul(z, z)
            e >>= 1
        return r

    def conj(self, z):
        return (z[0], (-z[1]) % self.n)

    def norm(self, z):
        return (z[0] * z[0] - self.c * z[1] * z[1]) % self.n

    def conj_over(self, z):
        """conj(z) / z for a unit z"""
        inv = pow(self.norm(z), -1, self.n)
        cz = self.conj(z)
        sq = self.mul(cz, cz)
        return (sq[0] * inv % self.n, sq[1] * inv % self.n)


class Scalars:
    def __init__(self, n):
        self.n = n
        self.one = 1
        self.minus_one = n - 1

    def mul(self, a, b):
        return a * b % self.n

    def pow(self, z, e):
        return pow(z, e, self.n)


# ------------------------------------------------------------------ enumeration of R
def scan_brute(n, c):
    """units, neg, zero, the list H of (x, y, jacobi(N)), and the number of nonzero
    NON-units with z^n = conj z; every nonzero element is raised to the n-th power"""
    bits = bin(n)[3:]
    unit = [1 if gcd(r, n) == 1 else 0 for r in range(n)]
    jac = [jacobi(r, n) for r in range(n)]
    units = neg = zero = frob_nonunit = 0
    H = []
    for y in range(n):
        cy2 = c * y * y
        ny = (n - y) % n
        for x in range(n):
            if x == 0 and y == 0:
                continue
            rx, ry = x, y
            for b in bits:
                rx, ry = (rx * rx + c * ry * ry) % n, (2 * rx * ry) % n
                if b == "1":
                    rx, ry = (rx * x + c * ry * y) % n, (rx * y + ry * x) % n
            fro = rx == x and ry == ny
            N = (x * x - cy2) % n
            if unit[N]:
                units += 1
                if jac[N] == -1:
                    neg += 1
                if fro:
                    H.append((x, y, jac[N]))
            else:
                zero += 1
                if fro:
                    frob_nonunit += 1
    return dict(units=units, neg=neg, zero=zero, H=H, frob_nonunit=frob_nonunit)


def scan_filtered(n, c):
    """the same without the count of non-unit solutions; z^n only where N(z)^(n-1) = 1"""
    bits = bin(n)[3:]
    unit = [1 if gcd(r, n) == 1 else 0 for r in range(n)]
    jac = [jacobi(r, n) for r in range(n)]
    isneg = [1 if j == -1 else 0 for j in jac]
    inL = [1 if (unit[r] and pow(r, n - 1, n) == 1) else 0 for r in range(n)]
    sq = [x * x % n for x in range(n)]
    units = neg = 0
    H = []
    for y in range(n):
        cy2 = c * sq[y] % n
        row = [(s - cy2) % n for s in sq]
        units += sum(map(unit.__getitem__, row))
        neg += sum(map(isneg.__getitem__, row))
        ny = (n - y) % n
        for x in [x for x, N in enumerate(row) if inL[N]]:
            rx, ry = x, y
            for b in bits:
                rx, ry = (rx * rx + c * ry * ry) % n, (2 * rx * ry) % n
                if b == "1":
                    rx, ry = (rx * x + c * ry * y) % n, (rx * y + ry * x) % n
            if rx == x and ry == ny:
                H.append((x, y, jac[row[x]]))
    return dict(units=units, neg=neg, zero=n * n - 1 - units, H=H, frob_nonunit=None)


# ------------------------------------------------------------------ fixed chains (notes: PROOF.md 3, PROOF-v2.md 1 and 5)
LIMIT_ODD, LIMIT_TWO = 1 << 20, 1 << 16


def tested_level(q, top):
    """largest kappa <= top with q^kappa <= 2^20 (2^16 for q = 2)"""
    lim = LIMIT_TWO if q == 2 else LIMIT_ODD
    k = 0
    while k < top and q ** (k + 1) <= lim:
        k += 1
    return k


def chain_components(G, base_power, F, Q, m, first_coord):
    """components g_q = w^(F/q^v) of w = base_power, for the primes Q of m = n-1 or n+1.
    Returns (anchors, problems).  anchors[q] = dict(g, j, v, kind) with kind full/partial/
    dropped.  G is the group arithmetic (Scalars or Ring), first_coord maps an element to
    the residue whose difference from 1 enters the gcd."""
    n = G.n
    problems, anchors = [], {}
    prod = prod_full = 1
    for q in Q:
        v = val(m, q)
        g = G.pow(base_power, F // q ** v)
        if q == 2:
            if G.pow(g, 1 << (v - 1)) != G.minus_one:
                problems.append("component of 2: g^(2^(v-1)) != -1")
            anchors[2] = dict(g=g, j=v, v=v, kind="full")
            continue
        j, x = 0, g
        while x != G.one and j <= v:
            x = G.pow(x, q)
            j += 1
        if j > v:
            problems.append("q=%d: g^(q^v) != 1" % q)
            anchors[q] = dict(g=g, j=None, v=v, kind="bad")
            continue
        if j == 0:
            anchors[q] = dict(g=g, j=0, v=v, kind="dropped")
            continue
        if j == v:
            kind = "full"
        elif q ** v <= LIMIT_ODD:
            kind = "partial"
        else:
            anchors[q] = dict(g=g, j=j, v=v, kind="dropped")
            continue
        anchors[q] = dict(g=g, j=j, v=v, kind=kind)
        x = first_coord(G.pow(g, q ** (j - 1))) - 1
        prod = prod * x % n
        if kind == "full":
            prod_full = prod_full * x % n
    if gcd(prod, n) != 1:
        # the product over the kept odd q.  If only the anchors of partial order spoil it, the
        # line can still come from a run that does not keep them (option --no-lift)
        if gcd(prod_full, n) == 1:
            problems.append("INFO gcd(prod(g^(q^(j-1)) - 1), n) != 1 with the anchors of partial order, = 1 without them (possible only with --no-lift)")
        else:
            problems.append("gcd(prod(g^(q^(j-1)) - 1), n) != 1")
    return anchors, problems


def fixed_chains(n, a, c, t, chain, primes=PRIMES):
    """anchors of both sides exactly as the notes describe the fixed chains"""
    Qm = [q for q in primes if (n - 1) % q == 0]
    Qp = [q for q in primes if (n + 1) % q == 0 and (q != 2 or n % 4 == 3)]
    Fm = 1
    for q in Qm:
        Fm *= q ** val(n - 1, q)
    Fp = 1
    for q in Qp:
        Fp *= q ** val(n + 1, q)
    S, R = Scalars(n), Ring(n, c)
    out = dict(Qm=Qm, Qp=Qp, Fm=Fm, Fp=Fp, problems=[])
    if jacobi(c, n) != -1:
        out["problems"].append("(c/n) != -1")
    z0 = (t % n, 1)
    if chain == 1:
        beta = R.norm(z0)  # ring chain first: the scalar chain has base N(z0)
        if R.pow(z0, n) != R.conj(z0):
            out["problems"].append("ring chain: z0^n != conj z0")
    else:
        beta = a % n
    out["beta"] = beta
    w = pow(beta, (n - 1) // Fm, n)
    sa, prob = chain_components(S, w, Fm, Qm, n - 1, lambda x: x)
    out["sa"] = sa
    out["problems"] += ["scalar " + p for p in prob]
    out["ta"] = {}
    if t and gcd(R.norm(z0), n) == 1:
        out["jac_z0"] = jacobi(R.norm(z0), n)
        u0 = R.conj_over(z0)
        u = R.pow(u0, (n + 1) // Fp)
        ta, prob = chain_components(R, u, Fp, Qp, n + 1, lambda x: x[0])
        if 2 not in Qp and Qp:
            q = Qp[0]
            if R.pow(ta[q]["g"], q ** ta[q]["v"]) != R.one:
                prob.append("first listed q=%d: g^(q^v) != 1" % q)
        out["ta"] = ta
        out["ta_problems"] = ["torus " + p for p in prob]
    return out


# ------------------------------------------------------------------ membership (PROOF-v2.md 5)
def subgroup(G, h, order):
    """list of h^0 .. h^(order-1)"""
    out, x = [], G.one
    for _ in range(order):
        out.append(x)
        x = G.mul(x, h)
    return out


class Anchor:
    """one anchor in use: the acceptance condition for a projection"""

    def __init__(self, G, m, q, info):
        self.G, self.m, self.q = G, m, q
        self.v, self.j, self.kind = info["v"], info["j"], info["kind"]
        g = info["g"]
        if self.kind == "full":
            self.kappa = tested_level(q, self.v)
            self.sep = self.kappa
            self.h = G.pow(g, q ** (self.v - self.kappa))
        else:  # partial order q^j, used at its full order
            self.kappa = self.j
            self.sep = self.v
            self.h = g
        self.exp = m // q ** self.sep  # exponent of the projection
        elems = subgroup(G, self.h, q ** self.kappa)
        self.group = set(elems)
        self.proper = len(self.group) == q ** self.kappa  # h has order q^kappa modulo n
        self.gens = set(e for i, e in enumerate(elems) if i % q)  # for q = 2: the odd powers
        self.power = q ** self.kappa
        self.gap = self.v - self.j

    def accepts(self, y, odd=False):
        """y is the projection (element)^(m / q^sep).  odd=True: an odd power is required (q = 2 in a ring round)"""
        G, q = self.G, self.q
        if self.kind == "full":
            return (y in self.gens) if odd else (y in self.group)
        # lifted condition for an element y with y^(q^v) = 1
        if G.pow(y, q ** self.v) != G.one:
            return False
        x, ell = G.pow(y, q ** self.j), 0
        while x != G.one:
            x = G.pow(x, q)
            ell += 1
        tt = G.pow(y, q ** ell)
        return (tt in self.group) if ell == 0 else (tt in self.gens)


def parse_list(s):
    """'2^2.5^1~3+J2' -> [(2, 2, 0), (5, 1, 3)], ['J2']"""
    if s == "-":
        return [], []
    main, *extra = s.split("+")
    out = []
    for tok in main.split("."):
        qk, _, gap = tok.partition("~")
        q, _, k = qk.partition("^")
        out.append((int(q), int(k), int(gap) if gap else 0))
    return out, extra


# ------------------------------------------------------------------ the exponent of the Theorem (PROOF.md 6)
ROWS = [(2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5), (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15)]


def exponent(bits, D, R, d, r):
    best = None
    for Om, w, tau, num, den in ROWS:
        delta = max(0, (num * (bits - 1)) // den - tau)
        e = R * delta + ((D ** (R * (w - 1)) * d ** (r * (Om - 1))).bit_length() - 1)
        best = e if best is None else min(best, e)
    return min(best, (D ** (4 * R) * d ** (4 * r)).bit_length() - 1)


# ------------------------------------------------------------------ one printed line
def recount_line(rec, scan):
    n, a, c, t, chain = (int(rec[k]) for k in ("n", "a", "c", "t", "chain"))
    s = val(n - 1, 2)
    S, R = Scalars(n), Ring(n, c)
    notes = []
    mine = {}
    fc = fixed_chains(n, a, c, t, chain, primes_upto(int(rec["B"])) if "B" in rec else PRIMES)
    notes += fc["problems"]
    sa_used, sa_extra = parse_list(rec["sa"])
    ta_used, ta_extra = parse_list(rec["ta"])
    J2, ql = int(rec["J2"]), int(rec["q"])
    if ("J2" in sa_extra) != bool(J2):
        notes.append("the +J2 mark of sa and the field J2 differ")
    if ta_used:
        notes += fc.get("ta_problems", [])
        if fc.get("jac_z0") != -1:
            notes.append("torus anchors in use but (N(z0)/n) != -1")
    # anchors in use, from the recomputed chains
    sA, tA = [], []
    for used, found, G, m, dest, side in ((sa_used, fc["sa"], S, n - 1, sA, "scalar"), (ta_used, fc["ta"], R, n + 1, tA, "torus")):
        for q, k, gap in used:
            info = found.get(q)
            if info is None or info["kind"] not in ("full", "partial"):
                notes.append("%s anchor at %d is printed as in use but the recomputed chain gives %s" % (side, q, info and info["kind"]))
                continue
            A = Anchor(G, m, q, info)
            if not A.proper:
                notes.append("%s anchor at %d: h does not have order q^kappa modulo n" % (side, q))
            if (A.kappa, A.gap) != (k, gap):
                notes.append("%s anchor at %d: printed %d^%d~%d, recomputed %d^%d~%d (j=%d v=%d %s)" % (side, q, q, k, gap, q, A.kappa, A.gap, A.j, A.v, A.kind))
            dest.append(A)
    if any("--no-lift" in x for x in notes) and any(A.kind == "partial" for A in sA + tA):
        notes.append("anchor of partial order in use although the gcd test over the kept anchors fails")
    if not any(A.q == 2 for A in sA):
        notes.append("2 is not among the scalar anchors in use")
    # credits
    dm = em = dp = ep = D = 1
    for A in sA:
        dm *= A.power
        em *= A.q ** A.sep
        if A.q != 2:
            D *= A.power
    for A in tA:
        dp *= A.power
        ep *= A.q ** A.sep
        if A.q != 2:
            D *= A.power
    two_t = [A for A in tA if A.q == 2]
    two_s = [A for A in sA if A.q == 2]
    if J2:
        D <<= s + 1
        if n % 4 != 1 or tA or c != a or chain == 1 or s > 16 or (two_s and two_s[0].kappa != s):
            notes.append("J2 in use outside the hypotheses of Section 6 (n = 1 mod 4, no torus anchor, c = a, scalar chain with base a, s <= 16)")
    elif two_t:
        D *= two_t[0].power
    elif two_s:
        D *= two_s[0].power
    mine.update(D=D, dm=dm, em=em, dp=dp, ep=ep)
    # condition 3+: z^((n^2-1)/2^(s+1)) = G^j, j odd, G = a^((u-1)/2) X
    if J2:
        u = (n - 1) >> s
        G = (0, pow(a, (u - 1) // 2, n))
        G2 = R.mul(G, G)
        if G2 != (fc["sa"][2]["g"], 0):
            notes.append("G^2 != g_2")
        oddG, x = set(), G
        for _ in range(1 << s):
            oddG.add(x)
            x = R.mul(x, G2)
        mJ = (n * n - 1) >> (s + 1)
    # ---- scalar round: every b in [1, n-1]
    def scalar_ok(b):
        for A in sA:
            if not A.accepts(pow(b, A.exp, n)):
                return False
        return True

    bits = n.bit_length()
    Rr, r, fewer = int(rec["ring"]), int(rec["scalar"]), int(rec["fewer"])
    e = exponent(bits, D, Rr, dm, r)
    if ql:
        e = min(e, exponent(bits, D, Rr, dm * ql, fewer))
        if (n - 1) % ql or val(n - 1, ql) != 1 or ql > 47 or ql % 2 == 0 or ql not in fc["Qm"]:
            notes.append("learning prime outside the hypotheses of Section 7 (odd q <= 47 of Q-, q || n-1)")
        if fc["sa"].get(ql, {}).get("kind") in ("full", "partial"):
            notes.append("learning prime %d: the fixed base DID give an anchor there" % ql)
        if tA or J2:
            notes.append("learning together with torus anchors or condition 3+")
        if r < 1 or Rr < 1:
            notes.append("learning with R < 1 or r < 1")
        if not 0 <= fewer <= r:
            notes.append("r' > r")
        if fewer and exponent(bits, D, Rr, dm * ql, fewer - 1) >= e and exponent(bits, D, Rr, dm * ql, fewer - 1) >= exponent(bits, D, Rr, dm, r):
            notes.append("INFO r' is not the least number of scalar rounds reaching the exponent of the plan")
    elif fewer != r:
        notes.append("fewer != scalar without learning")
    mine["exponent"] = e
    if scan is None:  # plan only: anchors, credits, exponent
        diffs = {}
        for key in ("D", "dm", "em", "dp", "ep", "exponent"):
            if int(rec[key]) != mine[key]:
                diffs[key] = (int(rec[key]), mine[key])
        if int(rec.get("bits", bits)) != bits:
            diffs["bits"] = (int(rec["bits"]), bits)
        return dict(n=n, a=a, c=c, t=t, chain=chain, sa=rec["sa"], ta=rec["ta"], J2=J2, q=ql, diffs=diffs, notes=notes,
                    racc=0, sacc=0, lacq=0, frob=0, frob_nonunit=None, line=rec["_line"])
    accepted_b = [b for b in range(1, n) if scalar_ok(b)]
    mine["sacc"] = len(accepted_b)
    # ---- ring round: every unit with z^n = conj z (condition 1), from the enumeration
    mine.update(units=scan["units"], neg=scan["neg"], zero=scan["zero"], frob=len(scan["H"]))
    racc_neg = racc_any = 0
    lacq = lnot = lrej = 0
    roots = {}
    for x, y, jac in scan["H"]:
        z = (x, y)
        N = R.norm(z)
        ok = True
        for A in sA:
            if not A.accepts(pow(N, A.exp, n), odd=(A.q == 2)):
                ok = False
                break
        if ok and tA:
            uz = R.conj_over(z)
            for A in tA:
                if not A.accepts(R.pow(uz, A.exp), odd=(A.q == 2)):
                    ok = False
                    break
        if ok and J2 and R.pow(z, mJ) not in oddG:
            ok = False
        if not ok:
            continue
        racc_any += 1
        if jac != -1:
            continue
        racc_neg += 1
        if scan.get("collect") is not None:
            scan["collect"].append((x, y))
        if ql:
            gam = pow(N, (n - 1) // ql, n)
            if gam == 1:
                lnot += 1
            elif pow(gam, ql, n) != 1 or gcd(gam - 1, n) != 1:
                lrej += 1
            else:
                lacq += 1
                roots[gam] = roots.get(gam, 0) + 1
    mine.update(racc=racc_neg, racc2=racc_neg, lacq=lacq, lnot=lnot, lrej=lrej)
    if racc_any != racc_neg:
        notes.append("INFO %d elements with (N/n) = +1 satisfy all conditions of the ring round" % (racc_any - racc_neg))
    table = {}
    for gam, cnt in roots.items():
        grp = set(subgroup(S, gam, ql))
        table[gam] = (cnt, sum(1 for b in accepted_b if pow(b, (n - 1) // ql, n) in grp))
    if roots and int(rec["fewer"]) == 0:
        # r' = 0: no scalar round follows a learnt root.  The program then prints n-1 as the
        # third number (a4v2.c, a4_count: "rootacc[i] = n - 1; if (!fewer) continue;"), which
        # is not what the task text says the field means; nothing in the notes covers it.
        notes.append("INFO fewer=0 with a learnt root: third number of roots= compared with n-1 (true count with the extra anchor: %s)"
                     % sorted(set(v[1] for v in table.values())))
        table = {g: (cnt, n - 1) for g, (cnt, acc) in table.items()}
    mine["roots"] = table
    # ---- comparison
    diffs = {}
    for key in ("D", "dm", "em", "dp", "ep", "units", "neg", "zero", "frob", "racc", "racc2", "sacc", "lacq", "lnot", "lrej", "exponent"):
        if int(rec[key]) != mine[key]:
            diffs[key] = (int(rec[key]), mine[key])
    printed_roots = {}
    if rec["roots"] != "-":
        for item in rec["roots"].split(","):
            g, cnt, acc = (int(v) for v in item.split(":"))
            if g in printed_roots:
                notes.append("root %d printed twice" % g)
            printed_roots[g] = (cnt, acc)
    if printed_roots != table:
        diffs["roots"] = (sorted(printed_roots.items()), sorted(table.items()))
    if int(rec.get("overflow", "0")):
        notes.append("overflow=%s" % rec["overflow"])
    if int(rec.get("bits", bits)) != bits:
        diffs["bits"] = (int(rec["bits"]), bits)
    return dict(n=n, a=a, c=c, t=t, chain=chain, sa=rec["sa"], ta=rec["ta"], J2=J2, q=ql, diffs=diffs, notes=notes,
                racc=racc_neg, sacc=mine["sacc"], lacq=lacq, frob=mine["frob"], frob_nonunit=scan["frob_nonunit"],
                line=rec["_line"])


def parse(line):
    rec = {}
    for tok in line.split():
        key, _, v = tok.partition("=")
        rec[key] = v
    rec["_line"] = line.strip()
    return rec


def work(task):
    n, c, mode, lines = task
    t0 = time.time()
    if mode == "plan":
        return n, c, mode, 0.0, 0.0, [recount_line(parse(l), None) for l in lines]
    if mode == "brute":
        scan = scan_brute(n, c)
    elif mode == "filtered":
        scan = scan_filtered(n, c)
    else:
        scan = scan_brute(n, c)
        other = scan_filtered(n, c)
        for key in ("units", "neg", "zero"):
            if scan[key] != other[key]:
                raise SystemExit("brute and filtered enumeration differ at n=%d c=%d: %s" % (n, c, key))
        if sorted(scan["H"]) != sorted(other["H"]):
            raise SystemExit("brute and filtered enumeration differ at n=%d c=%d: H" % (n, c))
    t1 = time.time()
    out = [recount_line(parse(l), scan) for l in lines]
    return n, c, mode, t1 - t0, time.time() - t1, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+")
    ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--brute-max", type=int, default=450, help="brute enumeration for n <= this, filtered above")
    ap.add_argument("--both-max", type=int, default=0, help="both enumerations (and their comparison) for n <= this")
    ap.add_argument("--nmin", type=int, default=0)
    ap.add_argument("--nmax", type=int, default=10 ** 9)
    ap.add_argument("--out", default=None)
    ap.add_argument("--plan-only", action="store_true", help="probe lines: anchors, credits and exponent only")
    args = ap.parse_args()
    if args.j > 4:
        raise SystemExit("at most 4 workers")
    groups = {}
    nlines = 0
    for f in args.files:
        for line in open(f):
            if not line.startswith("n=") or " racc=" not in line or " verdict=" in line:
                continue
            rec = parse(line)
            n = int(rec["n"])
            if not args.nmin <= n <= args.nmax:
                continue
            groups.setdefault((n, int(rec["c"])), []).append(line)
            nlines += 1
    tasks = []
    for (n, c), lines in groups.items():
        mode = "plan" if args.plan_only else "both" if n <= args.both_max else ("brute" if n <= args.brute_max else "filtered")
        tasks.append((n, c, mode, lines))
    tasks.sort(key=lambda tk: -tk[0])
    t0 = time.time()
    results, scan_time, line_time = [], 0.0, 0.0
    modes = {}
    with Pool(args.j) as pool:
        for n, c, mode, ts, tl, out in pool.imap_unordered(work, tasks, chunksize=64 if args.plan_only else 1):
            results += out
            scan_time += ts
            line_time += tl
            modes[mode] = modes.get(mode, 0) + 1
    results.sort(key=lambda r: (r["n"], r["a"], r["line"]))
    if args.out:
        with open(args.out, "w") as fh:
            for r in results:
                fh.write(json.dumps(r, default=str) + "\n")
    bad = [r for r in results if r["diffs"]]
    noted = [r for r in results if r["notes"]]
    feat = dict(lines=len(results), partial=0, torus_partial=0, J2=0, learning=0, learnt=0, torus=0, chain1=0, chain2=0, racc_nonempty=0, frob_nonunit_checked=0, frob_nonunit_nonzero=0)
    for r in results:
        feat["partial"] += "~" in r["sa"] or "~" in r["ta"]
        feat["torus_partial"] += "~" in r["ta"]
        feat["J2"] += r["J2"] == 1
        feat["learning"] += r["q"] != 0
        feat["learnt"] += r["lacq"] > 0
        feat["torus"] += r["ta"] != "-"
        feat["chain1"] += r["chain"] == 1
        feat["chain2"] += r["chain"] == 2
        feat["racc_nonempty"] += r["racc"] > 0
        if r["frob_nonunit"] is not None:
            feat["frob_nonunit_checked"] += 1
            feat["frob_nonunit_nonzero"] += r["frob_nonunit"] > 0
    print("lines read %d, distinct (n, c) %d, enumeration modes %s" % (nlines, len(groups), modes))
    print("n range %d .. %d" % (min(r["n"] for r in results), max(r["n"] for r in results)))
    print("coverage: " + " ".join("%s=%d" % kv for kv in feat.items()))
    print("lines with a difference: %d" % len(bad))
    for r in bad[:60]:
        print("  DIFF n=%d a=%d c=%d t=%d sa=%s ta=%s J2=%d q=%d :: %s" % (r["n"], r["a"], r["c"], r["t"], r["sa"], r["ta"], r["J2"], r["q"], r["diffs"]))
        print("       " + r["line"])
    print("lines with a remark: %d" % len(noted))
    kinds = {}
    for r in noted:
        for x in r["notes"]:
            key = x.split(":")[0] if x.startswith("INFO") else x
            key = "INFO n elements with (N/n) = +1 satisfy all conditions of the ring round" if "satisfy all conditions" in x else key
            key = "INFO fewer=0 with a learnt root" if "fewer=0 with a learnt root" in x else key
            kinds.setdefault(key, []).append(r)
    for key, rs in sorted(kinds.items(), key=lambda kv: -len(kv[1])):
        print("  %5d  %s   e.g. n=%d a=%d c=%d t=%d sa=%s ta=%s" % (len(rs), key, rs[0]["n"], rs[0]["a"], rs[0]["c"], rs[0]["t"], rs[0]["sa"], rs[0]["ta"]))
    print("time: wall %.1fs, enumeration %.1fs cpu, lines %.1fs cpu" % (time.time() - t0, scan_time, line_time))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
