#!/usr/bin/env python3
"""
c_planner_port.py -- a Python port of the PLANNER of a4.c (written after Step A, by
reading a4.c).  It is NOT derived from PROOF.md: PROOF.md leaves the planner open.

Purpose: a4 prints the plan (sa, ta, dm, dp, D) only when it answers probable-prime.
For a composite that is rejected in a random round the plan is hidden; this port
predicts it (anchors in use, levels, R, r, chain, exponent), so that the exact
acceptance probability of a4_indep.py for "the plan the C program uses" can be
computed for every composite.  The port is validated against every probable-prime
line of the C program (see check_port.py / the step C driver): chain, sa, ta, dm, dp,
D, ring, scalar and E must agree exactly.

The algebra (fixed chains, kept anchors) is taken from a4_indep.py.
"""
import math, os
import a4_indep as A

# a4.c changed during the review.  "2030": sha256 afb9d284... (as first reviewed);
# "2116": sha256 02ccad5b... (planner accepts approx >= k - 1e-6 instead of k + 1e-6).
VERSION = os.environ.get("A4VER", "2116")

COST_RING = 2.65
COST_RING_JOINT = 3.0
COST_SCALAR = 1.0
COST_FIXED_SCALAR = 0.84
COST_FIXED_RING = 2.15
COST_TORUS_CHAIN = 2.15
MAX_RING = 12
MAX_ROUNDS = 40
MAX_ANCHOR = 48
LINEAR_MAX = 48


def anchor_bound(bits):
    b = bits * bits / 48.0
    if b < 2048:
        b = 2048
    if b > 1048576:
        b = 1048576
    return int(b)


def tested_level(q, v):
    cap = (1 << 16) if q == 2 else (1 << 20)
    Q, k = q, 1
    while k < v and Q * q <= cap:
        Q *= q
        k += 1
    return k


def log2z(x):
    """mpz_get_d_2exp (truncating) followed by e + log2(m)."""
    e = x.bit_length()
    if e <= 53:
        m = x / float(1 << e)
    else:
        m = (x >> (e - 53)) / float(1 << 53)
    return float(e) + math.log2(m)


DF_ROW = ((2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5),
          (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15))


def approx_exponent(bits, lD, R, ld, r):
    best = -1.0
    for Om, om, two, num, den in DF_ROW:
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * float(df) + R * (om - 1) * lD + r * (Om - 1) * ld
        if best < 0 or e < best:
            best = e
    e5 = 4.0 * R * lD + 4.0 * r * ld
    return e5 if e5 < best else best


def certified_exponent_c(bits, D, R, d, r):
    """a4.c's certified_exponent, literally (including its 'best < 0' initialisation)."""
    best = -1
    for Om, om, two, num, den in DF_ROW:
        x = D ** (R * (om - 1)) * d ** (r * (Om - 1))
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * df + x.bit_length() - 1
        if best < 0 or e < best:
            best = e
    e5 = (D ** (4 * R) * d ** (4 * r)).bit_length() - 1
    if e5 < best:
        best = e5
    return best


def best_plan(bits, D, d, k, cost_ring):
    lD, ld = log2z(D), log2z(d)
    best = 1e30
    Rout = rout = -1
    for R in range(1, MAX_RING + 1):
        if cost_ring * R >= best:
            break
        for r in range(0, MAX_ROUNDS + 1):
            cost = cost_ring * R + COST_SCALAR * r
            if cost >= best:
                break
            if approx_exponent(bits, lD, R, ld, r) >= (k + 1e-6 if VERSION == "2030" else k - 1e-6) and certified_exponent_c(bits, D, R, d, r) >= k:
                best = cost
                Rout, rout = R, r
                break
            if ld < 0.5:
                break
    return best, Rout, rout


def sqft3_rounds(k):
    return int(math.ceil((k + 4) / math.log2(331776.0) - 1e-12))


def sqft3_cost(bits, k):
    return 0.9 + sqft3_rounds(k) * (2.45 + 300.0 / bits)


def hit_lists(n, bound):
    hm, hp = [2], ([2] if n % 4 == 3 else [])
    for p in A.primes_upto(bound)[1:]:
        s = n % p
        if s == 1 and len(hm) < MAX_ANCHOR:
            hm.append(p)
        elif s == p - 1 and len(hp) < MAX_ANCHOR:
            hp.append(p)
    return hm, hp


def side_order(q, kap, use):
    d = 1
    for i in range(len(q)):
        if use[i]:
            d *= q[i] ** kap[i]
    return d


def ring_credit(n, hm, kapm, usem, hp, kapp, usep):
    D = 1
    one_mod_four = (n & 3) == 1
    torus_two = 0
    if hp is not None:
        for i in range(len(hp)):
            if usep[i] and hp[i] == 2:
                torus_two = 1
    for i in range(len(hm)):
        if not usem[i] or (hm[i] == 2 and not one_mod_four and torus_two):
            continue
        D *= hm[i] ** kapm[i]
    if hp is not None:
        for i in range(len(hp)):
            if not usep[i] or (hp[i] == 2 and one_mod_four):
                continue
            D *= hp[i] ** kapp[i]
    return D


def c_plan(n, k=128, mode=0, no_sqft3=False, bound=None, no_trial=False):
    """What a4.c does with odd n up to (not including) the random rounds.

    mode: 0 automatic, 1 = -S, 2 = -J.  Returns a dict with 'stage':
      'trial-prime' | 'trial-composite' | 'square' | 'mr-noresidue' | 'fallback' |
      'reject' (fixed chain rejects, with 'why') | 'rounds' (plan in the other keys).
    """
    out = {"n": n}
    bits = n.bit_length()
    out["bits"] = bits
    if bound is None:
        bound = anchor_bound(bits)
    out["bound"] = bound
    if not no_trial:
        for p in A.primes_upto(bound)[1:]:
            if n % p == 0:
                out["stage"] = "trial-prime" if n == p else "trial-composite"
                return out
        if bits <= 62 and float(bound) * bound > float(n):
            out["stage"] = "trial-prime"
            return out
    hm, hp = hit_lists(n, bound)
    if A.is_square(n):
        out["stage"] = "square"
        return out
    a = A.least_nonresidue_prime(n, limit=4096)
    if a is None:
        out["stage"] = "mr-noresidue"
        return out
    c = A.discriminant(n, a)
    out.update(a=a, c=c)
    vm = [A.valuation(n - 1, q) for q in hm]
    vp = [A.valuation(n + 1, q) for q in hp]
    kapm = [tested_level(q, v) for q, v in zip(hm, vm)]
    kapp = [tested_level(q, v) for q, v in zip(hp, vp)]
    usem = [1] * len(hm)
    usep = [1] * len(hp)
    sq_cost = 0.5 * k if (no_sqft3 or n <= 200) else sqft3_cost(bits, k)
    out["sq_cost"] = sq_cost

    dm = side_order(hm, kapm, usem)
    D = ring_credit(n, hm, kapm, usem, None, None, None)
    cs = COST_FIXED_SCALAR + best_plan(bits, D, dm, k, COST_RING)[0]
    cj = 1e30
    joint_first = 0
    if hp and mode != 1:
        Dj = ring_credit(n, hm, kapm, usem, hp, kapp, usep)
        cj = COST_FIXED_RING + best_plan(bits, Dj, dm, k, COST_RING_JOINT)[0]
        if cj + 0.2 < cs or mode == 2:
            joint_first = 1
    out.update(cs0=cs, cj0=cj)
    if min(cs, cj) > sq_cost + 0.5:
        out.update(stage="fallback", t=0, chain="scalar")
        return out
    tf = 0
    if joint_first or (hp and mode != 1):
        for tt in range(1, 4096):
            v = tt * tt - c
            j = A.jacobi(v, n)
            if j == 0 and v != 0:
                g = math.gcd(v, n)
                if g != 1 and g != n:
                    out.update(stage="reject", why="factor from the fixed ring element", t=0, chain="scalar")
                    return out
            if j == -1:
                tf = tt
                break
        if not tf:
            joint_first = 0
    out["t"] = tf
    Qm = list(zip(hm, vm))
    Qp = list(zip(hp, vp))
    Fm, Fp = A._prod_levels(Qm), A._prod_levels(Qp)
    ring = A.QuadRing(n, c)
    have_u0 = False
    chain = "scalar"
    u = None
    if joint_first:
        z0 = (tf % n, 1 % n)
        A0 = ring.pow(z0, (n - 1) // Fm)
        B0 = ring.pow(z0, (n + 1) // Fp)
        if ring.mul(ring.pow(A0, Fm), z0) != ring.conj(z0):
            out.update(stage="reject", why="fixed ring element fails Frobenius", chain="scalar")
            return out
        w = ring.norm(A0)
        try:
            u = ring.conj_over(B0)
        except ValueError:
            out.update(stage="reject", why="fixed ring element is not a unit", chain="scalar")
            return out
        have_u0 = True
        chain = "ring"
    else:
        w = pow(a, (n - 1) // Fm, n)
    out["chain"] = chain
    sm = A.scalar_anchors(n, w, Fm, Qm)
    if sm[0] == "reject":
        why = ("fixed base fails Fermat" if "x^q" in sm[1] else
               "fixed base fails Euler" if "x != -1" in sm[1] else
               "order of the fixed base differs among the prime factors")
        out.update(stage="reject", why=why)
        return out
    kept_m = sm[1]
    usem = [1 if q in kept_m else 0 for q in hm]

    if not have_u0 and tf and hp and mode != 1:
        dm = side_order(hm, kapm, usem)
        D = ring_credit(n, hm, kapm, usem, None, None, None)
        cs = best_plan(bits, D, dm, k, COST_RING)[0]
        Dj = ring_credit(n, hm, kapm, usem, hp, kapp, usep)
        cj = COST_TORUS_CHAIN + best_plan(bits, Dj, dm, k, COST_RING_JOINT)[0]
        if cj + 0.25 < cs:
            z0 = (tf % n, 1 % n)
            W0 = ring.pow(z0, (n + 1) // Fp)
            try:
                u = ring.conj_over(W0)
            except ValueError:
                out.update(stage="reject", why="fixed ring element is not a unit")
                return out
            have_u0 = True
            chain = "scalar+torus"
            out["chain"] = chain
    kept_p = {}
    if have_u0:
        tp = A.torus_anchors(n, ring, u, Fp, Qp)
        if tp[0] == "reject":
            why = ("fixed torus element fails u^(n+1) = 1" if "x^q" in tp[1] else
                   "fixed torus element fails Euler" if "x != -1" in tp[1] else
                   "order of the fixed torus element differs among the prime factors")
            out.update(stage="reject", why=why)
            return out
        kept_p = tp[1]
        usep = [1 if q in kept_p else 0 for q in hp]
    else:
        usep = [0] * len(hp)

    dm = side_order(hm, kapm, usem)
    dp = side_order(hp, kapp, usep)
    D = ring_credit(n, hm, kapm, usem, hp, kapp, usep)
    ring_cost = COST_RING_JOINT if have_u0 else COST_RING
    cost, R, r = best_plan(bits, D, dm, k, ring_cost)
    if R < 0 or cost > sq_cost:
        out.update(stage="fallback")
        return out
    for side in (1, 0):
        h = hp if side else hm
        use = usep if side else usem
        for i in range(len(h) - 1, -1, -1):
            if h[i] <= LINEAR_MAX:
                break
            if not use[i]:
                continue
            use[i] = 0
            t2 = side_order(hm, kapm, usem)
            t3 = ring_credit(n, hm, kapm, usem, hp, kapp, usep)
            c2, R2, r2 = best_plan(bits, t3, t2, k, ring_cost)
            if R2 < 0 or c2 > cost + 1e-9:
                use[i] = 1
    dm = side_order(hm, kapm, usem)
    dp = side_order(hp, kapp, usep)
    D = ring_credit(n, hm, kapm, usem, hp, kapp, usep)
    cost, R, r = best_plan(bits, D, dm, k, ring_cost)
    E = certified_exponent_c(bits, D, R, dm, r)
    sa = [(q, kapm[i]) for i, q in enumerate(hm) if usem[i]]
    ta = [(q, kapp[i]) for i, q in enumerate(hp) if usep[i]]
    out.update(stage="rounds", sa=sa, ta=ta, dm=dm, dp=dp, D=D, R=R, r=r, E=E,
               kept_m=kept_m, kept_p=kept_p)
    return out


def plan_object(n, cp):
    """a4_indep.Plan for a c_plan() result with stage 'rounds'."""
    return A.Plan.from_kept(n, cp["c"], cp["kept_m"], cp["kept_p"], dict(cp["sa"]), dict(cp["ta"]), cp["R"], cp["r"])


def fmt_list(lst):
    return ".".join("%d^%d" % (q, k) for q, k in lst) or "-"
