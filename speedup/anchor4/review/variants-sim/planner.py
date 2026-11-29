#!/usr/bin/env python3
"""Python replica of the planner of a4.c (a4_decide up to the random rounds), with switches
for the variants that the review simulates.  Exact integers for the certified exponent,
floats only where a4.c uses them.

With the default switches the replica reproduces the -v output of the reviewer's binary on all
inputs and at three bounds (validate.py).
"""
import json, math, os, sys
sys.set_int_max_str_digits(0)

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- constants of a4.c
COST_RING = 2.65
COST_RING_JOINT = 3.0
COST_SCALAR = 1.0
COST_FIXED_SCALAR = 0.84
COST_FIXED_RING = 2.15
COST_TORUS_CHAIN = 2.15
A4_LINEAR_MAX = 48
A4_MAX_ROUNDS = 40
A4_MAX_RING = 12
DF_ROW = [(2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5),
          (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15)]
# ---- constants of the simulated variants (task statement)
COST_TORUS_ROUND = 1.9       # V3
COST_SECOND_BASE = 0.84      # V2
MAX_TORUS_ROUNDS = 12


# switches that reproduce a4.c as it was when results/*.txt and the reviewer's timings were made
SNAPSHOT = {"guard_eps": 1e-6}


class Costs:
    """What the planner believes the steps cost (Miller-Rabin rounds)."""
    __slots__ = ("ring", "ring_joint", "scalar", "fixed_scalar", "fixed_ring", "torus_chain", "sqft3",
                 "torus_round", "second_base")

    def __init__(self, sqft3, ring=COST_RING, ring_joint=COST_RING_JOINT, scalar=COST_SCALAR,
                 fixed_scalar=COST_FIXED_SCALAR, fixed_ring=COST_FIXED_RING, torus_chain=COST_TORUS_CHAIN,
                 torus_round=COST_TORUS_ROUND, second_base=COST_SECOND_BASE):
        self.sqft3 = sqft3
        self.ring, self.ring_joint, self.scalar = ring, ring_joint, scalar
        self.fixed_scalar, self.fixed_ring, self.torus_chain = fixed_scalar, fixed_ring, torus_chain
        self.torus_round, self.second_base = torus_round, second_base


class Cfg:
    """Switches of one simulated variant."""

    def __init__(self, name="V0", **kw):
        self.name = name
        self.bound_mult = 1.0        # V6: bound for trial division and anchors
        self.two_bonus = 0           # V1: ring credit 2^(kappa + two_bonus) for the 2-part
        self.bonus5 = 0              # V4: bits added to the Omega >= 5 term (8 = "30 instead of 32")
        self.second_base = False     # V2
        self.second_base_oracle = False   # V2 with the decision made knowing what the second base recovers
        self.torus_rounds = False    # V3
        self.oracle = False          # V5: chain chosen with knowledge of the kept anchors
        self.skip_t1 = False         # fix F1: never take t = 1 when c = -1 (u0 = -X has order 4)
        self.drop_torus_side = False  # fix F2: final plan may drop the whole torus side (ring round 2.65)
        self.cost_table = None       # fix F3: {(bits, class): dict of Costs fields}: measured costs
        # float pre-check of best_plan: approx_exponent >= k + guard_eps.  a4.c of 21:16 (current)
        # has -1e-6; the version that produced results/*.txt (20:30) had +1e-6 and so refused the
        # plans whose exponent is exactly k
        self.guard_eps = -1e-6
        for key, val in kw.items():
            if not hasattr(self, key):
                raise KeyError(key)
            setattr(self, key, val)

    def costs(self, rec, k):
        if self.cost_table is None:
            return Costs(sqft3_cost(rec["bits"], k))
        return Costs(**self.cost_table[(rec["bits"], klass(rec["c"]))])


def klass(c):
    return "m1" if c == -1 else "p2" if c == 2 else "odd"


def anchor_bound(bits):
    b = bits * bits / 48.0
    b = max(b, 2048.0)
    b = min(b, 1048576.0)
    return int(b)


def sqft3_rounds(k):
    return int(math.ceil((k + 4) / math.log2(331776.0) - 1e-12))


def sqft3_cost(bits, k):
    return 0.9 + sqft3_rounds(k) * (2.45 + 300.0 / bits)


def tested_level(q, v):
    cap = (1 << 16) if q == 2 else (1 << 20)
    Q, kk = q, 1
    while kk < v and Q * q <= cap:
        Q *= q
        kk += 1
    return kk, Q


def certified_exponent(bits, D, R, d, r, dT=1, rT=0, bonus5=0):
    best = None
    for Om, om, two, num, den in DF_ROW:
        x = D ** (R * (om - 1)) * d ** (r * (Om - 1)) * dT ** (rT * (Om - 1))
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * df + x.bit_length() - 1
        if best is None or e < best:
            best = e
    x = D ** (4 * R) * d ** (4 * r) * dT ** (4 * rT)
    e5 = x.bit_length() - 1 + bonus5
    return min(best, e5)


def approx_exponent(bits, lD, R, ld, r, ldT=0.0, rT=0, bonus5=0):
    best = -1.0
    for Om, om, two, num, den in DF_ROW:
        df = (num * (bits - 1)) // den - two
        if df < 0:
            df = 0
        e = R * float(df) + R * (om - 1) * lD + r * (Om - 1) * ld + rT * (Om - 1) * ldT
        if best < 0 or e < best:
            best = e
    e5 = 4.0 * R * lD + 4.0 * r * ld + 4.0 * rT * ldT + bonus5
    return e5 if e5 < best else best


def best_plan(bits, D, d, k, cost_ring, cfg, co, dT=1):
    """Least-cost (R, r[, rT]); same search order and tie rule as a4.c.  Returns (cost, R, r, rT)."""
    lD, ld = math.log2(D), math.log2(d)
    use_t = cfg.torus_rounds and dT > 1
    ldT = math.log2(dT) if use_t else 0.0
    best, out = 1e30, (-1, -1, 0)
    for R in range(1, A4_MAX_RING + 1):
        if cost_ring * R >= best:
            break
        for rT in range(0, (MAX_TORUS_ROUNDS if use_t else 0) + 1):
            if cost_ring * R + co.torus_round * rT >= best:
                break
            for r in range(0, A4_MAX_ROUNDS + 1):
                cost = cost_ring * R + co.scalar * r + co.torus_round * rT
                if cost >= best:
                    break
                if (approx_exponent(bits, lD, R, ld, r, ldT, rT, cfg.bonus5) >= k + cfg.guard_eps and
                        certified_exponent(bits, D, R, d, r, dT if use_t else 1, rT, cfg.bonus5) >= k):
                    best, out = cost, (R, r, rT)
                    break
                if ld < 0.5:
                    break
    return best, out[0], out[1], out[2]


def side_order(h, kap, use):
    d = 1
    for (q, _v), (kk, _Q), u in zip(h, kap, use):
        if u:
            d *= q ** kk
    return d


def ring_credit(n4, hm, kapm, usem, hp, kapp, usep, cfg):
    D = 1
    one_mod_four = (n4 == 1)
    torus_two = False
    if hp is not None:
        torus_two = any(u and q == 2 for (q, _v), u in zip(hp, usep))
    for (q, _v), (kk, _Q), u in zip(hm, kapm, usem):
        if not u or (q == 2 and not one_mod_four and torus_two):
            continue
        D *= q ** kk
    if hp is not None:
        for (q, _v), (kk, _Q), u in zip(hp, kapp, usep):
            if not u or (q == 2 and one_mod_four):
                continue
            D *= q ** kk
    return D << cfg.two_bonus


class Plan:
    """Outcome of the deterministic part for one input."""
    __slots__ = ("chain", "tf", "fallback", "fallback_stage", "R", "r", "rT", "dm", "dp", "D", "exponent",
                 "sa", "ta", "bits", "B", "second_base", "ring_joint", "hm", "hp", "kapm", "kapp", "usem", "usep",
                 "planner_cost", "kept_m", "kept_p", "first_kept_m")

    def sa_str(self):
        return ".".join(f"{q}^{k}" for q, k in self.sa) or "-"

    def ta_str(self):
        return ".".join(f"{q}^{k}" for q, k in self.ta) or "-"


def _kept(rec, key, hits, tsel=None):
    d = rec[key] if tsel is None else rec[key][tsel]
    return [1 if d[str(q)] else 0 for q, _v in hits]


def _final(bits, n4, k, hm, kapm, usem, hp, kapp, usep, have_u0, cfg, co):
    """Final plan with the retained anchors, the fall-back test and the dropping loop of a4.c.
    Returns dict(fallback, R, r, rT, dm, dp, D, cost, usem, usep, joint)."""
    usem, usep = list(usem), list(usep)
    dm = side_order(hm, kapm, usem)
    dp = side_order(hp, kapp, usep)
    D = ring_credit(n4, hm, kapm, usem, hp, kapp, usep, cfg)
    ring_cost = co.ring_joint if have_u0 else co.ring
    cost, R, r, rT = best_plan(bits, D, dm, k, ring_cost, cfg, co, dp)
    joint = have_u0
    if cfg.drop_torus_side and have_u0:
        # fix F2: the ring round without the torus side (scalar-only cost); no torus rounds then
        zero = [0] * len(hp)
        D0 = ring_credit(n4, hm, kapm, usem, hp, kapp, zero, cfg)
        c0, R0, r0, rT0 = best_plan(bits, D0, dm, k, co.ring, cfg, co, 1)
        if R0 >= 0 and (R < 0 or c0 < cost - 1e-9):
            usep, dp, D, cost, R, r, rT, ring_cost, joint = zero, 1, D0, c0, R0, r0, rT0, co.ring, False
    if R < 0 or cost > co.sqft3:
        return dict(fallback=True, R=8, r=0, rT=0, dm=dm, dp=dp, D=D, cost=cost, usem=usem, usep=usep, joint=joint)
    for side in (1, 0):
        h, use = (hp, usep) if side else (hm, usem)
        for i in range(len(h) - 1, -1, -1):
            if h[i][0] <= A4_LINEAR_MAX:
                break
            if not use[i]:
                continue
            use[i] = 0
            d2 = side_order(hm, kapm, usem)
            dp2 = side_order(hp, kapp, usep)
            D2 = ring_credit(n4, hm, kapm, usem, hp, kapp, usep, cfg)
            c2, R2, _r2, _rT2 = best_plan(bits, D2, d2, k, ring_cost, cfg, co, dp2)
            if R2 < 0 or c2 > cost + 1e-9:
                use[i] = 1
    dm = side_order(hm, kapm, usem)
    dp = side_order(hp, kapp, usep)
    D = ring_credit(n4, hm, kapm, usem, hp, kapp, usep, cfg)
    cost, R, r, rT = best_plan(bits, D, dm, k, ring_cost, cfg, co, dp)
    return dict(fallback=False, R=R, r=r, rT=rT, dm=dm, dp=dp, D=D, cost=cost, usem=usem, usep=usep, joint=joint)


def _second_base(hm, usem, keep2, est_fn, cfg, co):
    """V2.  usem: flags after the first chain; keep2: what the second base would keep.
    The second chain is run when the estimate with every dropped prime recovered, plus its cost,
    is below the estimate without it (second_base_oracle: with the primes it really recovers).
    Returns (new usem, used?)."""
    dropped = [i for i, ((q, _v), u) in enumerate(zip(hm, usem)) if not u and q != 2]
    if not dropped:
        return usem, False
    recovered = list(usem)
    for i in dropped:
        if keep2[i]:
            recovered[i] = 1
    now = est_fn(usem)
    hoped = est_fn(recovered) if cfg.second_base_oracle else est_fn([1] * len(hm))
    return (recovered, True) if co.second_base + hoped < now - 1e-9 else (usem, False)


def make_plan(rec, cfg, k=128):
    bits, n4 = rec["bits"], rec["n_mod_8"] % 4
    B = int(rec["B"] * cfg.bound_mult)
    hm = [(q, v) for q, v in rec["hm"] if q <= B]
    hp = [(q, v) for q, v in rec["hp"] if q <= B]
    assert len(hm) < 48 and len(hp) < 48
    kapm = [tested_level(q, v) for q, v in hm]
    kapp = [tested_level(q, v) for q, v in hp]
    co = cfg.costs(rec, k)
    c = rec["c"]
    ts = list(rec["ts"])
    tsel = 0
    if cfg.skip_t1 and c == -1 and ts[0] == 1:
        tsel = 1
    P = Plan()
    P.bits, P.B = bits, B
    P.second_base = False
    P.first_kept_m = None
    P.chain, P.tf, P.fallback, P.fallback_stage = 0, 0, False, ""
    P.hm, P.hp, P.kapm, P.kapp = hm, hp, kapm, kapp
    sq_exp = int(math.floor(sqft3_rounds(k) * math.log2(331776.0) - 4.0))

    def finish(res, chain, tf, kept_m, kept_p):
        P.chain, P.tf = chain, tf
        P.kept_m, P.kept_p = list(kept_m), list(kept_p)
        P.fallback = res["fallback"]
        if P.fallback:
            P.fallback_stage = "after-chain"
        P.R, P.r, P.rT = res["R"], res["r"], res["rT"]
        P.dm, P.dp, P.D = res["dm"], res["dp"], res["D"]
        P.usem, P.usep = res["usem"], res["usep"]
        P.ring_joint = res["joint"]
        P.planner_cost = res["cost"]
        if P.fallback:
            P.sa, P.ta = [], []
            P.exponent = sq_exp
        else:
            P.sa = [(q, kk) for (q, _v), (kk, _Q), u in zip(hm, kapm, res["usem"]) if u]
            P.ta = [(q, kk) for (q, _v), (kk, _Q), u in zip(hp, kapp, res["usep"]) if u]
            P.exponent = certified_exponent(bits, P.D, P.R, P.dm, P.r, P.dp if P.rT else 1, P.rT, cfg.bonus5)
        return P

    def immediate_fallback(dm, D, est):
        P.fallback, P.fallback_stage = True, "before-chain"
        P.R, P.r, P.rT = 8, 0, 0
        P.dm, P.dp, P.D = dm, 0, D
        P.sa, P.ta, P.usem, P.usep = [], [], [1] * len(hm), [0] * len(hp)
        P.kept_m, P.kept_p = [1] * len(hm), [0] * len(hp)
        P.ring_joint = False
        P.planner_cost = est
        P.exponent = sq_exp
        return P

    allm, allp, zero = [1] * len(hm), [1] * len(hp), [0] * len(hp)
    keep_a = _kept(rec, "keep_a", hm)
    keep_n = _kept(rec, "keep_norm", hm, tsel)
    keep_t = _kept(rec, "keep_torus", hp, tsel) if hp else []
    keep_a2 = _kept(rec, "keep_a2", hm)
    keep_n2 = _kept(rec, "keep_norm2", hm, tsel)
    tf = ts[tsel] if hp else 0
    dT_all = side_order(hp, kapp, allp)

    def est_after_scalar(usem_):
        """a4.c after a scalar chain: scalar-only plan, or torus chain + joint plan when that is
        estimated cheaper by 0.25 (every torus prime assumed retained).  Returns (estimate, torus?)."""
        d_ = side_order(hm, kapm, usem_)
        D_ = ring_credit(n4, hm, kapm, usem_, None, None, None, cfg)
        cs_ = best_plan(bits, D_, d_, k, co.ring, cfg, co)[0]
        if tf and hp:
            Dj_ = ring_credit(n4, hm, kapm, usem_, hp, kapp, allp, cfg)
            cj_ = co.torus_chain + best_plan(bits, Dj_, d_, k, co.ring_joint, cfg, co, dT_all)[0]
            if cj_ + 0.25 < cs_:
                return cj_, True
        return cs_, False

    if cfg.oracle:
        # ---- V5: every chain evaluated with the anchors it really keeps; cost = planner's estimate
        options = []

        def consider(chain, chain_cost, usem, usep, have_u0, second=False, first=None):
            res = _final(bits, n4, k, hm, kapm, usem, hp, kapp, usep, have_u0, cfg, co)
            total = chain_cost + (co.sqft3 if res["fallback"] else res["cost"])
            options.append((total, len(options), chain, res, second, list(usem), list(usep), first))

        def with_second(usem, keep2):
            return [1 if (u or (q != 2 and k2)) else 0 for (q, _v), u, k2 in zip(hm, usem, keep2)]

        consider(0, co.fixed_scalar, keep_a, zero, False)
        if hp:
            consider(1, co.fixed_ring, keep_n, keep_t, True)
            consider(2, co.fixed_scalar + co.torus_chain, keep_a, keep_t, True)
        if cfg.second_base:
            consider(0, co.fixed_scalar + co.second_base, with_second(keep_a, keep_a2), zero, False, True, keep_a)
            if hp:
                consider(1, co.fixed_ring + co.second_base, with_second(keep_n, keep_n2), keep_t, True, True, keep_n)
                consider(2, co.fixed_scalar + co.torus_chain + co.second_base, with_second(keep_a, keep_a2),
                         keep_t, True, True, keep_a)
        best = min(options)
        if best[0] > co.sqft3 + 1e-9:
            return immediate_fallback(1, 1, co.sqft3)      # nothing beats the published test
        _total, _i, chain, res, second, km, kp, first = best
        P.second_base, P.first_kept_m = second, first
        return finish(res, chain, tf, km, kp)

    # ---- which fixed chain first (every proposed prime assumed retained)
    dm = side_order(hm, kapm, allm)
    D = ring_credit(n4, hm, kapm, allm, None, None, None, cfg)
    cs = co.fixed_scalar + best_plan(bits, D, dm, k, co.ring, cfg, co)[0]
    cj = 1e30
    joint_first = False
    if hp:
        Dj = ring_credit(n4, hm, kapm, allm, hp, kapp, allp, cfg)
        cj = co.fixed_ring + best_plan(bits, Dj, dm, k, co.ring_joint, cfg, co, dT_all)[0]
        if cj + 0.2 < cs:
            joint_first = True
    if min(cs, cj) > co.sqft3 + 0.5:
        return immediate_fallback(dm, D, min(cs, cj))

    if joint_first:
        usem, usep = keep_n, keep_t
        if cfg.second_base:
            def est_joint(usem_):
                d_ = side_order(hm, kapm, usem_)
                D_ = ring_credit(n4, hm, kapm, usem_, hp, kapp, usep, cfg)
                return best_plan(bits, D_, d_, k, co.ring_joint, cfg, co, side_order(hp, kapp, usep))[0]
            first = usem
            usem, P.second_base = _second_base(hm, usem, keep_n2, est_joint, cfg, co)
            if P.second_base:
                P.first_kept_m = first
        res = _final(bits, n4, k, hm, kapm, usem, hp, kapp, usep, True, cfg, co)
        return finish(res, 1, tf, usem, usep)

    usem = keep_a
    if cfg.second_base:
        first = usem
        usem, P.second_base = _second_base(hm, usem, keep_a2, lambda u: est_after_scalar(u)[0], cfg, co)
        if P.second_base:
            P.first_kept_m = first
    have_u0 = est_after_scalar(usem)[1]
    chain = 2 if have_u0 else 0
    usep = keep_t if have_u0 else zero
    res = _final(bits, n4, k, hm, kapm, usem, hp, kapp, usep, have_u0, cfg, co)
    return finish(res, chain, tf, usem, usep)


def load_structure(bits):
    with open(os.path.join(HERE, f"structure_{bits}.json")) as f:
        recs = json.load(f)
    for rec in recs:
        rec["hm"] = [tuple(x) for x in rec["hm"]]
        rec["hp"] = [tuple(x) for x in rec["hp"]]
    return recs


def parse_plan_line(line):
    f = line.split()
    d = {"verdict": f[0]}
    for tok in f[1:]:
        if tok.startswith("error<=2^-"):
            d["exponent"] = int(tok[len("error<=2^-"):])
        elif "=" in tok:
            key, val = tok.split("=", 1)
            d[key] = val
    # "why=" may contain spaces: recover it from the raw line
    if "why=" in line:
        d["why"] = line.split("why=", 1)[1].strip()
    return d


def load_plans(path):
    return [parse_plan_line(l) for l in open(path) if l.strip()]
