#!/usr/bin/env python3
"""Cost models (in Miller-Rabin rounds) for a plan of A4.

Model P ("planner constants"): the COST_* constants of a4.c for chains and rounds, the cost of
SQFT3 from sqft3_cost(), plus the discrete logarithms as sqrt(2 q kappa uses) modular
multiplications per anchored prime q > 48 (three times that on the torus side, where a group
operation is a ring product), tables of q entries for q <= 48, and one Miller-Rabin round =
0.93 * bits multiplications.  No trial division, no set-up.

Model C ("calibrated"): operation counts derived from the source (opcount.py; they agree with
the counters of the instrumented binary) times unit costs fitted per input size to the phase
timings of the reviewer's instrumented binary a4_phase, plus measured trial division, set-up and
SQFT3 costs.  `python3 costmodel.py fit` writes costfit.json.
"""
import glob, json, math, os, statistics as st, sys
sys.set_int_max_str_digits(0)
import opcount as oc
import planner as pl
from planner import HERE

PH = ["trial", "setup", "choose", "chain1", "scomp", "chain2", "tcomp", "final", "tables", "ring", "scalar", "cleanup"]
FIT_PHASES = ["chain1", "scomp", "chain2", "tcomp", "tables", "ring", "scalar"]
TORUS_ROUND = 1.9          # V3: long power of a torus-only round (task statement)
SECOND_BASE = 0.84         # V2 (task statement); model C uses the measured scalar chain instead


def klass(c):
    return "m1" if c == -1 else "p2" if c == 2 else "odd"


def products(hits):
    F = 1
    for q, v in hits:
        F *= q ** v
    return F


def plan_ops(n, rec, P):
    """Analytic operation counts per phase of plan P.  Returns (dict phase -> Ops, info)."""
    hm, hp = P.hm, P.hp
    F, Fp = products(hm), products(hp)
    out = {k: oc.Ops() for k in FIT_PHASES}
    out["second"] = oc.Ops()        # V2: second fixed base (chain + components of the dropped primes)
    out["torus"] = oc.Ops()         # V3: membership part of the torus-only rounds
    info = {"dlp_scalar": 0.0, "dlp_torus": 0.0, "baby_scalar": 0, "baby_torus": 0, "small_scalar": 0, "small_torus": 0}
    if P.fallback and P.fallback_stage == "before-chain":
        return out, info
    out["chain1"] = oc.chain_ring(n, F, Fp) if P.chain == 1 else oc.chain_scalar(n, F)
    out["scomp"] = oc.anchors_scalar(hm, P.kept_m)
    if P.chain == 2:
        out["chain2"] = oc.chain_torus(n, Fp)
    if P.chain in (1, 2):
        out["tcomp"] = oc.anchors_torus(hp, P.kept_p)
    if P.second_base:
        # V2: one more scalar chain, for the primes the first chain dropped only
        dropped = [(qv, k2) for qv, k1, k2 in zip(hm, P.first_kept_m, P.kept_m) if not k1 and qv[0] != 2]
        Fd = products([qv for qv, _ in dropped])
        out["second"] = oc.chain_scalar(n, Fd) + oc.anchors_scalar([qv for qv, _ in dropped], [k2 for _, k2 in dropped])
    if P.fallback:
        return out, info
    sa = [(q, v, kk) for (q, v), (kk, _Q), u in zip(hm, P.kapm, P.usem) if u]
    ta = [(q, v, kk) for (q, v), (kk, _Q), u in zip(hp, P.kapp, P.usep) if u]
    tab, bs, bt = oc.tables(sa, ta, P.R, P.r, P.rT)
    out["tables"] = tab
    ro, sg, tg = oc.ring_round(n, sa, ta, P.dm, P.dp, P.R, P.r, P.rT)
    ro.ms += sg
    ro.mr += tg
    out["ring"] = ro.scaled(P.R)
    so, sg2 = oc.scalar_round(n, sa, P.dm, P.R, P.r)
    so.ms += sg2
    out["scalar"] = so.scaled(P.r)
    if P.rT:
        to, tg2 = oc.torus_round_extra(ta, P.R, P.rT)
        to.mr += tg2
        out["torus"] = to.scaled(P.rT)
    return out, info


# ------------------------------------------------------------------ model P

def dlp_mults(P):
    """Discrete-logarithm work of a plan in modular multiplications (task statement):
    sqrt(2 q kappa uses) per anchored prime above 48, a table of q elements below; a group
    operation on the torus side counts as three multiplications."""
    if P.fallback:
        return 0.0
    tot = 0.0
    for (q, kk), w, uses in [(x, 1, P.R + P.r) for x in P.sa] + [(x, 3, P.R + P.rT) for x in P.ta]:
        if q > oc.A4_LINEAR_MAX:
            tot += w * math.sqrt(2.0 * q * kk * uses)
        else:
            tot += w * (q - 1)
    return tot


def cost_P(P, bits, k=128, bound_mult=1.0, with_trial=True):
    """Model P.  Returns (total, breakdown dict).  The only measured term is trial division
    (needed to charge V6 for a larger bound); with_trial=False gives the pure constants."""
    b = {}
    if with_trial:
        b["trial"] = params()[bits]["trial"][format(bound_mult, "g")]
    chain = [pl.COST_FIXED_SCALAR, pl.COST_FIXED_RING, pl.COST_FIXED_SCALAR + pl.COST_TORUS_CHAIN][P.chain]
    if P.fallback:
        b["chain"] = chain if P.fallback_stage == "after-chain" else 0.0
        b["sqft3"] = pl.sqft3_cost(bits, k)
    else:
        b["chain"] = chain
        b["ring"] = P.R * (pl.COST_RING_JOINT if P.ta else pl.COST_RING)
        b["scalar"] = P.r * pl.COST_SCALAR
        b["torus"] = P.rT * TORUS_ROUND
        b["dlp"] = dlp_mults(P) / (0.93 * bits)
    if P.second_base:
        b["second"] = SECOND_BASE
    return sum(b.values()), b


# ------------------------------------------------------------------ model C: fit

def _solve(A, y):
    """least squares by normal equations (no numpy): returns coefficients"""
    m = len(A[0])
    N = [[0.0] * m for _ in range(m)]
    r = [0.0] * m
    for row, yy in zip(A, y):
        for i in range(m):
            if row[i] == 0.0:
                continue
            r[i] += row[i] * yy
            for j in range(m):
                N[i][j] += row[i] * row[j]
    for i in range(m):                      # unused regressors: pin to zero
        if N[i][i] == 0.0:
            N[i][i] = 1.0
    # Gauss-Jordan with partial pivoting
    M = [N[i] + [r[i]] for i in range(m)]
    for col in range(m):
        piv = max(range(col, m), key=lambda i: abs(M[i][col]))
        M[col], M[piv] = M[piv], M[col]
        d = M[col][col]
        M[col] = [x / d for x in M[col]]
        for i in range(m):
            if i != col and M[i][col] != 0.0:
                f = M[i][col]
                M[i] = [a - f * b for a, b in zip(M[i], M[col])]
    return [M[i][m] for i in range(m)]


def load_phase_runs(bits, suffix=""):
    runs = []
    for path in sorted(glob.glob(os.path.join(HERE, f"phase_{bits}{suffix}_run*.txt"))):
        rows = []
        for line in open(path):
            if not line.strip():
                continue
            tail = line.split("why=", 1)[1]
            d = pl.parse_plan_line(line)
            rows.append(dict(time=float(d["time_ns"]), mr1=float(tail.split("mr1_ns=")[1].split()[0]),
                             ph=[float(x) for x in tail.split("ph=")[1].split()[0].split(",")],
                             dlp=int(d["dlp"]), fallback=int(d["fallback"])))
        runs.append(rows)
    return runs


def reduce_runs(runs):
    """One record per input, in Miller-Rabin units.  The machine was shared while these runs were
    made (pass-to-pass spread of a single timing 10 to 25 percent, always upwards), so every
    quantity is the minimum over the passes."""
    out = []
    for i in range(len(runs[0])):
        mr1 = min(r[i]["mr1"] for r in runs)
        ph = {name: min(r[i]["ph"][j] for r in runs) / mr1 for j, name in enumerate(PH)}
        rest = min(r[i]["time"] - sum(r[i]["ph"]) for r in runs) / mr1
        total = min(r[i]["time"] for r in runs) / mr1
        out.append(dict(mr1=mr1, ph=ph, rest=rest, total=total))
    return out


REG = ["sq", "ms", "mr_m1", "mr_p2", "mr_odd", "jac", "inv", "rf_m1", "rf_p2", "rf_odd", "sm_2", "sm_x"]
FIXED = ("jac", "inv", "sm_2", "sm_x")   # from the micro-benchmark (a4_micro): not identifiable from the phases
MICRO_NAME = {"jac": "jac", "inv": "inv", "sm_2": "mdbl", "sm_x": "msmall",
              "rf_m1": "rfix_m1", "rf_p2": "rfix_p2", "rf_odd": "rfix_odd"}


def load_micro(bits):
    """mean unit costs of the primitives in Miller-Rabin rounds (same process as the MR timing)"""
    names = "mul sqr rsqr rmul rfix msmall mdbl jac inv".split()
    acc = {}
    for l in open(os.path.join(HERE, f"micro_{bits}.txt")):
        if l.startswith("#") or not l.strip():
            continue
        f = l.split()
        mr1 = float(f[4])
        kc = klass(int(f[2]))
        for k, x in zip(names, f[5:]):
            acc.setdefault(k, []).append(float(x) / mr1)
            acc.setdefault(k + "_" + kc, []).append(float(x) / mr1)
    return {k: st.mean(v) for k, v in acc.items()}


def regress_row(ops, rec, tf=1, base2=None):
    """regressors of one phase.  tf: fixed ring element t + X in use (for c = -1 and t > 1 the
    product with t + X has two more products by a word than for t = 1).  base2: the phase is the
    second fixed base of V2 (2 unless the first base is 2)."""
    kc = klass(rec["c"])
    row = dict.fromkeys(REG, 0.0)
    row["sq"], row["ms"] = ops.sq, ops.ms
    row["mr_" + kc] = ops.mr
    row["jac"], row["inv"] = ops.jac, ops.inv
    row["rf_" + kc] = ops.rf
    small_is_two = (rec["a"] == 2) if base2 is None else (base2 == 2)
    row["sm_2" if small_is_two else "sm_x"] += ops.sm
    if kc == "m1" and tf > 1:
        row["sm_x"] += 2 * ops.rf
    return [row[k] for k in REG]


def load_inputs(bits):
    return [int(l) for l in open(os.path.join(HERE, "..", "..", "data", f"random_{bits}.txt")) if l.strip()]


def fit_bits(bits, fixed=FIXED, weighted=True):
    nums = load_inputs(bits)
    recs = pl.load_structure(bits)
    red = reduce_runs(load_phase_runs(bits))
    cfg = pl.Cfg(**pl.SNAPSHOT)          # the timings come from the 20:30 version
    A, y, wts = [], [], []
    fb = {}
    for n, rec, m in zip(nums, recs, red):
        P = pl.make_plan(rec, cfg)
        ops, _ = plan_ops(n, rec, P)
        for name in FIT_PHASES:
            if name == "chain2" and P.chain != 2:
                continue            # holds only the two plan estimates
            if name == "tcomp" and P.chain == 0:
                continue
            if P.fallback and name in ("tables", "ring", "scalar"):
                continue
            A.append(regress_row(ops[name], rec, P.tf))
            y.append(m["ph"][name])
            wts.append(1.0 / math.sqrt(max(m["ph"][name], 0.05)) if weighted else 1.0)
        if P.fallback:
            fb.setdefault(klass(rec["c"]), []).append(m["rest"])
    micro = load_micro(bits)
    free = [k for k in REG if k not in fixed]
    idx = [REG.index(k) for k in free]
    y2 = [yy - sum(micro[MICRO_NAME[k]] * row[REG.index(k)] for k in fixed) for row, yy in zip(A, y)]
    # weighted least squares: variance of a phase timing taken proportional to its size, so that
    # the small phases (tables, components) fix the cost of a plain multiplication
    sol = _solve([[row[i] * w for i in idx] for row, w in zip(A, wts)], [v * w for v, w in zip(y2, wts)])
    coef = dict(zip(free, sol))
    for k in fixed:
        coef[k] = micro[MICRO_NAME[k]]
    par = {"coef": coef, "micro": micro}
    par["setup"] = st.mean(m["ph"]["setup"] + m["ph"]["choose"] + m["ph"]["final"] + m["ph"]["cleanup"] for m in red[1:])
    par["trial"] = {}
    for suffix, mult in (("", "1"), ("_Bx4", "4"), ("_Bq4", "0.25")):
        r2 = reduce_runs(load_phase_runs(bits, suffix))
        par["trial"][mult] = st.mean(m["ph"]["trial"] for m in r2[1:])     # first input pays the sieve
    # SQFT3 inside A4 (measured only for c = -1) and the published bench column for the other classes
    res = load_results(bits)
    sq_by = {}
    for rec, r in zip(recs, res):
        sq_by.setdefault(klass(rec["c"]), []).append(r["sq"] / r["mr1"])
    bench = {k: st.mean(v) for k, v in sq_by.items()}
    inside = st.mean(fb["m1"]) if "m1" in fb else bench["m1"]
    ratio = inside / bench["m1"]
    par["sqft3"] = {k: bench[k] * ratio for k in bench}
    par["sqft3_bench"] = bench
    par["sqft3_inside_m1"] = inside
    par["n_obs"] = len(y)
    return par


def load_results(bits, kk=128):
    rows = []
    for l in open(os.path.join(HERE, "..", "..", "results", f"random_{bits}_k{kk}.txt")):
        if l.startswith("#") or not l.strip():
            continue
        f = l.split()
        rows.append(dict(bits=int(f[0]), a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]),
                         sq=float(f[5]), exp=int(f[8]), ring=int(f[9]), scalar=int(f[10]), ns=int(f[11]),
                         nt=int(f[12]), dm=f[13], dp=f[14], verdict=f[15]))
    return rows


def second_base_of(rec, P):
    """V2: the second fixed base (structure.py): 2, or 3 when the first base is 2 / a multiple of 2"""
    if P.chain == 1:
        tsel = rec["ts"].index(P.tf)
        return rec["norm_base2"][tsel]
    return rec["a2"]


_PAR = None


def params():
    global _PAR
    if _PAR is None:
        with open(os.path.join(HERE, "costfit.json")) as f:
            _PAR = {int(k): v for k, v in json.load(f).items()}
    return _PAR


def ops_cost(ops, rec, coef, tf=1, base2=None):
    return sum(c * x for c, x in zip([coef[k] for k in REG], regress_row(ops, rec, tf, base2)))


def cost_C(n, rec, P, bound_mult=1.0):
    """Model C.  Returns (total, breakdown dict)."""
    par = params()[rec["bits"]]
    coef = par["coef"]
    ops, _ = plan_ops(n, rec, P)
    b = {"trial": par["trial"][format(bound_mult, "g")], "setup": par["setup"]}
    for name in FIT_PHASES:
        b[name] = ops_cost(ops[name], rec, coef, P.tf)
    if P.second_base:
        b["second"] = ops_cost(ops["second"], rec, coef, P.tf, second_base_of(rec, P))
    if P.rT:
        b["torus"] = P.rT * TORUS_ROUND + ops_cost(ops["torus"], rec, coef, P.tf)
    if P.fallback:
        b["sqft3"] = par["sqft3"][klass(rec["c"])]
    return sum(b.values()), b


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "fit":
        out = {}
        for bits in (512, 1024, 2048, 4096):
            out[bits] = fit_bits(bits)
            c = out[bits]["coef"]
            print(f"== {bits}: {out[bits]['n_obs']} phase observations")
            print("   unit costs in MR rounds x bits: " + "  ".join(f"{k}={c[k] * bits:.3f}" for k in REG))
            mi = out[bits]["micro"]
            print("   micro-benchmark, same unit:     " + "  ".join(f"{k}={mi[k] * bits:.3f}" for k in mi if "_" not in k))
            print(f"   setup {out[bits]['setup']:.3f}  trial {out[bits]['trial']}  sqft3 {out[bits]['sqft3']}")
        with open(os.path.join(HERE, "costfit.json"), "w") as f:
            json.dump(out, f, indent=1)
