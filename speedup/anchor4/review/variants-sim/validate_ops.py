#!/usr/bin/env python3
"""Compare the analytic operation counts (opcount.py) with the per-phase counters of a4_phase."""
import glob, os, sys, statistics as st
sys.set_int_max_str_digits(0)
from planner import Cfg, make_plan, load_structure, HERE, parse_plan_line, SNAPSHOT
import opcount as oc

PH = ["trial", "setup", "choose", "chain1", "scomp", "chain2", "tcomp", "final", "tables", "ring", "scalar", "cleanup"]


def load_counts(bits, suffix):
    runs = []
    for path in sorted(glob.glob(os.path.join(HERE, f"phase_{bits}{suffix}_run*.txt"))):
        rows = []
        for line in open(path):
            tail = line.split("why=", 1)[1]
            phm = [int(x) for x in tail.split("phm=")[1].split()[0].split(",")]
            phs = [int(x) for x in tail.split("phs=")[1].split()[0].split(",")]
            d = parse_plan_line(line)
            rows.append((phm, phs, int(d["dlp"])))
        runs.append(rows)
    return runs


def plan_ops(n, rec, P):
    """analytic counts per phase for plan P of input n: dict phase -> Ops; plus expected dlp counter"""
    hm, hp = P.hm, P.hp
    F = 1
    for q, v in hm:
        F *= q ** v
    Fp = 1
    for q, v in hp:
        Fp *= q ** v
    out = {k: oc.Ops() for k in PH}
    dlp = 0.0
    if P.fallback and P.fallback_stage == "before-chain":
        return out, dlp
    out["chain1"] = oc.chain_ring(n, F, Fp) if P.chain == 1 else oc.chain_scalar(n, F)
    kept_m = P.kept_m
    out["scomp"] = oc.anchors_scalar(hm, kept_m)
    if P.chain == 2:
        out["chain2"] = oc.chain_torus(n, Fp)
    if P.chain in (1, 2):
        out["tcomp"] = oc.anchors_torus(hp, P.kept_p)
    if P.fallback:
        return out, dlp
    sa = [(q, v, kk) for (q, v), (kk, _Q), u in zip(hm, P.kapm, P.usem) if u]
    ta = [(q, v, kk) for (q, v), (kk, _Q), u in zip(hp, P.kapp, P.usep) if u]
    out["tables"], _bs, _bt = oc.tables(sa, ta, P.R, P.r)
    ro, sg, tg = oc.ring_round(n, sa, ta, P.dm, P.dp, P.R, P.r)
    ro.ms += sg
    ro.mr += tg
    out["ring"] = ro.scaled(P.R)
    so, sg2 = oc.scalar_round(n, sa, P.dm, P.R, P.r)
    so.ms += sg2
    out["scalar"] = so.scaled(P.r)
    dlp = P.R * (sg + tg) + P.r * sg2
    return out, dlp


def main():
    suffix = sys.argv[1] if len(sys.argv) > 1 else ""
    mult = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    for bits in (512, 1024, 2048, 4096):
        nums = [int(l) for l in open(os.path.join(HERE, "..", "..", "data", f"random_{bits}.txt")) if l.strip()]
        recs = load_structure(bits)
        runs = load_counts(bits, suffix)
        cfg = Cfg(bound_mult=mult, **SNAPSHOT)
        tot = {k: [0.0, 0.0, 0.0, 0.0] for k in PH}   # model mul, measured mul, model sqr, measured sqr
        worst = {k: 0.0 for k in PH}
        dl = [0.0, 0.0]
        exact_bad = 0
        for i, (n, rec) in enumerate(zip(nums, recs)):
            P = make_plan(rec, cfg)
            ops, dlp = plan_ops(n, rec, P)
            for j, k in enumerate(PH):
                mm = st.mean(r[i][0][j] for r in runs)
                ms = st.mean(r[i][1][j] for r in runs)
                tot[k][0] += ops[k].mul
                tot[k][1] += mm
                tot[k][2] += ops[k].sq
                tot[k][3] += ms
                if k in ("chain1", "scomp", "chain2", "tcomp", "tables"):
                    # deterministic phases must agree exactly
                    if abs(ops[k].mul - mm) > 1e-9 or abs(ops[k].sq - ms) > 1e-9:
                        exact_bad += 1
                        if exact_bad <= 5:
                            print(f"   {bits} #{i} {k}: model mul {ops[k].mul} sqr {ops[k].sq}  measured {mm} {ms}  chain={P.chain}")
                else:
                    d = abs(ops[k].mul + ops[k].sq - mm - ms)
                    worst[k] = max(worst[k], d / max(mm + ms, 1))
            dl[0] += dlp
            dl[1] += st.mean(r[i][2] for r in runs)
        print(f"== {bits}{suffix}: deterministic phases with a count mismatch: {exact_bad}")
        for k in PH:
            a = tot[k]
            if a[1] + a[3] == 0 and a[0] + a[2] == 0:
                continue
            print(f"   {k:8s} mul model {a[0]:10.0f} measured {a[1]:10.0f} ({(a[0]/a[1]-1 if a[1] else 0):+.2%})   "
                  f"sqr model {a[2]:10.0f} measured {a[3]:10.0f} ({(a[2]/a[3]-1 if a[3] else 0):+.2%})   worst input {worst[k]:.1%}")
        print(f"   dlp counter (giant-step multiplications): model {dl[0]:.0f} measured {dl[1]:.0f} ({dl[0]/dl[1]-1:+.2%})")


if __name__ == "__main__":
    main()
