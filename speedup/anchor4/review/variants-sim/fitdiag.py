#!/usr/bin/env python3
"""Residuals of the calibrated unit costs per phase (measured phase medians of a4_phase vs model)."""
import statistics as st, sys, math
import costmodel as cm, planner as pl

def diag(bits, coef, suffix="", mult=1.0, verbose=True):
    nums = cm.load_inputs(bits); recs = pl.load_structure(bits)
    red = cm.reduce_runs(cm.load_phase_runs(bits, suffix))
    cfg = pl.Cfg(bound_mult=mult, **pl.SNAPSHOT)
    acc = {k: [] for k in cm.FIT_PHASES}
    for n, rec, m in zip(nums, recs, red):
        P = pl.make_plan(rec, cfg)
        ops, _ = cm.plan_ops(n, rec, P)
        for name in cm.FIT_PHASES:
            if name == "chain2" and P.chain != 2: continue
            if name == "tcomp" and P.chain == 0: continue
            if P.fallback and name in ("tables", "ring", "scalar"): continue
            key = name
            if name == "chain1": key = "chain1:" + ("ring" if P.chain == 1 else "scalar")
            if name == "ring": key = "ring:" + ("joint" if P.ta else "scalar-only")
            acc.setdefault(key, []).append((m["ph"][name], cm.ops_cost(ops[name], rec, coef, P.tf)))
    out = {}
    for key, v in acc.items():
        if not v: continue
        mm = st.mean(x[0] for x in v); mo = st.mean(x[1] for x in v)
        rms = math.sqrt(st.mean((x[0] - x[1]) ** 2 for x in v))
        out[key] = (len(v), mm, mo, rms)
        if verbose:
            print(f"   {key:18s} n={len(v):3d} measured {mm:7.4f} model {mo:7.4f} bias {(mo/mm-1 if mm else 0):+6.1%} rms {rms:.4f}")
    return out

if __name__ == "__main__":
    par = cm.params()
    for bits in (512, 1024, 2048, 4096):
        for suffix, mult in (("", 1.0), ("_Bx4", 4.0), ("_Bq4", 0.25)):
            print(f"== {bits}{suffix}")
            diag(bits, par[bits]["coef"], suffix, mult)
