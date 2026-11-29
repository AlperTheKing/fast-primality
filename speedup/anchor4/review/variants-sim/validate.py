#!/usr/bin/env python3
"""Compare the Python replica of the planner with the -v output of the reviewer's binary.

Usage: validate.py [suffix [bound_mult]]
   suffix      plans_<bits><suffix>.txt is read (default "", i.e. the default bound)
   bound_mult  multiplier of the default bound used for that run (default 1)
"""
import sys
from planner import Cfg, make_plan, load_structure, load_plans, HERE
import os

suffix = sys.argv[1] if len(sys.argv) > 1 else ""
mult = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
extra = {}
for a in sys.argv[3:]:
    key, val = a.split("=")
    extra[key] = float(val) if key == "guard_eps" else int(val)
CHAIN = {0: "scalar", 1: "ring", 2: "scalar+torus"}
total = bad = 0
for bits in (512, 1024, 2048, 4096):
    path = os.path.join(HERE, f"plans_{bits}{suffix}.txt")
    if not os.path.exists(path):
        continue
    recs = load_structure(bits)
    lines = load_plans(path)
    assert len(recs) == len(lines)
    cfg = Cfg("V0", bound_mult=mult, **extra)
    nb = 0
    for rec, ln in zip(recs, lines):
        P = make_plan(rec, cfg)
        mism = []
        if int(ln["bits"]) != rec["bits"]:
            mism.append("bits")
        if int(ln["a"]) != rec["a"] or int(ln["c"]) != rec["c"]:
            mism.append(f"a/c {ln['a']}/{ln['c']} vs {rec['a']}/{rec['c']}")
        if ln["chain"] != CHAIN[P.chain]:
            mism.append(f"chain {ln['chain']} vs {CHAIN[P.chain]}")
        if int(ln["t"]) != P.tf:
            mism.append(f"t {ln['t']} vs {P.tf}")
        if int(ln["fallback"]) != int(P.fallback):
            mism.append(f"fallback {ln['fallback']} vs {int(P.fallback)}")
        if int(ln["ring"]) != P.R or int(ln["scalar"]) != P.r:
            mism.append(f"rounds {ln['ring']},{ln['scalar']} vs {P.R},{P.r}")
        if ln["sa"] != P.sa_str() or ln["ta"] != P.ta_str():
            mism.append(f"anchors {ln['sa']} | {ln['ta']} vs {P.sa_str()} | {P.ta_str()}")
        if P.fallback and P.fallback_stage == "before-chain":
            pass        # the printed orders of this case changed between the two versions of a4.c
        elif int(ln["dm"]) != P.dm or int(ln["dp"]) != P.dp or int(ln["D"]) != P.D:
            mism.append(f"orders {ln['dm']},{ln['dp']},{ln['D']} vs {P.dm},{P.dp},{P.D}")
        if int(ln["exponent"]) != P.exponent:
            mism.append(f"exponent {ln['exponent']} vs {P.exponent}")
        total += 1
        if mism:
            nb += 1
            bad += 1
            print(f"  {bits} #{rec['idx']}: " + "; ".join(mism))
    print(f"{bits}{suffix}: {len(recs)} inputs, {nb} mismatches")
print(f"TOTAL {total} inputs, {bad} mismatches")
