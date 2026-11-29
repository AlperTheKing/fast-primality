#!/usr/bin/env python3
"""Show the inputs whose plan changes under a variant: inspect_var.py VARIANT [bits ...]"""
import sys, statistics as st
import costmodel as cm, planner as pl, simulate as sim
CH = {0: "scalar", 1: "ring", 2: "scalar+torus"}
def show(P):
    if P.fallback: return f"{CH[P.chain] if P.fallback_stage=='after-chain' else 'none'} -> SQFT3"
    return f"{CH[P.chain]}{'+2nd' if P.second_base else ''} R={P.R} r={P.r}" + (f" rT={P.rT}" if P.rT else "") + f" sa={P.sa_str()} ta={P.ta_str()}"
table = sim.build_cost_table()
V = {name: kw for name, _t, kw in sim.variants(table)}
name = sys.argv[1]
bitsl = [int(x) for x in sys.argv[2:]] or sim.BITS
for bits in bitsl:
    nums = cm.load_inputs(bits); recs = pl.load_structure(bits)
    c0 = pl.Cfg(); c1 = pl.Cfg(name, **V[name])
    print(f"== {bits} {name}")
    tot = 0
    for n, rec in zip(nums, recs):
        P0 = pl.make_plan(rec, c0); P1 = pl.make_plan(rec, c1)
        a = cm.cost_C(n, rec, P0, c0.bound_mult)[0]; b = cm.cost_C(n, rec, P1, c1.bound_mult)[0]
        tot += a - b
        if abs(a - b) > 0.02:
            print(f"  #{rec['idx']:2d} n%8={rec['n_mod_8']} c={rec['c']:2d} t={rec['ts'][0]}: {a:6.2f} -> {b:6.2f} ({b-a:+.2f})  [{show(P0)}]  =>  [{show(P1)}]")
    print(f"  total saving {tot:.2f} MR rounds over {len(nums)} inputs")
