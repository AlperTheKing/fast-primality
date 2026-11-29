#!/usr/bin/env python3
"""Simulate the variants on the four timing files and print the tables (model C and model P).

Usage: simulate.py [--json out.json]
"""
import json, math, os, statistics as st, sys
import costmodel as cm
import planner as pl
import opcount as oc

BITS = (512, 1024, 2048, 4096)


def build_cost_table():
    """F3: what the steps cost by input size and class of the discriminant (model C averaged
    over the inputs of the class; rounds: over the baseline plans)."""
    table = {}
    par = cm.params()
    for bits in BITS:
        nums = cm.load_inputs(bits)
        recs = pl.load_structure(bits)
        coef = par[bits]["coef"]
        acc = {}
        cfg0 = pl.Cfg()
        for n, rec in zip(nums, recs):
            kc = cm.klass(rec["c"])
            a = acc.setdefault(kc, {k: [] for k in ("fixed_scalar", "fixed_ring", "torus_chain", "ring", "ring_joint", "scalar")})
            allr = acc.setdefault("all", {k: [] for k in ("fixed_scalar", "fixed_ring", "torus_chain", "ring", "ring_joint", "scalar")})
            P = pl.make_plan(rec, cfg0)
            hm, hp = P.hm, P.hp
            F, Fp = cm.products(hm), cm.products(hp)
            keep_a = pl._kept(rec, "keep_a", hm)
            sc = cm.ops_cost(oc.anchors_scalar(hm, keep_a), rec, coef)
            x = cm.ops_cost(oc.chain_scalar(n, F), rec, coef) + sc
            a["fixed_scalar"].append(x); allr["fixed_scalar"].append(x)
            if hp:
                tf = rec["ts"][0]
                keep_t = pl._kept(rec, "keep_torus", hp, 0)
                tc = cm.ops_cost(oc.anchors_torus(hp, keep_t), rec, coef, tf)
                x = cm.ops_cost(oc.chain_ring(n, F, Fp), rec, coef, tf) + sc + tc
                a["fixed_ring"].append(x); allr["fixed_ring"].append(x)
                x = cm.ops_cost(oc.chain_torus(n, Fp), rec, coef, tf) + tc
                a["torus_chain"].append(x); allr["torus_chain"].append(x)
            if not P.fallback:
                _tot, b = cm.cost_C(n, rec, P)
                key = "ring_joint" if P.ta else "ring"
                a[key].append(b["ring"] / P.R); allr[key].append(b["ring"] / P.R)
                if P.r:
                    a["scalar"].append(b["scalar"] / P.r); allr["scalar"].append(b["scalar"] / P.r)
        allm = {k: st.mean(v) for k, v in acc["all"].items()}
        for kc in ("m1", "p2", "odd"):
            d = {}
            for key in ("fixed_scalar", "fixed_ring", "torus_chain", "ring", "ring_joint"):
                v = acc.get(kc, {}).get(key, [])
                d[key] = st.mean(v) if len(v) >= 2 else allm[key]
            d["scalar"] = allm["scalar"]
            d["sqft3"] = par[bits]["sqft3"].get(kc, st.mean(par[bits]["sqft3"].values()))
            d["torus_round"] = pl.COST_TORUS_ROUND
            d["second_base"] = d["fixed_scalar"]
            table[(bits, kc)] = d
    return table


def variants(table):
    V = []
    add = lambda name, text, **kw: V.append((name, text, kw))
    add("V0", "baseline (a4.c as it is)")
    add("V1", "2-part of the ring round credited 2^(kappa+1)", two_bonus=1)
    add("V2", "second fixed base when it is estimated to pay", second_base=True)
    add("V3", "torus-only rounds (1.9)", torus_rounds=True)
    add("V4", "30 anchored bits instead of 32", bonus5=8)
    add("V5", "planner knows which anchors are kept", oracle=True)
    add("V6a", "bound x 4", bound_mult=4.0)
    add("V6b", "bound x 1/4", bound_mult=0.25)
    add("V7", "V1 + V2 + V3 + V4", two_bonus=1, second_base=True, torus_rounds=True, bonus5=8)
    add("F1", "fix: no t = 1 when c = -1", skip_t1=True)
    add("F2", "fix: final plan may drop the torus side", drop_torus_side=True)
    add("F3", "fix: planner uses measured costs", cost_table=table)
    add("F1+F2", "both fixes", skip_t1=True, drop_torus_side=True)
    add("F1+F2+F3", "three fixes", skip_t1=True, drop_torus_side=True, cost_table=table)
    add("F1+V5", "fix F1, then the oracle planner", skip_t1=True, oracle=True)
    add("F1+F2+V7", "fixes F1, F2 and V1..V4", skip_t1=True, drop_torus_side=True, two_bonus=1, second_base=True,
        torus_rounds=True, bonus5=8)
    add("V2o", "V2, decision knowing what is recovered", second_base=True, second_base_oracle=True)
    return V


def run():
    table = build_cost_table()
    V = variants(table)
    out = {}
    data = {b: (cm.load_inputs(b), pl.load_structure(b)) for b in BITS}
    for name, text, kw in V:
        cfg = pl.Cfg(name, **kw)
        out[name] = {"text": text}
        for bits in BITS:
            nums, recs = data[bits]
            cC, cP, plans = [], [], []
            for n, rec in zip(nums, recs):
                P = pl.make_plan(rec, cfg)
                cC.append(cm.cost_C(n, rec, P, cfg.bound_mult)[0])
                cP.append(cm.cost_P(P, bits, 128, cfg.bound_mult)[0])
                plans.append((P.chain, int(P.fallback), P.R, P.r, P.rT, int(P.second_base), P.sa_str(), P.ta_str(),
                              P.fallback_stage))
            out[name][bits] = {"C": cC, "P": cP, "plans": plans}
    return V, out, table


def table_md(V, out, model, names=None):
    base = out["V0"]
    lines = []
    head = "| variant | " + " | ".join(f"{b}: mean | median | gain" for b in BITS) + " |"
    lines.append(head)
    lines.append("|---|" + "---:|---:|---:|" * len(BITS))
    for name, text, _kw in V:
        if names and name not in names:
            continue
        cells = []
        for b in BITS:
            c = out[name][b][model]
            m, md = st.mean(c), st.median(c)
            g = 1 - m / st.mean(base[b][model])
            cells.append(f"{m:.2f} | {md:.2f} | {g:+.1%}" if name != "V0" else f"{m:.2f} | {md:.2f} | -")
        lines.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def changes(V, out):
    """per variant and file: fall-backs, chains, how many plans differ from the baseline"""
    lines = []
    for name, text, _kw in V:
        row = []
        for b in BITS:
            pls = out[name][b]["plans"]
            base = out["V0"][b]["plans"]
            fb = sum(p[1] for p in pls)
            ch = [sum(1 for p in pls if p[0] == i and not (p[1] and p[8] == "before-chain")) for i in (0, 1, 2)]
            diff = sum(1 for p, q in zip(pls, base) if p != q)
            tor = sum(p[4] for p in pls)
            sec = sum(p[5] for p in pls)
            row.append(f"fb {fb}, chains {ch[0]}/{ch[1]}/{ch[2]}, changed {diff}" + (f", torus rounds {tor}" if tor else "")
                       + (f", 2nd base {sec}" if sec else ""))
        lines.append(f"{name:9s} " + " | ".join(row))
    return "\n".join(lines)


if __name__ == "__main__":
    V, out, table = run()
    print("== model C (calibrated): mean, median (Miller-Rabin rounds), gain of the mean over V0")
    print(table_md(V, out, "C"))
    print()
    print("== model P (planner constants + DLP + measured trial division)")
    print(table_md(V, out, "P"))
    print()
    print("== plans: fall-backs, chains scalar/ring/scalar+torus, inputs whose plan differs from V0")
    print(changes(V, out))
    print()
    print("== F3 cost table (what the steps cost, Miller-Rabin rounds)")
    for (bits, kc), d in sorted(table.items()):
        print(f"  {bits} {kc:3s} " + "  ".join(f"{k}={v:.2f}" for k, v in d.items()))
    if "--json" in sys.argv:
        path = sys.argv[sys.argv.index("--json") + 1]
        with open(path, "w") as f:
            json.dump({name: {str(b): {"C": out[name][b]["C"], "P": out[name][b]["P"], "plans": out[name][b]["plans"]}
                              for b in BITS} | {"text": out[name]["text"]} for name in out}, f)
