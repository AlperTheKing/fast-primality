#!/usr/bin/env python3
"""Baseline plans: model P and model C against (a) the official results/random_*_k128.txt and
(b) the totals of the reviewer's instrumented binary (also at the two other bounds, which the
fit of model C never saw)."""
import math, statistics as st, sys
import costmodel as cm, planner as pl

def stats(pred, meas):
    d = [p - m for p, m in zip(pred, meas)]
    return (st.mean(pred), st.mean(meas), st.mean(pred) / st.mean(meas) - 1, math.sqrt(st.mean(x * x for x in d)),
            max(abs(x) for x in d), st.median(pred), st.median(meas))

for bits in (512, 1024, 2048, 4096):
    nums = cm.load_inputs(bits); recs = pl.load_structure(bits); res = cm.load_results(bits)
    off = [r["units"] for r in res]
    for suffix, mult in (("", 1.0), ("_Bx4", 4.0), ("_Bq4", 0.25)):
        red = cm.reduce_runs(cm.load_phase_runs(bits, suffix))
        cfg = pl.Cfg(bound_mult=mult, **pl.SNAPSHOT)
        cP, cC = [], []
        for n, rec in zip(nums, recs):
            P = pl.make_plan(rec, cfg)
            cP.append(cm.cost_P(P, bits, 128, mult, with_trial=False)[0])
            cC.append(cm.cost_C(n, rec, P, mult)[0])
        mine = [m["total"] for m in red]
        label = f"{bits}{suffix or ' default'}"
        if not suffix:
            a = stats(cP, off); b = stats(cC, off)
            print(f"{label}: official mean {a[1]:.3f} median {a[6]:.3f}")
            print(f"    model P vs official : mean {a[0]:.3f} ({a[2]:+.1%}) median {a[5]:.3f}  per-input rms {a[3]:.3f} max {a[4]:.2f}")
            print(f"    model C vs official : mean {b[0]:.3f} ({b[2]:+.1%}) median {b[5]:.3f}  per-input rms {b[3]:.3f} max {b[4]:.2f}")
        a = stats(cP, mine); b = stats(cC, mine)
        print(f"  {label}: a4_phase mean {a[1]:.3f} median {a[6]:.3f} | model P {a[0]:.3f} ({a[2]:+.1%}) rms {a[3]:.3f} | model C {b[0]:.3f} ({b[2]:+.1%}) median {b[5]:.3f} rms {b[3]:.3f} max {b[4]:.2f}")
