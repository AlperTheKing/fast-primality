#!/usr/bin/env python3
"""Variants that exist as binaries (own builds of a4_phase with -D switches or -B): measured mean
cost (minimum over the same number of passes as the baseline) against the simulation (model C).

Usage: measured_vs_model.py SUFFIX key=value ...     e.g.  _F1 skip_t1=1   or   _Bx4 bound_mult=4
"""
import glob, os, statistics as st, sys
import costmodel as cm, planner as pl

suffix = sys.argv[1]
kw = {}
for a in sys.argv[2:]:
    k, v = a.split("=")
    kw[k] = float(v) if "." in v or k == "bound_mult" else int(v)
for bits in (512, 1024, 2048, 4096):
    nums = cm.load_inputs(bits); recs = pl.load_structure(bits)
    runs_v = cm.load_phase_runs(bits, suffix)
    runs_0 = cm.load_phase_runs(bits)[:len(runs_v)]          # same number of passes
    mv = [m["total"] for m in cm.reduce_runs(runs_v)]
    m0 = [m["total"] for m in cm.reduce_runs(runs_0)]
    c0 = pl.Cfg(**pl.SNAPSHOT); c1 = pl.Cfg("x", **kw, **pl.SNAPSHOT)   # the binaries are builds of the 20:30 source
    s0 = [cm.cost_C(n, r, pl.make_plan(r, c0), 1.0)[0] for n, r in zip(nums, recs)]
    s1 = [cm.cost_C(n, r, pl.make_plan(r, c1), c1.bound_mult)[0] for n, r in zip(nums, recs)]
    d_meas = [a - b for a, b in zip(m0, mv)]
    d_sim = [a - b for a, b in zip(s0, s1)]
    err = [a - b for a, b in zip(d_meas, d_sim)]
    print(f"{bits}{suffix} ({len(runs_v)} passes): measured mean {st.mean(m0):.3f} -> {st.mean(mv):.3f} (gain {1 - st.mean(mv)/st.mean(m0):+.1%})"
          f" | model C {st.mean(s0):.3f} -> {st.mean(s1):.3f} (gain {1 - st.mean(s1)/st.mean(s0):+.1%})"
          f" | per-input saving: measured {st.mean(d_meas):+.3f}, model {st.mean(d_sim):+.3f}, rms diff {(st.mean(e*e for e in err))**0.5:.3f}")
