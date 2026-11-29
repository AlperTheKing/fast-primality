#!/usr/bin/env python3
"""mutation_check2.py -- the two mutations of the lifted condition (M1: reject at positive
height, M2: accept at positive height without membership) on every line that has an anchor
of partial order and (a) n > 1000 in the complete counts, (b) the list comparisons.  For (b)
the printed racc refers to the listed elements, which contain all of H, so the mutated
recount is made on H (Chinese remainder theorem) and compared with the printed racc, sacc.
usage: mutation_check2.py"""
import sys
from math import gcd
import recount as rc
import list_check as lc
import mutations as mc  # the patches M1, M2 of mutation_check.py

LOGS = lc.LOGS
out = {}


def run(tag, rec, scan):
    base = mc.orig_recount(rc.parse(rec["_line"]), scan)
    for name, patch in (("M1", mc.m1), ("M2", mc.m2)):
        rc.Anchor.accepts = patch
        try:
            res = mc.orig_recount(rc.parse(rec["_line"]), scan)
        finally:
            rc.Anchor.accepts = mc.orig_accepts
        changed = sorted(k for k in ("racc", "sacc") if res["diffs"].get(k) and not base["diffs"].get(k))
        key = (tag, name)
        out.setdefault(key, [0, 0, 0, set()])
        out[key][0] += 1
        out[key][1] += "racc" in changed
        out[key][2] += "sacc" in changed
        if changed:
            out[key][3].add(int(rec["n"]))


# (a) complete counts, n > 1000, anchors of partial order
groups = {}
for f in ("../../ref/logs/counts_9_4000.raw.txt", LOGS + "/extra_lines.txt"):
    for line in open(f):
        rec = rc.parse(line)
        if int(rec["n"]) > 1000 and ("~" in rec["sa"] or "~" in rec["ta"]):
            groups.setdefault((int(rec["n"]), int(rec["c"])), []).append(rec)
for (n, c), recs in sorted(groups.items()):
    scan = rc.scan_filtered(n, c)
    for rec in recs:
        run("complete counts n>1000", rec, scan)
# (b) list comparisons
for f in ("list_lines2.txt", "list_lines4.txt", "list_lines5.txt", "list_lines6.txt"):
    for line in open(LOGS + "/" + f):
        rec = rc.parse(line)
        if "~" not in rec["sa"] and "~" not in rec["ta"]:
            continue
        n, c = int(rec["n"]), int(rec["c"])
        H, _ = lc.global_H(n, c)
        R = rc.Ring(n, c)
        Hl = [(x, y, rc.jacobi(R.norm((x, y)), n)) for x, y in H]
        # units / neg / zero / frob of the printed line refer to the list: not compared here
        scan = dict(units=int(rec["units"]), neg=int(rec["neg"]), zero=int(rec["zero"]), H=Hl, frob_nonunit=None)
        run("list comparisons", rec, scan)
for (tag, name), (lines, dr, ds, mods) in sorted(out.items()):
    print("%-24s %s: %3d lines with an anchor of partial order; racc changes in %3d, sacc changes in %3d; moduli that detect it: %s" % (
        tag, name, lines, dr, ds, sorted(mods)))
