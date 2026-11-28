#!/usr/bin/env python3
"""lp_summary.py -- summary of results/transfer_lp.txt (output of transfer_lp.py)"""
import re
mx = 0; rows = 0; worst = None; fullmax = 0; nfull = 0; biasmax_rel = 0
Ns = set(); deltas = set(); hs = set(); fullN = set()
for ln in open('results/transfer_lp.txt'):
    m = re.match(r"N=(\d+) (.*?) h=(\d+)\s+x=(\S+)\s+delta=(\S+)\s+LP\(quotient,(\d+) rows\)=(\S+) claim=(\S+) diff=(\S+)", ln)
    assert m, ln[:80]
    rows += 1; Ns.add(int(m.group(1))); deltas.add(m.group(5)); hs.add(int(m.group(3)))
    d = abs(float(m.group(9)))
    if d > mx:
        mx = d; worst = (m.group(1), m.group(2).strip(), "h=" + m.group(3), "delta=" + m.group(5), m.group(6) + " rows", m.group(9))
    m2 = re.search(r"LP\(full,(\d+) vars,(\d+) rows\)=(\S+) diff=(\S+);", ln)
    if m2:
        nfull += 1; fullmax = max(fullmax, abs(float(m2.group(4)))); fullN.add(int(m.group(1)))
    m3 = re.search(r"explicit law: (\S+) value=(\S+) max bias=(\S+)", ln)
    assert m3 and m3.group(1) == "nonnegative", ln[:100]
    assert abs(float(m3.group(2)) - float(m.group(8))) < 1e-9, ln[:100]
    biasmax_rel = max(biasmax_rel, abs(float(m3.group(3)) / float(m.group(5)) - 1))
print("linear programs (quotient): %d, moduli: %s" % (rows, sorted(Ns)))
print("delta values:", sorted(deltas, key=float), " indices h from", min(hs), "to", max(hs))
print("max |LP(quotient) - claimed bound| = %.1e at %s" % (mx, worst))
print("full-group LPs: %d (moduli %s), max |LP(full) - claimed bound| = %.1e" % (nfull, sorted(fullN), fullmax))
print("explicit extremal law: density nonnegative, conditional mass equals the claimed bound (to 1e-9) in every row;")
print("   its max character bias equals delta up to the 4 printed digits (max relative deviation %.1e)" % biasmax_rel)
