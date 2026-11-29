#!/usr/bin/env python3
"""mutation_check.py -- is the comparison of recount.py sensitive to the conditions it is
meant to test?  The same lines are recounted with one condition of the notes changed at a
time; a line "detects" the mutation when the mutated recount differs from the printed counts.

  M1  lifted condition: reject every element at positive height (l >= 1)
  M2  lifted condition at l >= 1: plain membership of y^(q^l) replaced by "always accept"
  M3  ring round, prime 2: any power of h_2 instead of an odd power
  M4  condition 3+ dropped (J2 lines)
  M5  torus conditions dropped (lines with torus anchors)
  M6  learning: gcd(gamma - 1, n) = 1 not required for a learnt root

usage: mutation_check.py NMAX LINES.txt [...]"""
import sys
import recount as rc

nmax = 0
groups = {}
for f in []:
    for line in open(f):
        if line.startswith("n=") and " racc=" in line:
            rec = rc.parse(line)
            if int(rec["n"]) <= nmax:
                groups.setdefault((int(rec["n"]), int(rec["c"])), []).append(line)

orig_accepts = rc.Anchor.accepts
orig_recount = rc.recount_line


def m1(self, y, odd=False):
    if self.kind != "full":
        G, q = self.G, self.q
        if G.pow(y, q ** self.v) != G.one:
            return False
        if G.pow(y, q ** self.j) != G.one:
            return False
    return orig_accepts(self, y, odd)


def m2(self, y, odd=False):
    if self.kind != "full":
        G, q = self.G, self.q
        if G.pow(y, q ** self.v) == G.one and G.pow(y, q ** self.j) != G.one:
            return True
    return orig_accepts(self, y, odd)


def m3(self, y, odd=False):
    return orig_accepts(self, y, False)


def m5(self, y, odd=False):
    if isinstance(self.G, rc.Ring):
        return True
    return orig_accepts(self, y, odd)


