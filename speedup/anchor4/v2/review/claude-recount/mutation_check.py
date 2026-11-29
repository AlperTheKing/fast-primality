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

nmax = int(sys.argv[1])
groups = {}
for f in sys.argv[2:]:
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


stats = {}
total = 0
for (n, c), lines in sorted(groups.items()):
    scan = rc.scan_filtered(n, c)
    for line in lines:
        rec = rc.parse(line)
        total += 1
        base = orig_recount(rec, scan)
        assert not base["diffs"], line
        for name, patch in (("M1", m1), ("M2", m2), ("M3", m3), ("M5", m5)):
            rc.Anchor.accepts = patch
            try:
                res = orig_recount(rc.parse(line), scan)
            finally:
                rc.Anchor.accepts = orig_accepts
            if res["diffs"]:
                stats.setdefault(name, []).append((n, sorted(res["diffs"])))
        if rec["J2"] == "1":  # M4: the same line recounted as if 3+ were not in use (D is expected to differ too)
            mut = rc.parse(line.replace("+J2", "").replace(" J2=1 ", " J2=0 "))
            res = orig_recount(mut, scan)
            if "racc" in res["diffs"]:
                stats.setdefault("M4", []).append((n, sorted(res["diffs"])))
        if rec["q"] != "0":  # M6
            real_gcd = rc.gcd
            rc.gcd = lambda a, b: 1 if b == n else real_gcd(a, b)
            try:
                res = orig_recount(rc.parse(line), scan)
            finally:
                rc.gcd = real_gcd
            if res["diffs"]:
                stats.setdefault("M6", []).append((n, sorted(res["diffs"])))
print("lines recounted: %d (n <= %d), all equal to the printed counts without mutation" % (total, nmax))
for name in ("M1", "M2", "M3", "M4", "M5", "M6"):
    hits = stats.get(name, [])
    fields = sorted({k for _, d in hits for k in d})
    print("  %s detected by %4d lines at %3d moduli; fields that change: %s" % (name, len(hits), len({n for n, _ in hits}), fields))
