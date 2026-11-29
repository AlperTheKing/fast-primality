#!/usr/bin/env python3
"""Part 2, last step: for the plans counted by part2_program_counts.py (logs/part2_program_counts_*.log)
the exact probability of "probable prime", (racc/|S|)^R (sacc/(n-1))^r, against 2^-e for the
exponent e that the program prints for that plan (targets 12 and 24).  racc and sacc are the
counts confirmed in the logs; R, r, e come from `a4v2 ... --probe count n`; |S| = neg + zero."""
import glob, os, re, subprocess, sys
from fractions import Fraction
from common import factor, jacobi

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
rows, bad, worst = 0, [], (Fraction(0), None)
for path in sorted(glob.glob(os.path.join(HERE, "logs", "part2_program_counts_?.log"))):
    for line in open(path):
        m = re.match(r"n=(\d+)=\S+ a=(\d+) c=(-?\d+) t=(\d+) sa=(\S+) ta=(\S+) D=(\d+) ladder=\d \|H\|=(\d+) racc=(\d+) sacc=(\d+) ok", line)
        if not m:
            continue
        n, a, c, t = (int(m.group(i)) for i in (1, 2, 3, 4))
        racc, sacc = int(m.group(9)), int(m.group(10))
        units = 1
        for p, e in factor(n):
            units *= p ** (2 * (e - 1)) * (p - 1) * (p - jacobi(c, p))
        S = units // 2 + (n * n - 1 - units)
        for k in (12, 24):
            out = subprocess.run([BIN, "--no-trial", "--no-fallback", "-B", "64", "-k", str(k), "-J", "-a", str(a), "-t", str(t), "--probe", "count", str(n)],
                                 capture_output=True, text=True).stdout
            rec = dict(x.partition("=")[::2] for x in out.split())
            if rec.get("sa") != m.group(5) or rec.get("ta") != m.group(6) or rec.get("D") != m.group(7):
                bad.append(("plan changed with the target", n, a, t, k, out.strip()))
                continue
            R, r, e = int(rec["ring"]), int(rec["scalar"]), int(rec["exponent"])
            P = Fraction(racc, S) ** R * Fraction(sacc, n - 1) ** r
            rows += 1
            if e < k:
                bad.append(("exponent below the target", n, a, t, k, e))
            if P * 2 ** e > 1:
                bad.append(("probability above 2^-e", n, a, t, k, e, float(P)))
            if P * 2 ** e > worst[0]:
                worst = (P * 2 ** e, (n, a, t, k, R, r, e))
print("plans with a torus anchor of partial order, two targets each: %d; largest Pr * 2^e = %.6g at (n, a, t, k, R, r, e) = %s" % (rows, float(worst[0]), worst[1]))
print("mismatches: %d" % len(bad))
for x in bad[:10]:
    print("  MISMATCH", x)
sys.exit(1 if bad else 0)
