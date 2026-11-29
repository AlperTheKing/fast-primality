"""Target sweeps: every target k in a range, on small sets of proved primes, in six modes.
Looks for a rejected prime, an exponent below the target, a crash or stderr output.

usage: ksweep.py tiny | cubes | mixed
  tiny : every prime below 2000 with --no-trial, k = 1..400, bounds default / 64 / 1000000
  cubes: 30-bit primes with n-1 or n+1 divisible by q^3, q = 53..73 (hashed anchors, three
         levels; with many rounds the baby-step table reaches the full order q), k = 1..1300
  mixed: one prime of each structured kind below 2^64 (list b_structured, every 12th), k = 1..600
"""
import collections
import os
import re
import subprocess
import sys
import time

import plib
from plib import prove, SMALL

HERE = os.path.dirname(os.path.abspath(__file__))
what = sys.argv[1]
MODES = ([], ["-S"], ["-J"], ["--no-sqft3"], ["-J", "--no-sqft3"], ["-S", "--no-sqft3"])
extra_sets = [[]]
if what == "tiny":
    ns = [str(p) for p in SMALL if p < 2000]
    ks = range(1, 401)
    extra_sets = [["--no-trial"], ["--no-trial", "-B", "64"], ["--no-trial", "-B", "1000000"]]
elif what == "cubes":
    ns = []
    for q in (53, 59, 61, 67, 71, 73):
        for sign in (1, -1):
            j = 1500
            c = 0
            while c < 2:
                j += 1
                n = 2 * q ** 3 * j + sign
                if prove(n):
                    ns.append(str(n))
                    c += 1
    ks = range(1, 1301)
elif what == "mixed":
    ns = [l.strip() for l in open(os.path.join(HERE, "lists", "b_structured.txt"))][::12]
    ks = range(1, 601)
    extra_sets = [[], ["--no-trial", "-B", "1000000"]]
else:
    raise SystemExit("unknown sweep")
for n in ns:
    assert prove(int(n)) is True
t0 = time.time()
stats = collections.Counter()
bad = tot = 0
maxuses = 0
for extra in extra_sets:
    for mode in MODES:
        for k in ks:
            p = subprocess.run([os.path.join(HERE, "a4"), "-v", "-k", str(k)] + extra + mode, input="\n".join(ns) + "\n", capture_output=True, text=True)
            lines = p.stdout.strip().split("\n")
            if p.returncode or p.stderr or len(lines) != len(ns):
                print("ANOMALY rc=%d stderr=%r" % (p.returncode, p.stderr[:200]), extra, mode, k)
                bad += 1
            for n, l in zip(ns, lines):
                tot += 1
                v = l.split(" ", 1)[0]
                if v == "prime":
                    stats["prime(trial)"] += 1
                    continue
                if v != "probable-prime":
                    print("PRIME REJECTED", extra, mode, k, n, l)
                    bad += 1
                    continue
                e = int(re.search(r"error<=2\^-(\d+)", l).group(1))
                if e < k:
                    print("EXPONENT BELOW TARGET", extra, mode, k, n, l)
                    bad += 1
                kv = dict(re.findall(r"(\w+)=(\S+)", l))
                if kv["fallback"] == "0":
                    stats["a4 chain=" + kv["chain"]] += 1
                    maxuses = max(maxuses, int(kv["ring"]) + int(kv["scalar"]))
                else:
                    stats[kv["why"]] += 1
msg = "ksweep %s: %d primes, k=%d..%d, %d decisions, %d anomalies, max rounds in one plan %d, %s, %.0f s" % (
    what, len(ns), ks[0], ks[-1], tot, bad, maxuses, dict(stats), time.time() - t0)
print(msg)
with open(os.path.join(HERE, "results", "ksweep.txt"), "a") as f:
    f.write(msg + "\n")
