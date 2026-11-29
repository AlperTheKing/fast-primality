"""Re-prove, in a fresh process, every prime of the lists c_*.txt from the certificate
files alone (lists/certs_*.jsonl), and check that every line of every c_ list is covered.
Lists a_ and b_ are re-proved directly (sieve / trial division / deterministic MR)."""
import glob
import json
import os
import sys
import time

import plib
from plib import pocklington, lucas_np1, proth, lucas_lehmer, prove, is_certified, CERTIFIED

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(HERE, "lists")
t0 = time.time()
bad = 0
only = sys.argv[1:]
for cf in sorted(glob.glob(os.path.join(L, "certs_*.jsonl"))):
    name = os.path.basename(cf)[6:-6]
    if only and name not in only:
        continue
    CERTIFIED.clear()
    proved = set()
    kinds = {}
    for line in open(cf):
        c = json.loads(line)
        n = int(c["n"])
        F = [int(x) for x in c["F"]]
        k = c["proof"]
        if k == "small":
            ok = prove(n) is True
        elif k == "pocklington":
            ok = pocklington(n, F)
        elif k == "lucas":
            ok = lucas_np1(n, F)
        elif k == "proth":
            ok = proth(n)
        elif k == "lucas-lehmer":
            p = int(c["tag"][2:])
            ok = n == (1 << p) - 1 and lucas_lehmer(p)
        else:
            ok = False
        if not ok:
            bad += 1
            print("NOT PROVED:", name, k, str(n)[:40])
        else:
            proved.add(n)
            if n >= plib.MR_LIMIT:
                CERTIFIED.add(n)
        kinds[k] = kinds.get(k, 0) + 1
    lf = os.path.join(L, "c_%s.txt" % name)
    members = [int(x) for x in open(lf).read().split()]
    missing = [m for m in members if m not in proved]
    bad += len(missing)
    print("%-12s certificates %4d %s  list %4d primes, %d not covered  [%.0fs]" % (name, len(proved), kinds, len(members), len(missing), time.time() - t0), flush=True)
if not only:
    for lf in sorted(glob.glob(os.path.join(L, "[ab]_*.txt"))):
        members = [int(x) for x in open(lf).read().split()]
        nb = sum(1 for m in members if prove(m) is not True)
        bad += nb
        print("%-24s %7d primes re-proved, %d failures  [%.0fs]" % (os.path.basename(lf), len(members), nb, time.time() - t0), flush=True)
print("verify_certs: %s" % ("ALL PROVED" if bad == 0 else "%d FAILURES" % bad))
