"""Every integer 0 <= n < LIMIT (primes and composites) through the review binary, compared
with a sieve.  Looks for: a prime answered "composite", crashes / error messages, and
counts composites answered "probable-prime" (allowed with probability <= 2^-k each).

usage: small_all.py LIMIT "opts" ["opts" ...]
"""
import os
import subprocess
import sys
import time

import plib

HERE = os.path.dirname(os.path.abspath(__file__))
LIMIT = int(sys.argv[1])
flags = plib.sieve(LIMIT)
inp = "\n".join(map(str, range(LIMIT))) + "\n"
tot = 0
for optstr in sys.argv[2:]:
    opts = optstr.split()
    t0 = time.time()
    p = subprocess.run([os.path.join(HERE, "a4")] + opts, input=inp, capture_output=True, text=True)
    lines = p.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    rej = [n for n, l in enumerate(lines) if flags[n] and l.startswith("composite")]
    acc = [n for n, l in enumerate(lines) if not flags[n] and not l.startswith("composite")]
    odd = [l for l in lines if not (l.startswith("composite") or l.startswith("prime") or l.startswith("probable-prime"))]
    tot += len(lines)
    print("opts [%s]: lines %d/%d rc=%d stderr=%r  primes rejected: %d %s  composites accepted: %d %s  bad lines: %d  %.1fs" % (
        optstr, len(lines), LIMIT, p.returncode, p.stderr[:200], len(rej), rej[:10], len(acc), acc[:10], len(odd), time.time() - t0), flush=True)
    with open(os.path.join(HERE, "results", "small_all.txt"), "a") as f:
        f.write("limit=%d opts=[%s] lines=%d rc=%d stderr=%r primes_rejected=%s composites_accepted=%s badlines=%d\n" % (
            LIMIT, optstr, len(lines), p.returncode, p.stderr[:200], rej[:50], acc[:50], len(odd)))
print("small_all: %d decisions" % tot)
