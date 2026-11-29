#!/usr/bin/env python3
"""Part 1d: the exit "a word is not a unit" on primes n <= 2^64, through the program.

For a prime n and admissible parameters the words q', 4ct are always units (q' divides d,
(d/n) = -1; t, c < n), and p is not a unit only if n | h = t^2 + c.  With the discriminants
of the program this happens exactly for n = 3 mod 8, c = -1, t = n - 1 (then u = X).
For every such prime below 4096: `a4v2 --no-trial -J -v --seeded -t n-1 n` must accept, with
chain=scalar+torus (the chain in R, not the ladder), and print the same line as --no-ladder.
"""
import os, subprocess, sys
from common import is_prime, jacobi
from part1_ladder import ladder

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "target", "a4v2")
bad, runs, kinds = [], 0, {}
for n in range(11, 4096, 8):          # n = 3 mod 8
    if not is_prime(n):
        continue
    t = n - 1
    assert jacobi(t * t + 1, n) == -1 and ladder(n, -1, t, 5) == ("nonunit", ["p"])
    out = []
    for extra in ([], ["--no-ladder"]):
        r = subprocess.run([BIN, "--no-trial", "-J", "-v", "--seeded", "-k", "40", "-t", str(t)] + extra + [str(n)], capture_output=True, text=True)
        out.append(r.stdout.strip())
    runs += 1
    f = [dict(x.partition("=")[::2] for x in o.split()[1:] if "=" in x) for o in out]
    verdict = out[0].split()[0]
    kinds[(verdict, f[0].get("chain"), f[0].get("fallback"))] = kinds.get((verdict, f[0].get("chain"), f[0].get("fallback")), 0) + 1
    if verdict not in ("prime", "probable-prime"):
        bad.append(("prime rejected", n, out[0]))
    if f[0].get("chain") == "scalar+ladder":
        bad.append(("ladder used although p is not a unit", n, out[0]))
    strip = lambda d: {k: v for k, v in d.items() if k != "time_ns"}
    if strip(f[0]) != strip(f[1]) or out[0].split()[0] != out[1].split()[0]:
        bad.append(("differs from --no-ladder", n, out[0], out[1]))
print("primes n = 3 mod 8 below 4096 with t = n-1 (n | h): %d; (verdict, chain, fallback): %s" % (runs, kinds))
print("mismatches: %d" % len(bad))
for x in bad[:10]:
    print("  MISMATCH", x)
sys.exit(1 if bad else 0)
