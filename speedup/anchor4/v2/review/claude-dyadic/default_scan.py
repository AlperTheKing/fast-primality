#!/usr/bin/env python3
"""
default_scan.py LIMIT [HCAP] -- every odd composite non-square n = 1 mod 4 below LIMIT whose
DEFAULT base (least prime a with Jacobi (a/n) = -1) satisfies a^((n-1)/2) = -1 mod n, i.e.
every composite that passes the first test of the program's own scalar chain.  For each of
them the acceptance code of the program (harness a4v2_zlist, list mode, see zlist_check.py)
is run on every element of H and on 5000 random elements outside H, with the plans
"--force-dyadic -S" (condition 3+ whenever admissible) and "-S --no-learn" (3+ only when
the planner prefers it), and compared as a set with the conditions of the note.
"""
import sys, time
from math import gcd
from sec6_brute import jacobi, factor, v2
import zlist_check as Z

LIMIT = int(sys.argv[1])
HCAP = int(sys.argv[2]) if len(sys.argv) > 2 else 400000
t0 = time.time()
sieve = bytearray([1]) * LIMIT
sieve[0:2] = b"\0\0"
i = 2
while i * i < LIMIT:
    if sieve[i]:
        sieve[i * i::i] = bytearray(len(range(i * i, LIMIT, i)))
    i += 1
small = [p for p in range(2, 200) if sieve[p]]
cands = []
for n in range(9, LIMIT, 4):
    if sieve[n]:
        continue
    for a in small:
        j = jacobi(a, n)
        if j == -1:
            break
    else:
        continue
    if pow(a, (n - 1) // 2, n) == n - 1:
        r = int(n ** 0.5)
        while r * r > n:
            r -= 1
        while (r + 1) * (r + 1) <= n:
            r += 1
        if r * r != n:
            cands.append((n, a))
print("# composites n = 1 mod 4 below %d passing a^((n-1)/2) = -1 for the default base: %d (%.1fs)"
      % (LIMIT, len(cands), time.time() - t0), flush=True)
results = []
skipped = []
exits = {}
for n, a in cands:
    fac = factor(n)
    size = 1
    for p, e in fac:
        if e > 1 and p ** e > 700:
            size = None
            break
        chi = jacobi(a, p)
        size *= gcd(n - p, p * p - 1) if chi == -1 else gcd(n * n - 1, p - 1)
    if size is None or size > HCAP:
        skipped.append((n, a, size))
        continue
    for opts in (["--force-dyadic", "-S"], ["-S", "--no-learn"]):
        r = Z.run(n, a, opts, forced=True)
        if r:
            results.append(r)
print("=" * 78)
print("pairs run: %d   skipped (|H| above %d or large prime power): %s" % (len(cands) - len(skipped), HCAP, skipped))
print("count lines: %d   with +J2: %d   with violations: %d   bound 2*acc*D^(w-1) = |H| attained: %d   wall %.1fs"
      % (len(results), sum(1 for r in results if r["J2"]), sum(1 for r in results if r["viol"]),
         sum(1 for r in results if r["eq"]), time.time() - t0))
j2 = [r for r in results if r["J2"]]
print("+J2 plans: distinct n %d; with an odd anchor %d; with an anchor of partial order %d; w=3: %d; s values %s"
      % (len(set(r["n"] for r in j2)), sum(1 for r in j2 if "." in r["sa"]), sum(1 for r in j2 if "~" in r["sa"]),
         sum(1 for r in j2 if len(factor(r["n"])) >= 3), sorted(set(v2(r["n"] - 1) for r in j2))))
for r in results:
    if r["viol"]:
        print("VIOLATION", r)
