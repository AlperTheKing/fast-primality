#!/usr/bin/env python3
"""
primes_c_check.py -- the program itself on primes n = 1 mod 4 with condition 3+ forced.

(1) exhaustive: for every prime n = 1 mod 4 below 400, `a4v2 count` (unmodified binary
    ../../target/a4v2) with --no-trial --no-fallback -B 64 -k 12 and the option sets
    "--force-dyadic", "--force-dyadic -S", "" puts every nonzero z of R through the
    sampling rule and ring_accept; for n = 1 mod 8 with --all-bases (c = a for every base).
    Required: racc = racc2 = neg (every z whose norm is a non-residue is accepted),
    zero = 0, frob = n^2 - 1.
(2) decisions: every prime n = 1 mod 4 below 200000, --no-trial --no-fallback
    --force-dyadic, k in {12, 40, 128}, with and without -S: the answer must be
    "probable-prime".

Run time of part (1): about 5 minutes on one core (the --all-bases loop is the cost);
part (2): about one second.  Output of the run of this review: primes_c.log.
"""
import subprocess, sys, time
from sec6_brute import is_prime

BIN = "../../target/a4v2"
t0 = time.time()
bad = []
lines = j2 = tot_neg = 0
for n in range(5, 400, 4):
    if not is_prime(n):
        continue
    for opts in (["--force-dyadic"], ["--force-dyadic", "-S"], []):
        cmd = [BIN, "--no-trial", "--no-fallback", "-B", "64", "-k", "12"] + opts
        if n % 8 == 1:
            cmd += ["--all-bases"]
        cmd += ["count", str(n)]
        out = subprocess.run(cmd, capture_output=True, text=True).stdout.strip().splitlines()
        for line in out:
            rec = dict(t.partition("=")[::2] for t in line.split())
            if "racc" not in rec:
                if "fallback" not in line and "skipped" not in line:
                    bad.append(line)
                continue
            lines += 1
            if rec["J2"] == "1":
                j2 += 1
                tot_neg += int(rec["neg"])
            if (rec["racc"] != rec["neg"] or rec["racc2"] != rec["neg"] or rec["zero"] != "0"
                    or int(rec["frob"]) != n * n - 1):
                bad.append(line)
print("exhaustive prime counts: lines %d, with J2 %d, z of non-residue norm through ring_accept with J2: %d, bad: %d (%.1fs)"
      % (lines, j2, tot_neg, len(bad), time.time() - t0))
for b in bad[:10]:
    print("BAD", b)

t0 = time.time()
ps = [n for n in range(5, 200000, 4) if is_prime(n)]
tot = withj2 = 0
notpp = []
for k in ("12", "40", "128"):
    for extra in ([], ["-S"]):
        cmd = [BIN, "--no-trial", "--no-fallback", "--force-dyadic", "-k", k, "-v"] + extra + [str(p) for p in ps]
        out = subprocess.run(cmd, capture_output=True, text=True).stdout.strip().splitlines()
        assert len(out) == len(ps), (len(out), len(ps))
        for p, line in zip(ps, out):
            tot += 1
            if "+J2" in line:
                withj2 += 1
            if not line.startswith("probable-prime") and not line.startswith("prime"):
                notpp.append((p, k, extra, line[:200]))
print("prime decisions: %d primes x 6 option sets = %d runs, with +J2: %d, not accepted: %d (%.1fs)"
      % (len(ps), tot, withj2, len(notpp), time.time() - t0))
for b in notpp[:10]:
    print("REJECTED", b)
