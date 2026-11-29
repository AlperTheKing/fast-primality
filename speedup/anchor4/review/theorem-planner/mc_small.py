#!/usr/bin/env python3
"""Reviewer's end-to-end Monte-Carlo test of the certificate on small composites.

usage: mc_small.py [LIMIT=2000000] [TRIALS=40000] [binary] [BIG=1000000]

1. Every odd composite non-square n < LIMIT is given once to the binary with
   --no-trial -k 1 (so that small composites reach the algebra) in the modes default,
   -S and -J.  The inputs that reach the random rounds (accepted, or rejected by a ring
   or scalar round) are kept.
2. Each kept (n, mode) is decided TRIALS times with OS coins.  The number of acceptances
   is compared with
     (a) 2^-E, the printed certificate, and
     (b) the sharper statement of Lemmas 2 and 3 for this n:
         (F * D^(1-omega))^R * (d^(1-omega) |L| / (n-1))^r
         with F = |H|/|R^*| from the local counts and D, d, R, r from the -v line.
3. Every case with at least one acceptance is run again with BIG trials; it is flagged
   when the count exceeds the expectation under a bound by more than 4 standard
   deviations (and by more than 3 counts).
"""
import re, subprocess, sys, os
from fractions import Fraction
from math import gcd, sqrt

LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 2000000
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 40000
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "a4")
BIG = int(sys.argv[4]) if len(sys.argv) > 4 else 1000000

spf = list(range(LIMIT + 1))
i = 2
while i * i <= LIMIT:
    if spf[i] == i:
        for j in range(i * i, LIMIT + 1, i):
            if spf[j] == j:
                spf[j] = i
    i += 1

def factor(n):
    f = []
    while n > 1:
        p, e = spf[n], 0
        while n % p == 0:
            n //= p
            e += 1
        f.append((p, e))
    return f

def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0

cands = []
for n in range(9, LIMIT, 2):
    if spf[n] == n:
        continue
    f = factor(n)
    if all(e % 2 == 0 for _, e in f):
        continue
    cands.append(n)
sys.stderr.write("%d odd composite non-squares below %d\n" % (len(cands), LIMIT))

def field(line, k):
    m = re.search(r"\b%s=(\S+)" % k, line)
    return m.group(1) if m else None

flags_n = 0
tested = 0
summary = []
for mode in ([], ["-S"], ["-J"]):
    out = subprocess.run([BIN, "-v", "--no-trial", "-k", "1", *mode], input="\n".join(map(str, cands)) + "\n",
                         capture_output=True, text=True).stdout.strip().split("\n")
    assert len(out) == len(cands)
    kept = []
    why_count = {}
    for n, line in zip(cands, out):
        w = re.search(r"why=(.*)$", line).group(1)
        acc = line.startswith("probable-prime")
        key = "accepted" if acc else w
        why_count[key] = why_count.get(key, 0) + 1
        if acc or w.startswith("ring round") or w.startswith("scalar round"):
            if field(line, "fallback") == "1" or w.startswith("sqft3") or w.startswith("miller"):
                continue
            kept.append(n)
    sys.stderr.write("mode %s: reach the random rounds: %d\n" % (mode or "default", len(kept)))
    print("mode %s: outcomes of the single pass: %s" % (mode or "default", dict(sorted(why_count.items(), key=lambda kv: -kv[1]))))
    for n in kept:
        out = subprocess.run([BIN, "-v", "--no-trial", "-k", "1", *mode], input=(str(n) + "\n") * TRIALS,
                             capture_output=True, text=True).stdout.strip().split("\n")
        acc_lines = [l for l in out if l.startswith("probable-prime")]
        tested += 1
        if not acc_lines:
            summary.append((0.0, n, mode, 0, None, None))
            continue
        line = acc_lines[0]
        if field(line, "fallback") == "1":
            continue
        E = int(re.search(r"2\^-(\d+)", line).group(1))
        D, d = int(field(line, "D")), int(field(line, "dm"))
        R, r, c = int(field(line, "ring")), int(field(line, "scalar")), int(field(line, "c"))
        f = factor(n)
        om = len(f)
        H = Rs = L = 1
        for p, e in f:
            chi = jacobi(c, p)
            H *= gcd(n // p - 1, p * p - 1) if chi == -1 else gcd((n // p) ** 2 - 1, p - 1)
            Rs *= p ** (2 * (e - 1)) * (p - 1) * (p - chi)
            L *= gcd(n - 1, p - 1)
        ring_b = Fraction(H, Rs) / Fraction(D) ** (om - 1)
        scal_b = Fraction(L, n - 1) / Fraction(d) ** (om - 1)
        lem = float(ring_b ** R * scal_b ** r)
        cert = 2.0 ** -E
        k = len(acc_lines)
        # second stage: many more trials for every case that was accepted at least once
        out2 = subprocess.run([BIN, "--no-trial", "-k", "1", *mode], input=(str(n) + "\n") * BIG,
                              capture_output=True, text=True).stdout.split("\n")
        k2 = sum(1 for l in out2 if l.startswith("probable-prime"))
        for name, b in (("certificate 2^-E", cert), ("Lemmas 2-3", lem)):
            exp = BIG * b
            if k2 > exp + 4 * sqrt(exp) + 3:
                flags_n += 1
                print("FLAG %s exceeded: n=%d %s mode=%s accepted %d of %d, bound %.3e (expected <= %.1f) | %s"
                      % (name, n, f, mode or "default", k2, BIG, b, exp, line[:200]))
        summary.append((k2 / BIG / lem if lem > 0 else 0.0, n, mode, k2, E, lem))
        print("stage 2: n=%d %s mode=%s plan D=%d d=%d ring=%d scalar=%d E=%d | accepted %d of %d = %.3e | Lemma 2-3 bound %.3e | certificate %.3e"
              % (n, f, mode or "default", D, d, R, r, E, k2, BIG, k2 / BIG, lem, cert))
summary.sort(reverse=True)
print("cases (n, mode) run with %d trials each: %d; second stage with %d trials: %d; flags: %d" % (TRIALS, tested, BIG, sum(1 for s in summary if s[4] is not None), flags_n))
print("largest observed frequency relative to the bound of Lemmas 2-3 (1.0 = bound attained):")
for ratio, n, mode, k, E, lem in summary[:15]:
    print("   n=%d mode=%s accepted=%d  E=%s  lemma bound=%s  observed/bound=%.3f" % (n, mode or "default", k, E, "%.3e" % lem if lem else None, ratio))
