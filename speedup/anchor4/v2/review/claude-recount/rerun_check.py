#!/usr/bin/env python3
"""rerun_check.py -- does the binary now in target/ (built 04:15, after a4v2.c was last
modified at 04:15:24) still print the lines of ref/logs/counts_9_4000.raw.txt (written
04:12, i.e. by the build before that modification)?  The log does not record the option set
of a line, so the 17 option sets of ref/check_counts.py and k = 12, 24 are tried with
--probe until the plan (fields n .. exponent) is reproduced; for n <= FULLMAX the complete
count is then rerun and the whole line compared.  usage: rerun_check.py SAMPLE FULLMAX"""
import random, subprocess, sys

B = "../../target/a4v2"
CONFIGS = [[], ["-S"], ["-J"], ["-P"], ["-P", "-J"], ["-J", "--no-ladder"], ["-J", "-t", "3"], ["-J", "-t", "7"], ["--no-lift"],
           ["--no-dyadic"], ["--no-learn"], ["--force-dyadic"], ["-S", "--force-dyadic"], ["-J", "-t", "2"], ["-J", "-t", "4"],
           ["-J", "-t", "5"], ["-P", "-J", "-t", "3"]]
sample, fullmax = int(sys.argv[1]), int(sys.argv[2])
lines = [l.strip() for l in open("../../ref/logs/counts_9_4000.raw.txt")]
rng = random.Random(7)
chosen = [l for l in lines if int(l.split()[0][2:]) <= fullmax] + rng.sample([l for l in lines if int(l.split()[0][2:]) > fullmax], sample)
plan_ok = full_ok = full_tried = 0
missing = []
for l in chosen:
    w = l.split()
    n, a = w[0][2:], w[2][2:]
    head = l.split(" units=")[0]
    hit = None
    for k in ("12", "24"):
        for opts in CONFIGS:
            out = subprocess.run([B, "--no-trial", "--no-fallback", "-B", "64", "-k", k] + opts + ["--probe", "-a", a, "count", n],
                                 capture_output=True, text=True).stdout.strip()
            if out.split(" units=")[0] == head:
                hit = (k, opts)
                break
        if hit:
            break
    if not hit:
        missing.append(l[:110])
        continue
    plan_ok += 1
    if int(n) <= fullmax:
        full_tried += 1
        out = subprocess.run([B, "--no-trial", "--no-fallback", "-B", "64", "-k", hit[0]] + hit[1] + ["-a", a, "count", n],
                             capture_output=True, text=True).stdout.strip()
        full_ok += out == l
print("lines tried: %d; plan reproduced by the current binary: %d; complete line reproduced (n <= %d): %d of %d" % (
    len(chosen), plan_ok, fullmax, full_ok, full_tried))
for m in missing[:10]:
    print("  NOT reproduced:", m)
