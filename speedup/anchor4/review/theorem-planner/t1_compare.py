#!/usr/bin/env python3
"""Reviewer's experiment: cost of the degenerate fixed ring element 1 + X for n = 3 mod 8.

usage: t1_compare.py original_binary experimental_binary file [flags...]
The experimental binary is a4.c with the search for t starting at 2 when c = -1 (one
line changed, see a4_t2_experiment.c).  For the inputs with n = 3 mod 8 the script
compares, per binary: fallbacks to SQFT3, ring / scalar rounds, how often an odd torus
anchor is in use, and the operation counters printed by -v (mul + sqr modular products
and redc reductions, summed over the inputs).  Operation counts are used instead of
time because timings are being measured on this machine.
"""
import re, subprocess, sys
sys.set_int_max_str_digits(0)
orig, exp, path, flags = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
nums = []
for line in open(path):
    line = line.strip()
    if line and not line.startswith("#"):
        n = int(line.split()[-1])
        if n % 8 == 3:
            nums.append(n)

def run(binary):
    out = subprocess.run([binary, "-v", *flags], input="\n".join(map(str, nums)) + "\n", capture_output=True, text=True).stdout.strip().split("\n")
    s = {"accepted": 0, "fallback": 0, "odd_ta": 0, "R": 0, "r": 0, "mul": 0, "sqr": 0, "redc": 0, "ring_chain": 0}
    for line in out:
        if not line.startswith("probable-prime"):
            continue
        g = lambda k: re.search(r"\b%s=(\S+)" % k, line).group(1)
        s["accepted"] += 1
        s["mul"] += int(g("mul")); s["sqr"] += int(g("sqr")); s["redc"] += int(g("redc"))
        if g("fallback") == "1":
            s["fallback"] += 1
            continue
        s["ring_chain"] += g("chain") != "scalar"
        ta = g("ta")
        s["odd_ta"] += ta != "-" and any(not it.startswith("2^") for it in ta.split("."))
        s["R"] += int(g("ring")); s["r"] += int(g("scalar"))
    return s

a, b = run(orig), run(exp)
print("file %s flags %s: %d inputs with n = 3 mod 8" % (path, flags or "default", len(nums)))
for name, s in (("original (t = 1)", a), ("experiment (t >= 2)", b)):
    print("  %-20s accepted %3d  SQFT3 fallbacks %2d  torus chain run %2d  odd torus anchor in use %2d  ring rounds %3d  scalar rounds %3d  mul+sqr %9d  redc %9d"
          % (name, s["accepted"], s["fallback"], s["ring_chain"], s["odd_ta"], s["R"], s["r"], s["mul"] + s["sqr"], s["redc"]))
print("  redc ratio experiment/original: %.3f" % (b["redc"] / a["redc"]))
