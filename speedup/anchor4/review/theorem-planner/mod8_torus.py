#!/usr/bin/env python3
"""Reviewer's tally: fixed chain and torus anchors by residue class of n modulo 8.

usage: mod8_torus.py binary file [flags...]   (file: one decimal integer per line, or "tag n")
For every accepted input the -v line is parsed; per class n mod 8 the script counts the
chain that ran, how often an odd prime appears among the torus anchors, and the mean
numbers of ring and scalar rounds.
"""
import re, subprocess, sys
sys.set_int_max_str_digits(0)
binary, path, flags = sys.argv[1], sys.argv[2], sys.argv[3:]
nums = []
for line in open(path):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    nums.append(int(line.split()[-1]))
out = subprocess.run([binary, "-v", *flags], input="\n".join(map(str, nums)) + "\n", capture_output=True, text=True).stdout.strip().split("\n")
stat = {}
for n, line in zip(nums, out):
    if not line.startswith("probable-prime"):
        continue
    g = lambda k: re.search(r"\b%s=(\S+)" % k, line).group(1)
    cls = n % 8
    s = stat.setdefault(cls, {"n": 0, "ring": 0, "scalar+torus": 0, "scalar": 0, "fallback": 0, "odd_ta": 0, "ta_only_2": 0,
                              "R": 0, "r": 0, "t1": 0, "plus_has_odd_small": 0})
    s["n"] += 1
    if g("fallback") == "1":
        s["fallback"] += 1
        continue
    s[g("chain")] += 1
    ta = g("ta")
    odd = any(not item.startswith("2^") for item in ta.split(".")) if ta != "-" else False
    if g("chain") != "scalar":
        s["odd_ta"] += odd
        s["ta_only_2"] += (not odd)
        s["t1"] += g("t") == "1"
        s["plus_has_odd_small"] += any((n + 1) % q == 0 for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31))
    s["R"] += int(g("ring"))
    s["r"] += int(g("scalar"))
print("flags:", flags or "default", " file:", path)
for cls in sorted(stat):
    s = stat[cls]
    a4n = s["n"] - s["fallback"]
    print("  n mod 8 = %d: accepted %3d | chain ring %3d, scalar+torus %3d, scalar %3d, fallback %3d | torus chain run: odd torus anchor present %3d, only 2-part %3d (t=1 in %3d; n+1 has an odd prime <= 31 in %3d) | mean ring %.2f scalar %.2f"
          % (cls, s["n"], s["ring"], s["scalar+torus"], s["scalar"], s["fallback"], s["odd_ta"], s["ta_only_2"], s["t1"], s["plus_has_odd_small"],
             s["R"] / max(a4n, 1), s["r"] / max(a4n, 1)))
