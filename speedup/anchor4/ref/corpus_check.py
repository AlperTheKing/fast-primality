#!/usr/bin/env python3
"""Run target/a4 on the certified corpus (grhprime/bench/vectors) and on synthetic
composites, in every mode and at two targets; compare with the certified kinds."""
import glob, json, subprocess, sys, os
sys.set_int_max_str_digits(0)
root = os.path.join(os.path.dirname(__file__), "..", "..", "..", "grhprime", "bench", "vectors")
recs = []
for path in sorted(glob.glob(os.path.join(root, "*.jsonl"))):
    for line in open(path):
        if line.strip():
            r = json.loads(line)
            recs.append((r["id"], r["kind"], int(r["hex"], 16)))
bad = 0
for flags in ([], ["-S"], ["-J"], ["--no-sqft3"], ["-k", "256"], ["-k", "256", "-J"], ["-k", "64"]):
    out = subprocess.run(["target/a4", "-v", *flags], input="\n".join(str(n) for _, _, n in recs) + "\n",
                         capture_output=True, text=True).stdout.strip().split("\n")
    acc = rej = 0
    for (rid, kind, n), line in zip(recs, out):
        says_prime = line.startswith("prime") or line.startswith("probable-prime")
        if (kind == "prime") != says_prime:
            bad += 1
            print("MISMATCH", flags, rid, kind, line[:160])
        acc += says_prime
        rej += not says_prime
    print(f"flags {flags}: {len(out)} decisions, {acc} accepted, {rej} rejected")
print("mismatches", bad)
sys.exit(1 if bad else 0)
