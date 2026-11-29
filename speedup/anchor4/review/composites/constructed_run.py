#!/usr/bin/env python3
"""Task (b): run the constructed composites (constructed.txt, from gen_composites.py) through
review/composites/a4 in the modes default, -S, -J, --no-sqft3 (with and without --no-trial),
targets -k 20 and 128, RUNS runs each (OS generator).  Any verdict other than "composite"
is reported.  Prints, per family, how the inputs were rejected (fixed chain or random rounds).

usage: constructed_run.py [RUNS] [FILE]
"""
import collections, os, subprocess, sys, time

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = int(sys.argv[1]) if len(sys.argv) > 1 else 3
FILE = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "constructed.txt")
recs = []
for line in open(FILE):
    f = line.split()
    if len(f) >= 3 and not line.startswith("#"):
        recs.append((f[0], int(f[1]), int(f[2])))
print(f"{len(recs)} composites, {min(r[1] for r in recs)}..{max(r[1] for r in recs)} bits, {len(set(r[0] for r in recs))} families")
inp = "\n".join(str(n) for _, _, n in recs) + "\n"
modes = [[], ["-S"], ["-J"], ["--no-sqft3"], ["--no-trial"], ["--no-trial", "-S"], ["--no-trial", "-J"],
         ["--no-trial", "--no-sqft3"]]
bad = total = 0
stage = collections.defaultdict(collections.Counter)   # family -> reason class
reached = collections.Counter()
ROUND = ("ring round", "scalar round")
for k in (20, 128):
    for flags in modes:
        t0 = time.time()
        why = collections.Counter()
        for run in range(RUNS):
            out = subprocess.run([os.path.join(HERE, "a4"), "-v", "-k", str(k), *flags], input=inp, capture_output=True,
                                 text=True).stdout.strip().split("\n")
            assert len(out) == len(recs)
            for (fam, bits, n), line in zip(recs, out):
                total += 1
                if not line.startswith("composite"):
                    bad += 1
                    print("ACCEPTED COMPOSITE", k, flags, fam, bits, n, line[:300])
                w = line.split("why=")[-1]
                why[w] += 1
                stage[fam][w] += 1
                if w.startswith(ROUND) or "sqft3" in w or "miller" in w:
                    reached[(fam, bits, n)] += 1
        print(f"k={k:3d} {' '.join(flags) or '(default)':24s} {time.time()-t0:5.1f}s  " +
              "; ".join(f"{w}: {c}" for w, c in sorted(why.items(), key=lambda t: -t[1])), flush=True)
print(f"\ndecisions: {total}, accepted composites: {bad}")
print("\nper family (all modes pooled):")
for fam in sorted(stage):
    print(f"  {fam:28s} " + "; ".join(f"{w}: {c}" for w, c in sorted(stage[fam].items(), key=lambda t: -t[1])))
print(f"\ninputs that reached the random rounds or a fallback test in some mode: {len(reached)}")
with open(os.path.join(HERE, "constructed_reached.txt"), "w") as f:
    for (fam, bits, n), c in sorted(reached.items(), key=lambda t: (t[0][1], t[0][0])):
        f.write(f"{fam} {bits} {n} # reached in {c} of the runs\n")
sys.exit(1 if bad else 0)
