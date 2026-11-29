#!/usr/bin/env python3
"""Task (b), second part: the constructed composites that reach the random rounds (or a fallback
test) are decided REP times each in every mode and at both targets; tabulates the reasons."""
import collections, os, subprocess, sys, time
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
REP = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
ns = [l.split()[0] for l in open(os.path.join(HERE, "reached_n.txt")) if l.strip()]
bad = total = 0
t0 = time.time()
for k in (20, 128):
    for flags in ([], ["-S"], ["-J"], ["--no-sqft3"], ["--no-sqft3", "-S"]):
        why = collections.Counter()
        inp = "".join((n + "\n") * REP for n in ns)
        out = subprocess.run([os.path.join(HERE, "a4"), "-v", "-k", str(k), *flags], input=inp, capture_output=True,
                             text=True).stdout.strip().split("\n")
        for line in out:
            total += 1
            if not line.startswith("composite"):
                bad += 1
                print("ACCEPTED COMPOSITE", k, flags, line[:300])
            why[line.split("why=")[-1]] += 1
        print(f"k={k} {' '.join(flags) or '(default)'}: " + "; ".join(f"{w}: {c}" for w, c in sorted(why.items(), key=lambda t: -t[1])), flush=True)
print(f"decisions: {total}, accepted: {bad}, {time.time()-t0:.0f}s")
