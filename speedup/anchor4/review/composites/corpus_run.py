#!/usr/bin/env python3
"""Task (a): certified composites of grhprime/bench/vectors in all modes.

For every record whose kind is not "prime": modes default, -S, -J, --no-sqft3 (and the
combinations with --no-trial), targets -k 20 and 128, RUNS independent runs each with
the OS generator.  Any line that does not start with "composite" is a failure.
Prints a table of the rejection reasons (why=) per mode.
"""
import glob, json, os, subprocess, sys, collections, time

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.path.join(HERE, "a4")
ROOT = os.path.join(HERE, "..", "..", "..", "..", "grhprime", "bench", "vectors")
RUNS = int(sys.argv[1]) if len(sys.argv) > 1 else 5
WITH_PRIMES = len(sys.argv) > 2 and sys.argv[2] == "primes"

recs = []
for path in sorted(glob.glob(os.path.join(ROOT, "*.jsonl"))):
    for line in open(path):
        if line.strip():
            r = json.loads(line)
            recs.append((r["id"], r["kind"], int(r["hex"], 16)))
comp = [r for r in recs if r[1] != "prime"]
primes = [r for r in recs if r[1] == "prime"]
print(f"records: {len(recs)}  composites: {len(comp)}  primes: {len(primes)}")
kinds = collections.Counter(k for _, k, _ in comp)
print("kinds:", dict(kinds))

modes = [[], ["-S"], ["-J"], ["--no-sqft3"], ["--no-trial"], ["--no-trial", "-S"], ["--no-trial", "-J"],
         ["--no-trial", "--no-sqft3"], ["--no-sqft3", "-J"], ["--no-sqft3", "-S"]]
bad = 0
total = 0
for k in (20, 128):
    for flags in modes:
        why = collections.Counter()
        t0 = time.time()
        for run in range(RUNS):
            inp = "\n".join(str(n) for _, _, n in comp) + "\n"
            out = subprocess.run([A4, "-v", "-k", str(k), *flags], input=inp, capture_output=True,
                                 text=True).stdout.strip().split("\n")
            assert len(out) == len(comp), (len(out), len(comp))
            for (rid, kind, n), line in zip(comp, out):
                total += 1
                if not line.startswith("composite"):
                    bad += 1
                    print("ACCEPTED COMPOSITE", k, flags, rid, kind, line[:300])
                w = line.split("why=")[-1] if "why=" in line else "?"
                why[w] += 1
        print(f"k={k:3d} flags={' '.join(flags) or '(default)':28s} {time.time()-t0:6.1f}s  " +
              "; ".join(f"{w}: {c}" for w, c in sorted(why.items(), key=lambda t: -t[1])))
        sys.stdout.flush()
print(f"decisions on composites: {total}, accepted: {bad}")

# sanity (optional, slow: 16384-bit primes): the primes of the corpus are accepted in the same modes
badp = 0
for k in ((20, 128) if WITH_PRIMES else ()):
    for flags in ([], ["-S"], ["-J"], ["--no-sqft3"]):
        inp = "\n".join(str(n) for _, _, n in primes) + "\n"
        out = subprocess.run([A4, "-v", "-k", str(k), *flags], input=inp, capture_output=True,
                             text=True).stdout.strip().split("\n")
        for (rid, kind, n), line in zip(primes, out):
            if not (line.startswith("prime") or line.startswith("probable-prime")):
                badp += 1
                print("REJECTED PRIME", k, flags, rid, line[:300])
            elif line.startswith("probable-prime"):
                e = int(line.split("error<=2^-")[1].split()[0])
                if e < k:
                    badp += 1
                    print("EXPONENT BELOW TARGET", k, flags, rid, line[:300])
print("prime rejections / exponent defects:", badp)
sys.exit(1 if bad or badp else 0)
