#!/usr/bin/env python3
"""a4v2 on labelled inputs other than the primes of ../../data.

1. the certified corpus grhprime/bench/vectors (primes, Carmichael numbers, prime
   powers, semiprimes, strong pseudoprimes to many bases, ...): verdict against the kind
2. the 967 composites of ../data/constructed_composites.txt, built so that the fixed
   chains pass more often than for random composites (products of primes p with
   p-1 | n-1, k(p-1)+1 families, ...): never "probable-prime"; with --no-trial as well
3. the 72 primes and balanced semiprimes of the validation panel of an earlier study,
   when that study is present (speedup/odd-order, not part of this repository)

usage: composites_check.py [RUNS]     (OS coins; RUNS repetitions of part 2, default 2)
"""
import collections, glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "target", "a4v2")
SPEED = os.path.join(HERE, "..", "..", "..")
RUNS = int(sys.argv[1]) if len(sys.argv) > 1 else 2
SETS = [[], ["-P"], ["-S"], ["-J"], ["-P", "-J"], ["--no-sqft3"], ["--no-lift"], ["--no-dyadic"], ["--no-learn"], ["--no-ladder", "-J"]]
ROUND = ("ring round", "scalar round", "coupled dyadic", "learned order")


def decide(flags, numbers):
    out = subprocess.run([BIN, "-v", *flags], input="\n".join(str(n) for n in numbers) + "\n", capture_output=True, text=True)
    lines = out.stdout.strip().split("\n")
    assert len(lines) == len(numbers), (flags, out.stderr[:200])
    return lines


def accepted(line):
    return line.startswith("prime") or line.startswith("probable-prime")


def main():
    bad = 0
    pool = ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "8")))
    parts = os.environ.get("PARTS", "123")
    # ---- 1. corpus
    recs = []
    for path in sorted(glob.glob(os.path.join(SPEED, "..", "grhprime", "bench", "vectors", "*.jsonl"))):
        for line in open(path):
            if line.strip():
                r = json.loads(line)
                recs.append((r["id"], r["kind"], int(r["hex"], 16)))
    jobs = [(s + k) for s in SETS for k in ([], ["-k", "256"], ["-k", "64"])] if "1" in parts else []
    total = 0
    for flags, lines in zip(jobs, pool.map(lambda f: decide(f, [n for _, _, n in recs]), jobs)):
        for (rid, kind, n), line in zip(recs, lines):
            total += 1
            if (kind == "prime") != accepted(line):
                bad += 1
                print("MISMATCH corpus", flags, rid, kind, line[:160])
    kinds = collections.Counter(k for _, k, _ in recs)
    print("corpus: %d vectors %s, %d option sets, %d decisions" % (len(recs), dict(kinds), len(jobs), total))
    # ---- 2. constructed composites
    cons = []
    for line in open(os.path.join(HERE, "..", "data", "constructed_composites.txt")):
        f = line.split()
        if len(f) >= 3 and not line.startswith("#"):
            cons.append((f[0], int(f[1]), int(f[2])))
    jobs = [(s + t + ["-k", k]) for s in SETS for t in ([], ["--no-trial"]) for k in ("20", "128") for _ in range(RUNS)]
    if "2" not in parts:
        jobs = []
    total = 0
    stage = collections.Counter()
    for flags, lines in zip(jobs, pool.map(lambda f: decide(f, [n for _, _, n in cons]), jobs)):
        for (fam, bits, n), line in zip(cons, lines):
            total += 1
            if not line.startswith("composite"):
                bad += 1
                print("ACCEPTED COMPOSITE", flags, fam, bits, n, line[:240])
            why = line.split("why=")[1] if "why=" in line else "?"
            stage["random rounds" if why.startswith(ROUND) else "trial division" if why in ("trial", "square", "even") else
                  "fallback test" if "fallback=1" in line else "fixed chains"] += 1
    print("constructed composites: %d inputs, %d..%d bits, %d option sets, %d decisions; rejected at: %s"
          % (len(cons), min(c[1] for c in cons), max(c[1] for c in cons), len(jobs), total, dict(stage)))
    # ---- 3. validation panel of the comparison study
    path = os.path.join(SPEED, "odd-order", "comparison", "fable-a4", "validation", "low", "inputs.json")
    if os.path.exists(path) and "3" in parts:
        rows = json.load(open(path))["rows"]
        nums = [int(r["n_hex"], 16) for r in rows]
        jobs = [(s + k) for s in SETS for k in ([], ["-k", "256"])]
        total = 0
        for flags, lines in zip(jobs, pool.map(lambda f: decide(f, nums), jobs)):
            for r, line in zip(rows, lines):
                total += 1
                if (r["kind"] == "prime") != accepted(line):
                    bad += 1
                    print("MISMATCH panel", flags, r["id"], r["kind"], line[:160])
        print("validation panel: %d inputs %s, %d decisions" % (len(rows), dict(collections.Counter(r["kind"] for r in rows)), total))
    print("mismatches: %d" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
