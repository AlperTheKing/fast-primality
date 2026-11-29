#!/usr/bin/env python3
"""a4v2 on the archived positive panels.

1. Every option set must answer "probable-prime" with a printed exponent >= k for every
   prime of ../../data (848 inputs of 512 to 8192 bits, all proved prime by ECPP; see
   ../../data/ecpp_index.jsonl).
2. With -P and seeded coins the plan must equal the plan of Codex's build of the same
   refinements on version 1 (odd-order/comparison/fable-a4/early-components/target/audit),
   field by field; operation counts must be equal whenever the fixed chains are the same
   computation (no separate torus chain, where a4v2 runs the trace ladder, and no prime
   power above the cap of the tested level, which a4v2 divides out only up to that level).
   This ties a4v2 to the source it was derived from.

usage: primes_check.py [FILE ...]        (default: all holdout_* and random_* files)
"""
import glob, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "target", "a4v2")
REF = os.path.join(HERE, "..", "..", "..", "odd-order", "comparison", "fable-a4", "early-components", "target", "audit")
DATA = os.path.join(HERE, "..", "..", "data")
SETS = [[], ["-P"], ["-S"], ["-J"], ["-P", "-J"], ["--no-lift"], ["--no-dyadic"], ["--no-learn"], ["--no-ladder"],
        ["--no-lift", "--no-dyadic", "--no-learn", "--no-ladder"]]
PLAN = ("a", "c", "t", "sa", "ta", "dm", "dp", "D", "ring", "scalar")


def fields(line):
    rec = {"verdict": line.split()[0]}
    for tok in line.split()[1:]:
        key, sep, val = tok.partition("=")
        if sep:
            rec[key] = val
    if "error<" in rec:
        rec["exponent"] = rec["error<"].split("^-")[1]
    if "plan-exponent" in rec:
        rec["exponent"] = rec["plan-exponent"]
    return rec


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True).stdout.strip()


def one(job):
    n, k = job
    bad, stats = [], dict(decisions=0, compared=0, counts_equal=0, learning=0, ladder=0, same_chains=0)
    for opts in SETS:
        line = run([BIN, "-k", str(k), "-v"] + opts + [n])
        rec = fields(line)
        stats["decisions"] += 1
        if rec["verdict"] != "probable-prime" or int(rec.get("exponent", -1)) < k:
            bad.append((n[:20], k, opts, line[:200]))
    if os.path.exists(REF):
        mine = fields(run([BIN, "--seeded", "-P", "-k", str(k), "-v", n]))
        ref = fields(run([REF, "--seeded", "-k", str(k), "-v", n]))
        stats["compared"] += 1
        chain = mine["chain"].replace("scalar+ladder", "scalar+torus")
        stats["ladder"] += mine["chain"] == "scalar+ladder"
        learning = "+L" in mine.get("sa", "")
        stats["learning"] += learning
        diff = [f for f in PLAN if mine.get(f) != ref.get(f)]
        if chain != ref["chain"]:
            diff.append("chain")
        if mine["verdict"] != ref["verdict"]:
            diff.append("verdict")
        if learning:
            if int(mine["exponent"]) < int(ref["exponent"]):
                diff.append("exponent below the reference")
        elif mine["exponent"] != ref["exponent"]:
            diff.append("exponent")
        # the fixed chains are the same computation unless the trace ladder ran or a prime power
        # above the cap was divided out only up to its tested level (trunc > 0)
        same_chains = mine["chain"] != "scalar+ladder" and mine.get("trunc", "0") == "0"
        stats["same_chains"] += same_chains
        if same_chains:
            if all(mine[f] == ref[f] for f in ("mul", "sqr", "redc")):
                stats["counts_equal"] += 1
            else:
                diff.append("operation counts")
        if diff:
            bad.append((n[:20], k, "reference", diff))
    return bad, stats


def main():
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(DATA, "holdout_*.txt")) + glob.glob(os.path.join(DATA, "random_*.txt")))
    jobs = []
    for f in files:
        for line in open(f):
            line = line.strip()
            if line and not line.startswith("#"):
                jobs += [(line, 128), (line, 256)]
    total, bad = {}, []
    with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "8"))) as ex:
        for b, st in ex.map(one, jobs):
            bad += b
            for key, val in st.items():
                total[key] = total.get(key, 0) + val
    print("primes %d, targets 128 and 256, option sets %d: %d decisions" % (len(jobs) // 2, len(SETS), total["decisions"]))
    print("compared with the reference build (-P, seeded): %d plans; %d with learning; %d with the trace ladder; "
          "operation counts equal in %d of the %d cases where the fixed chains are the same computation"
          % (total["compared"], total["learning"], total["ladder"], total["counts_equal"], total["same_chains"]))
    print("failures: %d" % len(bad))
    for b in bad[:30]:
        print("  FAIL", b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
