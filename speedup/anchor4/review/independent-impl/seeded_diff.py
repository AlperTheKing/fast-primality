#!/usr/bin/env python3
"""
seeded_diff.py -- coin-exact differential test of a4 against a4_indep.py.

usage:
  seeded_diff.py range LO HI   [-k K] [--mode 0|1|2] [--trial] [-B b]     every odd n in [LO, HI)
  seeded_diff.py repeat N COUNT [...]                                      the same n COUNT times
  seeded_diff.py file PATH [--reps COUNT] [...]                            numbers from a file (first column
                                                                           or '<tag> <cls> <n>' lines)
The C program is run once with  -v --seeded --no-sqft3  (plus --no-trial unless --trial)
on the whole input sequence; c_sim.Simulator replays the SplitMix64 coin stream and
predicts every line with the predicates of a4_indep.py.  Every line must agree in:
verdict, exponent, why=, fallback, ring, scalar, a, c, t, chain and (when printed) sa, ta,
dm, dp, D.
"""
import sys, subprocess, collections, time, os
import a4_indep as A
import c_planner_port as P
import c_sim
from validate_plans import parse_line

HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.path.join(HERE, os.environ.get("A4BIN", "a4_2116"))
MODEFLAG = {0: [], 1: ["-S"], 2: ["-J"]}


def run(nums, K, mode, trial=False, bound=None, max_report=12, quiet=False):
    cmd = [A4, "-v", "--seeded", "--no-sqft3", "-k", str(K)] + MODEFLAG[mode]
    if not trial:
        cmd.append("--no-trial")
    if bound:
        cmd += ["-B", str(bound)]
    t0 = time.time()
    res = subprocess.run(cmd, input="".join("%d\n" % n for n in nums), capture_output=True, text=True)
    lines = res.stdout.splitlines()
    tc = time.time() - t0
    stats = collections.Counter()
    mismatches = []
    if res.returncode != 0 or len(lines) != len(nums):
        mismatches.append(("crash", None, "rc=%d lines=%d/%d stderr=%r" % (res.returncode, len(lines), len(nums), res.stderr[:300]), None))
        return stats, mismatches
    sim = c_sim.Simulator(K, mode, no_trial=not trial, bound=bound)
    for n, line in zip(nums, lines):
        rec = parse_line(line)
        verdict, E, why, fallback, R, r, cp = sim.decide(n)
        stats["lines"] += 1
        if rec is None:
            mismatches.append(("parse", n, line, None))
            continue
        exp = {"verdict": verdict, "why": why, "fallback": fallback}
        if verdict == "probable-prime":
            exp["E"] = E
        if cp is not None and cp["stage"] in ("rounds", "reject", "fallback"):
            exp["a"] = cp["a"]
            exp["c"] = cp["c"]
            exp["t"] = cp.get("t", 0)
            exp["chain"] = cp.get("chain", "scalar")
        if cp is not None and cp["stage"] == "rounds":
            exp["ring"], exp["scalar"] = R, r
            if verdict == "probable-prime":
                exp["sa"] = P.fmt_list(cp["sa"])
                exp["ta"] = P.fmt_list(cp["ta"])
                exp["dm"] = str(cp["dm"])
                exp["dp"] = str(cp["dp"])
                exp["D"] = str(cp["D"])
        if cp is not None and cp["stage"] == "fallback":
            exp["ring"], exp["scalar"] = 0, r
        diff = {k: (rec[k], v) for k, v in exp.items() if rec[k] != v}
        key = "%s | %s" % (verdict, why)
        stats[key] += 1
        if cp is not None and cp["stage"] == "rounds":
            stats["reached the rounds"] += 1
            stats["rounds chain=" + cp["chain"]] += 1
        if diff:
            mismatches.append(("diff", n, line, diff))
    if not quiet:
        print("C run %.1fs, simulation %.1fs, %d lines, K=%d mode=%d trial=%s bound=%s" % (
            tc, time.time() - t0 - tc, len(nums), K, mode, trial, bound))
        for k in sorted(stats):
            print("   %-62s %d" % (k, stats[k]))
        print("   MISMATCHES: %d" % len(mismatches))
        for kind, n, line, diff in mismatches[:max_report]:
            print("     ", kind, n, diff)
            print("        C:", (line or "")[:400])
    return stats, mismatches


def main(argv):
    K, mode, trial, bound, reps = 20, 0, False, None, 1
    pos = []
    i = 0
    while i < len(argv):
        s = argv[i]
        if s == "-k":
            K = int(argv[i + 1]); i += 1
        elif s == "--mode":
            mode = int(argv[i + 1]); i += 1
        elif s == "--trial":
            trial = True
        elif s == "-B":
            bound = int(argv[i + 1]); i += 1
        elif s == "--reps":
            reps = int(argv[i + 1]); i += 1
        else:
            pos.append(s)
        i += 1
    if pos[0] == "range":
        lo, hi = int(pos[1]), int(pos[2])
        nums = list(range(lo | 1, hi, 2))
    elif pos[0] == "repeat":
        nums = [int(pos[1])] * int(pos[2])
    elif pos[0] == "file":
        nums = []
        with open(pos[1]) as f:
            for line in f:
                parts = line.split()
                if not parts or parts[0].startswith("#"):
                    continue
                v = parts[2] if len(parts) >= 3 and parts[1] in ("P", "C", "?") else parts[0]
                nums.extend([int(v)] * reps)
    else:
        raise SystemExit("bad arguments")
    stats, mism = run(nums, K, mode, trial=trial, bound=bound)
    return 1 if mism else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
