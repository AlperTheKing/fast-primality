#!/usr/bin/env python3
"""more_lines.py -- run target/a4v2 `count` on inputs and option sets that the author's logs
do not contain, first with --probe (plan only, cheap), then with the full count for a
selection that fits a budget (a count costs about 1.2 microseconds * n^2).

Sets (candidates from find_cases.py and find_scalar_cases.py, both built on recount.py):
  T   torus anchors of partial order      -J [--no-ladder] -a A -t T
  F   full torus anchors with odd primes  -J -a A -t T
  C   ring chain first                    -P -J -a A -t T   and  -P -a A -t T
  J   condition 3+ with odd projections   --force-dyadic -a A
  L   a root can be learnt                [-S] -a A, k = 12, 24, 40
  O   every base, composite non-square n < OMAX, targets that the author did not use
      (k = 8, 16, 40, 64) and prime bounds other than 64 (-B 8, -B 16)
  R   primes below 132, every base

Every probe line goes to logs/probe_lines.txt (for `recount.py --plan-only`), every counted
line to logs/extra_lines.txt, each followed by the annotations  B=<bound> opts=<options>.

usage: more_lines.py CASES.txt SCALAR_CASES.txt [--budget 3.9e8] [--omax 700]
"""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
LOGS = os.path.join(HERE, "logs")
SIG = ("n", "a", "c", "t", "chain", "sa", "ta", "J2", "q")
JOBS = 4


def parse(line):
    rec = {}
    for tok in line.split():
        k, _, v = tok.partition("=")
        rec[k] = v
    return rec


def run(task):
    """task = (set, B, k, opts, tail) -> list of output lines"""
    name, B, k, opts, tail = task
    cmd = [BIN, "--no-trial", "--no-fallback", "-B", str(B), "-k", str(k)] + opts + tail
    out = subprocess.run(cmd, capture_output=True, text=True)
    return task, out.returncode, out.stdout.splitlines(), out.stderr.strip()


def main():
    cases, scases = sys.argv[1], sys.argv[2]
    budget = float(sys.argv[sys.argv.index("--budget") + 1]) if "--budget" in sys.argv else 3.9e8
    omax = int(sys.argv[sys.argv.index("--omax") + 1]) if "--omax" in sys.argv else 700
    known = set()
    for f in ("counts_9_4000.raw.txt", "counts_4001_16000.raw.txt"):
        for line in open(os.path.join(HERE, "..", "..", "ref", "logs", f)):
            rec = parse(line)
            known.add(tuple(rec[x] for x in SIG))
    probes = []
    seenT = {}
    for line in open(cases):
        w = line.split()
        kind, n, a, t = w[0], int(w[1]), w[2], w[3]
        if kind == "P" and n <= 2200:
            if seenT.get((n, a), 0) >= 3:
                continue
            seenT[(n, a)] = seenT.get((n, a), 0) + 1
            for k in (12, 24):
                probes.append(("T", 64, k, ["-J"], ["-a", a, "-t", t, "count", str(n)]))
            probes.append(("T", 64, 12, ["-J", "--no-ladder"], ["-a", a, "-t", t, "count", str(n)]))
        elif kind == "F" and n <= 1000:
            if seenT.get((n, a, "F"), 0) >= 3:
                continue
            seenT[(n, a, "F")] = seenT.get((n, a, "F"), 0) + 1
            probes.append(("F", 64, 12, ["-J"], ["-a", a, "-t", t, "count", str(n)]))
        elif kind == "C":
            for k in (12, 24):
                probes.append(("C", 64, k, ["-P", "-J"], ["-a", a, "-t", t, "count", str(n)]))
                probes.append(("C", 64, k, ["-P"], ["-a", a, "-t", t, "count", str(n)]))
    learn_q = {}
    for line in open(scases):
        w = line.split()
        kind, n, a = w[0], int(w[1]), w[2]
        if kind == "J":
            if seenT.get((n, "J"), 0) >= 2:
                continue
            seenT[(n, "J")] = seenT.get((n, "J"), 0) + 1
            for k in (12, 24):
                probes.append(("J", 64, k, ["--force-dyadic"], ["-a", a, "count", str(n)]))
        elif kind == "L" and n < 2600:
            learn_q.setdefault((str(n), a), set()).add(w[3])
            for k in (12, 24, 40):
                for opts in ([], ["-S"]):
                    probes.append(("L", 64, k, opts, ["-a", a, "count", str(n)]))
    def is_prime(m):
        return m > 1 and all(m % d for d in range(2, int(m ** 0.5) + 1))

    for n in range(11, 132, 2):
        if is_prime(n):  # set R: primes (every unit of non-residue norm and every base must be accepted)
            for opts in ([], ["-J"], ["--force-dyadic"]):
                probes.append(("R", 64, 12, opts, ["--all-bases", "count", str(n)]))
    for n in range(9, omax, 2):
        if is_prime(n) or int(n ** 0.5) ** 2 == n:
            continue
        for k in (8, 16, 40, 64):
            for opts in ([], ["-S"], ["-J"], ["--force-dyadic"], ["-P", "-J"]):
                probes.append(("O", 64, k, opts, ["--all-bases", "count", str(n)]))
        for B in (8, 16):
            for k in (12, 24):
                for opts in ([], ["-J"], ["--force-dyadic"]):
                    probes.append(("O", B, k, opts, ["--all-bases", "count", str(n)]))
    print("probe commands: %d" % len(probes))
    cand = {}  # signature (with B) -> (set, B, k, opts, tail for the count, rec)
    nprobe = 0
    verdicts = {}
    with open(os.path.join(LOGS, "probe_lines.txt"), "w") as fh, ThreadPoolExecutor(JOBS) as ex:
        tasks = [(name, B, k, opts + ["--probe"], tail) for name, B, k, opts, tail in probes]
        for (name, B, k, opts, tail), rcode, lines, err in ex.map(run, tasks, chunksize=32):
            if rcode:
                verdicts["exit code %d: %s" % (rcode, err[:60])] = verdicts.get("exit code %d: %s" % (rcode, err[:60]), 0) + 1
                continue
            opts = [o for o in opts if o != "--probe"]
            for line in lines:
                rec = parse(line)
                if "verdict" in rec:
                    key = name + " " + line.partition("verdict=")[2]
                    verdicts[key] = verdicts.get(key, 0) + 1
                    continue
                nprobe += 1
                fh.write("%s B=%d opts=%s\n" % (line, B, ",".join(opts) or "default"))
                sig = tuple(rec[x] for x in SIG) + (B,)
                if sig[:-1] in known and B == 64:
                    continue
                if name == "L" and rec["q"] not in learn_q.get((rec["n"], rec["a"]), ()):
                    continue  # only plans that learn at a prime where a root exists
                if sig not in cand:
                    cand[sig] = (name, B, k, opts, ["-a", rec["a"]] + (["-t", tail[tail.index("-t") + 1]] if "-t" in tail else []) + ["count", rec["n"]], rec)
    print("probe lines with a plan: %d; new signatures (not in the author's logs): %d" % (nprobe, len(cand)))
    for key in sorted(verdicts, key=verdicts.get, reverse=True)[:25]:
        print("  %8d  %s" % (verdicts[key], key))
    # ---- selection under the budget: per set, smallest moduli first, variety of plan shapes
    share = dict(T=0.30, F=0.10, C=0.08, J=0.15, L=0.16, O=0.19, R=0.02)
    chosen = []
    for name in "TFCJLOR":
        pool = sorted((s for s in cand if cand[s][0] == name), key=lambda s: (int(s[0]), s))
        spent, per_shape = 0.0, {}
        for s in pool:
            n = int(s[0])
            rec = cand[s][5]
            shape = (s[0], s[2] if n % 8 != 1 else "", s[5], s[6], s[7], s[8])  # the plan without the base (and without t)
            lim = 1 if name == "R" else 2 if name in "TFO" else 3
            if per_shape.get(shape, 0) >= lim:
                continue
            if spent + n * n > share[name] * budget and not (name == "J" and not spent):
                continue
            per_shape[shape] = per_shape.get(shape, 0) + 1
            spent += n * n
            chosen.append(s)
        print("set %s: %d new signatures, %d chosen, sum n^2 = %.3g" % (name, len(pool), sum(1 for s in chosen if cand[s][0] == name), spent))
    chosen.sort(key=lambda s: -int(s[0]))
    bad = 0
    with open(os.path.join(LOGS, "extra_lines.txt"), "w") as fh, ThreadPoolExecutor(JOBS) as ex:
        tasks = [cand[s][:5] for s in chosen]
        for (name, B, k, opts, tail), rcode, lines, err in ex.map(run, tasks, chunksize=1):
            if rcode or len(lines) != 1 or " racc=" not in lines[0]:
                bad += 1
                print("  count failed or gave no count line: %s %s -> %s %s" % (opts, tail, lines[:1], err[:80]))
                continue
            fh.write("%s B=%d opts=%s set=%s k=%d\n" % (lines[0], B, ",".join(opts) or "default", name, k))
            fh.flush()
    print("counted: %d lines (%d failed)" % (len(chosen) - bad, bad))


if __name__ == "__main__":
    main()
