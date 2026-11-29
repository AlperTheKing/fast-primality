#!/usr/bin/env python3
"""Every composite of inputs/composites.txt through the option matrix of a4v2: the answer
must start with "composite".  (An answer "probable-prime" has probability <= 2^-k by the
claim; at k >= 64 a single one is a defect, at k = 20 it is recorded and has to be examined.)

usage: run_composites.py [BIN]     env JOBS (default 4)
Writes logs/composites_run.log.
"""
import collections
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "a4v2")
JOBS = int(os.environ.get("JOBS", "4"))
SETS = [[], ["-P"], ["-S"], ["-J"], ["-P", "-J"], ["--no-lift"], ["--no-dyadic"], ["--no-learn"], ["--no-ladder"],
        ["-J", "--no-ladder"]]
EXTRA = [["--no-sqft3"], ["--no-fallback"], ["--force-dyadic"], ["--no-lift", "--no-dyadic", "--no-learn", "--no-ladder"],
         ["-S", "--no-sqft3"], ["-P", "--no-fallback"], ["-J", "--no-fallback"], ["--no-fallback", "--force-dyadic"]]
ROUND = ("ring round", "scalar round", "coupled dyadic", "learned order")


def stage(line):
    why = line.split("why=")[1] if "why=" in line else "?"
    if why in ("trial", "square", "even", "n < 2"):
        return "screen (trial division, square)"
    if "fallback=1" in line:
        return "fallback test (" + why.split(" (")[0] + ")"
    if why.startswith(ROUND):
        return "random rounds: " + why
    return "fixed chains: " + why


def main():
    rows = []
    for line in open(os.path.join(HERE, "inputs", "composites.txt")):
        tag, n = line.rstrip("\n").rsplit(" ", 1)
        rows.append((tag, int(n)))
    classes = {"small": [r for r in rows if r[1].bit_length() < 200], "large": [r for r in rows if r[1].bit_length() >= 200]}
    todo = []
    for s in SETS:
        for k in (20, 64, 128, 256):
            for t in ([], ["--no-trial", "-B", "64"], ["--no-trial", "-B", "2048"]):
                for rep in range(3 if k == 20 else 1):
                    todo.append(("small", ["-k", str(k)] + s + t))
        todo.append(("small", ["-k", "128", "--seeded"] + s))
        todo.append(("small", ["-k", "128", "--seeded", "--no-trial", "-B", "64"] + s))
        for k in (20, 128, 256):
            for t in ([], ["--no-trial"]):
                for rep in range(3 if k == 20 else 1):
                    todo.append(("large", ["-k", str(k)] + s + t))
        todo.append(("large", ["-k", "128", "--seeded", "--no-trial"] + s))
    for s in EXTRA:
        for t in ([], ["--no-trial", "-B", "64"]):
            todo.append(("small", ["-k", "128"] + s + t))
            todo.append(("large", ["-k", "128"] + s + t[:1]))
    t0 = time.time()
    family = collections.defaultdict(lambda: [set(), 0, 0])
    stages = collections.Counter()
    stages_family = collections.defaultdict(collections.Counter)
    accepted, problems = [], []
    per_class = collections.Counter()

    def work(job):
        cls, flags = job
        data = "".join("%d\n" % n for _, n in classes[cls])
        p = subprocess.run([BIN, "-v"] + flags, input=data, capture_output=True, text=True)
        return job, p.returncode, p.stdout.split("\n")[:-1], p.stderr[:200]

    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        for (cls, flags), rc, lines, err in ex.map(work, todo):
            items = classes[cls]
            if rc != 0 or len(lines) != len(items):
                problems.append((cls, flags, rc, len(lines), len(items), err))
            k = int(flags[1])
            for (tag, n), line in zip(items, lines):
                fam = tag.split(":")[0]
                f = family[fam]
                f[0].add(n)
                f[1] += 1
                per_class[cls] += 1
                if not line.startswith("composite"):
                    f[2] += 1
                    accepted.append((k, tag, n, "%s -v %s" % (BIN, " ".join(flags)), line[:300]))
                else:
                    st = stage(line)
                    stages[st] += 1
                    stages_family[fam][st.split(":")[0]] += 1
    out = ["binary: %s" % BIN,
           "composites: %d inputs, option runs: %d, decisions: %d (%s), wall %.1fs" %
           (len(rows), len(todo), sum(per_class.values()), dict(per_class), time.time() - t0), "",
           "family  composites  decisions  not-rejected"]
    for fam in sorted(family):
        f = family[fam]
        out.append("%-6s %10d %10d %10d" % (fam, len(f[0]), f[1], f[2]))
    out += ["", "where the composites were rejected:"]
    for st, c in sorted(stages.items(), key=lambda x: -x[1]):
        out.append("  %-75s %9d" % (st, c))
    out += ["", "per family:"]
    for fam in sorted(stages_family):
        out.append("  %s: %s" % (fam, dict(stages_family[fam])))
    out += ["", "process problems: %d" % len(problems)] + ["  " + repr(p) for p in problems[:20]]
    out += ["", "answers other than composite: %d" % len(accepted)] + ["  " + repr(a) for a in accepted[:200]]
    text = "\n".join(out) + "\n"
    open(os.path.join(HERE, "logs", "composites_run.log"), "w").write(text)
    print(text)
    return 1 if accepted or problems else 0


if __name__ == "__main__":
    sys.exit(main())
