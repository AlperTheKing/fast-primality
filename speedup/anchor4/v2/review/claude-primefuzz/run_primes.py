#!/usr/bin/env python3
"""Every prime of inputs/primes_*.txt through the option matrix of a4v2.

A decision is correct iff the output line starts with "prime" or "probable-prime" and, for
"probable-prime", the printed exponent (error<=2^-E, or plan-exponent=E with --seeded) is >= k.

usage: run_primes.py [BIN]         (default BIN: ./a4v2, built from src/a4v2.snapshot.c)
env:   JOBS (default 4)            number of a4v2 processes at a time
       PRIMES_GLOB (default primes_[A-L].txt: the first batch; primes_M?.txt: the second batch)
Writes logs/primes_run.log (summary, per-shape table, every failure with its command).
"""
import collections
import glob
import os
import re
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
TRIAL = [[], ["--no-trial", "-B", "64"], ["--no-trial", "-B", "2048"]]
COINS = [[], ["--seeded"]]
EXP_RE = re.compile(r"(?:error<=2\^-|plan-exponent=)(\d+)")


def load():
    rows = []
    for path in sorted(glob.glob(os.path.join(HERE, "inputs", os.environ.get("PRIMES_GLOB", "primes_[A-L].txt")))):
        for line in open(path):
            line = line.rstrip("\n")
            if line:
                tag, n = line.rsplit(" ", 1)
                rows.append((tag, int(n)))
    return rows


def jobs_for(cls):
    out = []
    if cls == "small":
        for s in SETS:
            for k in (20, 64, 128, 256):
                for t in TRIAL:
                    for c in COINS:
                        out.append(["-k", str(k)] + s + t + c)
        for s in EXTRA:
            for t in TRIAL[:2]:
                out.append(["-k", "128"] + s + t)
    elif cls == "large":
        for s in SETS:
            for k in (128, 256):
                for c in COINS:
                    out.append(["-k", str(k)] + s + c)
        for s in EXTRA:
            out.append(["-k", "128"] + s)
    elif cls == "giant_mr":      # no admissible base below 4096: the options do not reach the anchored code
        for s in ([], ["-P"], ["-J"], ["-J", "--no-ladder"]):
            for k in (20, 128):
                out.append(["-k", str(k)] + s)
        out.append(["-k", "64", "--seeded"])
    else:                        # giant with an admissible base
        for s in SETS:
            out.append(["-k", "128"] + s)
        for s in ([], ["-J"], ["-P", "-J"]):
            out.append(["-k", "256"] + s)
        out.append(["-k", "128", "--seeded"])
        out.append(["-k", "128", "-J", "--seeded"])
    return out


def classify(tag, n):
    b = n.bit_length()
    if b > 5000:
        return "giant_mr" if "a=0" in tag else "giant"
    return "small" if b < 200 else "large"


def features(line):
    f = []
    m = re.search(r" chain=(\S+) t=\d+ sa=(\S+) ta=(\S+) .* fallback=(\d) .* why=(.*)$", line)
    if not m:
        return ["unparsed"]
    chain, sa, ta, fb, why = m.groups()
    if why == "trial":
        return ["trial"]
    if fb == "1":
        return ["fallback:" + why.split(" (")[0] + (" (no base)" if "no small non-residue" in why else "")]
    f.append("anchored")
    f.append("chain=" + chain)
    if "~" in sa:
        f.append("lifted scalar")
    if "~" in ta:
        f.append("lifted torus")
    if "+J2" in sa:
        f.append("2-part doubled")
    if "+L" in sa:
        f.append("learning planned")
        if re.search(r"\+L\d+\.1", sa):
            f.append("learning acquired")
    if ta != "-":
        f.append("torus anchors")
    return f


def run(flags, numbers):
    """returns list of (index, line or None) and the exit status; restarts after a crash."""
    lines, status, start = [], 0, 0
    while start < len(numbers):
        data = "".join("%d\n" % n for n in numbers[start:])
        p = subprocess.run([BIN, "-v"] + flags, input=data, capture_output=True, text=True)
        got = p.stdout.split("\n")
        if got and got[-1] == "":
            got.pop()
        lines += got
        if len(got) == len(numbers) - start and p.returncode == 0:
            break
        status = p.returncode or -999
        # the input after the last answered one stopped the process: record it and go on
        lines.append("CRASH status=%d stderr=%s" % (p.returncode, p.stderr.strip()[:200]))
        start = len(lines)
    return lines, status


def main():
    rows = load()
    classes = collections.defaultdict(list)
    for tag, n in rows:
        classes[classify(tag, n)].append((tag, n))
    todo = [(cls, flags) for cls in ("giant_mr", "giant", "large", "small") for flags in jobs_for(cls) if classes[cls]]
    t0 = time.time()
    failures = []
    per_shape = collections.defaultdict(lambda: [set(), 0, 0])        # primes, decisions, failures
    per_tagletter = collections.defaultdict(lambda: [set(), 0, 0])
    feat = collections.Counter()
    feat_shape = collections.defaultdict(collections.Counter)
    per_class = collections.Counter()
    minexp = {}
    sample = []

    def work(job):
        cls, flags = job
        nums = [n for _, n in classes[cls]]
        return job, run(flags, nums)

    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        for (cls, flags), (lines, status) in ex.map(work, todo):
            k = int(flags[flags.index("-k") + 1])
            items = classes[cls]
            if len(lines) != len(items):
                failures.append(("LINECOUNT", cls, flags, len(lines), len(items)))
            for (tag, n), line in zip(items, lines):
                letter = tag[0]
                per_class[cls] += 1
                ps, pl = per_shape[tag], per_tagletter[letter]
                ps[0].add(n)
                pl[0].add(n)
                ps[1] += 1
                pl[1] += 1
                ok = True
                if line.startswith("prime"):
                    pass
                elif line.startswith("probable-prime"):
                    m = EXP_RE.search(line)
                    e = int(m.group(1)) if m else -1
                    if e < k:
                        ok = False
                    key = (cls, k)
                    if key not in minexp or e - k < minexp[key]:
                        minexp[key] = e - k
                else:
                    ok = False
                if not ok:
                    ps[2] += 1
                    pl[2] += 1
                    failures.append(("FAIL", tag, n, "%s -v %s" % (BIN, " ".join(flags)), line[:400]))
                for f in features(line):
                    feat[f] += 1
                    feat_shape[letter][f] += 1
            if len(sample) < 40:
                sample.append((flags, items[0][1], lines[0][:300] if lines else ""))
    dt = time.time() - t0
    out = []
    out.append("binary: %s" % BIN)
    out.append("primes: %d distinct inputs (%d lines), option runs: %d, decisions: %d, wall %.1fs, %d processes at a time"
               % (len(set(n for _, n in rows)), len(rows), len(todo), sum(per_class.values()), dt, JOBS))
    out.append("decisions per size class: %s" % dict(per_class))
    out.append("runs per class: %s" % {c: len(jobs_for(c)) for c in classes})
    out.append("least (printed exponent - k) per (class, k): %s" % {str(k): v for k, v in sorted(minexp.items())})
    out.append("")
    out.append("shape  primes  decisions  failures")
    for letter in sorted(per_tagletter):
        ps = per_tagletter[letter]
        out.append("%-5s %7d %10d %9d" % (letter, len(ps[0]), ps[1], ps[2]))
    out.append("")
    out.append("features of the decisions (all shapes):")
    for f, c in sorted(feat.items(), key=lambda x: -x[1]):
        out.append("  %-45s %9d" % (f, c))
    out.append("")
    out.append("features per shape letter:")
    for letter in sorted(feat_shape):
        out.append("  %s: %s" % (letter, ", ".join("%s=%d" % kv for kv in sorted(feat_shape[letter].items(), key=lambda x: -x[1]))))
    out.append("")
    out.append("per tag (primes decisions failures):")
    for tag in sorted(per_shape):
        ps = per_shape[tag]
        out.append("  %-70s %5d %8d %4d" % (tag, len(ps[0]), ps[1], ps[2]))
    out.append("")
    out.append("failures: %d" % len(failures))
    for f in failures[:300]:
        out.append("  " + repr(f))
    out.append("")
    out.append("sample lines:")
    for flags, n, line in sample:
        out.append("  %s | %d | %s" % (" ".join(flags), n, line))
    text = "\n".join(out) + "\n"
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    name = "primes_run.log" if len(sys.argv) <= 2 else sys.argv[2]
    open(os.path.join(HERE, "logs", name), "w").write(text)
    cut = text.split("per tag (primes decisions failures):")[0]
    print(cut)
    print("failures: %d" % len(failures))
    for f in failures[:40]:
        print("  ", f)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
