#!/usr/bin/env python3
"""Exhaustive version of "a prime is never rejected" on small primes, with the program's own
enumeration mode (`a4v2 count N`): after the deterministic part, EVERY base b in [1, n-1] goes
through the scalar round and EVERY nonzero z of R through the sampling rule and the ring round
(first round with the learning step, and a later round).  For a prime n the counts must be

   units = n^2-1, zero = 0, neg = (n^2-1)/2, frob = units, racc = racc2 = neg, sacc = n-1,
   lrej = 0, lacq + lnot = racc when a prime is being learnt, and every learnt root must
   accept all n-1 scalar bases;

and the deterministic part must never answer "composite".  (ref/check_counts.py does this for
composites only.)   usage: count_primes.py   env JOBS (default 4).  Writes logs/count_primes.log."""
import collections, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pf_common import PRIMES

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "a4v2")
SETS = [[], ["-P"], ["-S"], ["-J"], ["-P", "-J"], ["--no-lift"], ["--no-dyadic"], ["--no-learn"], ["--no-ladder"],
        ["-J", "--no-ladder"], ["--force-dyadic"], ["-S", "--force-dyadic"],
        ["--no-lift", "--no-dyadic", "--no-learn", "--no-ladder"]]
LIMIT = int(os.environ.get("LIMIT", "400"))
LIMIT_ALL = int(os.environ.get("LIMIT_ALL", "110"))


def parse(line):
    rec = {}
    head, sep, why = line.partition(" why=")
    for tok in head.split():
        key, _, v = tok.partition("=")
        rec[key] = v
    if sep:
        rec["why"] = why
    return rec


def job(args):
    flags, primes = args
    p = subprocess.run([BIN] + flags + ["count"] + [str(x) for x in primes], capture_output=True, text=True)
    return flags, primes, p.returncode, p.stdout.split("\n")[:-1], p.stderr[:200]


def main():
    t0 = time.time()
    ps = [p for p in PRIMES if 3 <= p < LIMIT]
    ps_all = [p for p in PRIMES if 3 <= p < LIMIT_ALL]
    todo = []
    for s in SETS:
        for k in ("12", "40"):
            for b in (["-B", "64"], ["-B", "2048"]) if s in ([], ["-J"]) else (["-B", "64"],):
                base = ["-k", k, "--no-trial", "--no-fallback"] + b + s
                for i in range(4):
                    todo.append((base, ps[i::4]))
    for s in ([], ["-S"], ["-J"], ["-P", "-J"], ["--no-learn"], ["-J", "--no-ladder"]):
        base = ["-k", "12", "--no-trial", "--no-fallback", "-B", "64", "--all-bases"] + s
        for i in range(4):
            todo.append((base, ps_all[i::4]))
    bad = []
    stat = collections.Counter()
    feats = collections.Counter()
    with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for flags, primes, rc, lines, err in ex.map(job, todo):
            if rc:
                bad.append(("PROCESS", flags, rc, err))
            k = int(flags[1])
            for line in lines:
                r = parse(line)
                n = int(r["n"])
                cmd = "%s %s count %d" % (BIN, " ".join(flags), n)
                if "verdict" in r:
                    stat["not counted: " + r["verdict"] + " (" + r.get("why", "") + ")"] += 1
                    if r["verdict"] != "fallback":
                        bad.append((n, cmd, line[:200]))
                    continue
                stat["plans counted"] += 1
                stat["scalar bases enumerated"] += n - 1
                stat["ring elements enumerated"] += n * n - 1
                exp = {"units": n * n - 1, "zero": 0, "neg": (n * n - 1) // 2, "frob": n * n - 1,
                       "racc": (n * n - 1) // 2, "racc2": (n * n - 1) // 2, "sacc": n - 1, "lrej": 0}
                wrong = [key for key, v in exp.items() if int(r[key]) != v]
                if int(r["q"]) and int(r["lacq"]) + int(r["lnot"]) != int(r["racc"]):
                    wrong.append("lacq+lnot")
                if r["roots"] != "-":
                    for item in r["roots"].split(","):
                        g, cnt, acc = item.split(":")
                        if int(acc) != n - 1:
                            wrong.append("root %s accepts %s bases" % (g, acc))
                if int(r["exponent"]) < k:
                    wrong.append("exponent")
                if wrong:
                    bad.append((n, cmd, wrong, line[:300]))
                for name, cond in (("partial anchor", "~" in r["sa"] or "~" in r["ta"]), ("2-part doubled", r["J2"] == "1"),
                                   ("learning", r["q"] != "0"), ("learnt roots", r["roots"] != "-"),
                                   ("torus anchors", r["ta"] != "-"), ("ladder", r["ladder"] == "1"),
                                   ("ring chain first", r["chain"] == "1")):
                    feats[name] += bool(cond)
    out = ["primes 3..%d (%d) in %d option sets x 2 targets, and every admissible base for primes below %d in 6 option sets"
           % (LIMIT, len(ps), len(SETS), LIMIT_ALL),
           "result: %s" % dict(stat), "plans with: %s" % dict(feats), "wall %.1fs" % (time.time() - t0),
           "violations: %d" % len(bad)] + ["  " + repr(b) for b in bad[:40]]
    text = "\n".join(out) + "\n"
    open(os.path.join(HERE, "logs", "count_primes.log"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
