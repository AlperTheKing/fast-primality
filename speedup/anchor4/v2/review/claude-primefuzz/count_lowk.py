#!/usr/bin/env python3
"""Exact Pr[probable prime] for small composites at LOW targets (k = 1, 2, 3, 5, 8), from the
program's enumeration mode, against the printed exponent: Pr <= 2^-e.
(ref/check_counts.py does this at k = 12 and 24; low targets give the plans with the fewest
rounds, where Pr * 2^e is largest.)  Every odd composite non-square n in [9, LIMIT), every admissible base (--all-bases).

  ring round    p1 = racc / (neg + zero)   first round,   p2 = racc2 / (neg + zero) later rounds
  no learning   Pr = p1 * p2^(R-1) * (sacc/(n-1))^r
  learning q    Pr = p2^(R-1) * [ lnot (sacc/(n-1))^r + sum_roots cnt (rootacc/(n-1))^fewer ] / (neg + zero)

usage: count_lowk.py   env LIMIT (default 300), JOBS.  Writes logs/count_lowk.log."""
import collections, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from pf_common import PRIMES

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "a4v2")
LIMIT = int(os.environ.get("LIMIT", "400"))
SETS = [[], ["-S"], ["-J"], ["-P"], ["-P", "-J"], ["--force-dyadic"], ["--no-learn"], ["-J", "--no-ladder"]]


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
    flags, ns = args
    p = subprocess.run([BIN] + flags + ["count"] + [str(x) for x in ns], capture_output=True, text=True)
    return flags, p.returncode, p.stdout.split("\n")[:-1]


def main():
    t0 = time.time()
    ps = set(PRIMES)
    ns = [n for n in range(9, LIMIT, 2) if n not in ps and math.isqrt(n) ** 2 != n]
    todo = []
    for s in SETS:
        for k in ("1", "2", "3", "5", "8"):
            todo.append((["-k", k, "--no-trial", "-B", "64", "--no-fallback", "--all-bases"] + s, ns))
    stat = collections.Counter()
    worst = (Fraction(0), None)
    bad = []
    with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for flags, rc, lines in ex.map(job, todo):
            if rc:
                bad.append(("PROCESS", flags, rc))
            k = int(flags[1])
            for line in lines:
                r = parse(line)
                if "verdict" in r:
                    stat[r["verdict"]] += 1
                    if r["verdict"] == "prime":
                        bad.append(("prime verdict", flags, line[:120]))
                    continue
                n = int(r["n"])
                e = int(r["exponent"])
                R, rr, q, fewer = int(r["ring"]), int(r["scalar"]), int(r["q"]), int(r["fewer"])
                S = int(r["neg"]) + int(r["zero"])
                if int(r["overflow"]):
                    stat["skipped (more than 64 roots)"] += 1
                    continue
                p2 = Fraction(int(r["racc2"]), S)
                sc = Fraction(int(r["sacc"]), n - 1)
                if q == 0:
                    pr = Fraction(int(r["racc"]), S) * p2 ** (R - 1) * sc ** rr
                else:
                    tot = int(r["lnot"]) * sc ** rr
                    if r["roots"] != "-":
                        for item in r["roots"].split(","):
                            g, cnt, acc = item.split(":")
                            tot += int(cnt) * Fraction(int(acc), n - 1) ** fewer
                    pr = p2 ** (R - 1) * tot / S
                stat["plans counted"] += 1
                stat["with non-zero probability"] += pr > 0
                stat["with learning"] += q != 0
                if e < k:
                    bad.append(("exponent below k", n, flags, line[:200]))
                ratio = pr * 2 ** e
                if ratio > worst[0]:
                    worst = (ratio, (n, " ".join(flags), "a=" + r["a"], "e=%d" % e, "Pr=%s" % pr, r["sa"], r["ta"], "D=" + r["D"], "R=%d r=%d" % (R, rr)))
                if ratio > 1:
                    bad.append(("Pr > 2^-e", n, "%s %s count %d" % (BIN, " ".join(flags), n), "e=%d Pr=%s" % (e, pr), line[:300]))
    out = ["odd composite non-squares in [9, %d): %d; every admissible base, option sets %d x targets 1,2,3,5,8 (with --no-fallback)" % (LIMIT, len(ns), len(SETS)),
           "result: %s" % dict(stat), "largest Pr * 2^e: %s = %.6f at %s" % (worst[0], float(worst[0]), worst[1]),
           "wall %.1fs" % (time.time() - t0), "violations: %d" % len(bad)] + ["  " + repr(b) for b in bad[:40]]
    text = "\n".join(out) + "\n"
    open(os.path.join(HERE, "logs", "count_lowk.log"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
