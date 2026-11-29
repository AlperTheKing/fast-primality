#!/usr/bin/env python3
"""Exact check of the error bound of a4v2 on small moduli.

For every odd composite non-square n in a range, every admissible fixed base a and a
list of option sets, `a4v2 count` runs the deterministic part of the test and then, in
place of the random rounds, puts EVERY scalar base and EVERY ring element through the
acceptance code of the program.  This script reads the counts and checks, with exact
rational arithmetic and the factorization of n (w distinct primes, Om with multiplicity):

  scalar round      accepted * d^(Om-1) <= n-1                  (Lemma 2 / Lemma 2')
                    accepted * d^(w-1)  == |L|  without anchors of partial order,
                                        <= |L|  with them
  ring round        accepted * D^(Om-1) <= |S|                  (Lemma 3 / 3', second bound)
                    2 * accepted * D^(w-1) <= |H|               (first bound, before Lemma 4)
  learning          the first ring round accepts the same elements as a later one; the
                    accepted elements split into "root learnt", "no root", "reject", and
                    with a learnt root the scalar round satisfies Lemma 2 for d*q
  the whole test    Pr[probable prime] <= 2^-e for the printed exponent e, where the
                    probability is computed exactly from the counts

Meaning of the counters: units = units of R, neg = units whose norm has Jacobi symbol -1,
zero = nonzero non-units, frob = units with z^n = conj(z) (the group H), racc / racc2 =
elements accepted by the first / by a later ring round, sacc = scalar bases accepted;
roots = g:c:s for every learnt root g: c first-round witnesses give it, and s scalar bases
pass with the extra anchor (s = n-1 when no scalar round is left).

A first pass (`--probe`) lists the plans that reach the random rounds; all of them are
counted for moduli below FULL (default 600), and above it the smallest moduli that use
each refinement (anchor of partial order, doubled 2-part, learning, torus anchors, trace
ladder, ring chain first; "learnable": a root can be learnt because q divides p-1 for every
prime p of n), PER (default 150) plans per refinement, or only the refinements named in ONLY.

usage: check_counts.py LOW HIGH [K ...]      (default K: 12 24; env FULL, PER, JOBS)
"""
import os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "target", "a4v2")
CONFIGS = [
    ("default", []),
    ("-S", ["-S"]),
    ("-J", ["-J"]),
    ("-P", ["-P"]),
    ("-P -J", ["-P", "-J"]),
    ("-J --no-ladder", ["-J", "--no-ladder"]),
    ("-J -t 3", ["-J", "-t", "3"]),
    ("-J -t 7", ["-J", "-t", "7"]),
    ("--no-lift", ["--no-lift"]),
    ("--no-dyadic", ["--no-dyadic"]),
    ("--no-learn", ["--no-learn"]),
    ("--force-dyadic", ["--force-dyadic"]),
    ("-S --force-dyadic", ["-S", "--force-dyadic"]),
    ("-J -t 2", ["-J", "-t", "2"]),
    ("-J -t 4", ["-J", "-t", "4"]),
    ("-J -t 5", ["-J", "-t", "5"]),
    ("-P -J -t 3", ["-P", "-J", "-t", "3"]),
]


def factor(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def parse(line):
    rec = {}
    head, sep, why = line.partition(" why=")
    for tok in head.split():
        key, _, val = tok.partition("=")
        rec[key] = val
    if sep:
        rec["why"] = why
    return rec


def check(rec, fac):
    """violations of one counted line, and the exact probability of acceptance"""
    n = int(rec["n"])
    w, Om = len(fac), sum(e for _, e in fac)
    D, dm, em = int(rec["D"]), int(rec["dm"]), int(rec["em"])
    dp, ep = int(rec["dp"]), int(rec["ep"])
    R, r, fewer, q, e = (int(rec[x]) for x in ("ring", "scalar", "fewer", "q", "exponent"))
    neg, zero, frob, units = (int(rec[x]) for x in ("neg", "zero", "frob", "units"))
    racc, racc2, sacc = int(rec["racc"]), int(rec["racc2"]), int(rec["sacc"])
    lacq, lnot, lrej = int(rec["lacq"]), int(rec["lnot"]), int(rec["lrej"])
    S = neg + zero
    V = []
    if (n - 1) % em or em % dm:
        V.append("dm | em | n-1 fails")
    if (n + 1) % ep or ep % dp:
        V.append("dp | ep | n+1 fails")
    if (n * n - 1) % D:
        V.append("D does not divide n^2-1")
    if units + zero != n * n - 1:
        V.append("units + nonunits != n^2-1")
    if int(rec["overflow"]):
        V.append("more distinct learnt roots than the table of the counter holds")
    # scalar round
    L = 1
    for p, _ in fac:
        L *= gcd(n - 1, p - 1)
    if sacc * dm ** (Om - 1) > n - 1:
        V.append("scalar round above d^(1-Om)")
    lifted = "~" in rec["sa"]
    if lifted and sacc * dm ** (w - 1) > L:
        V.append("scalar round above |L| d^(1-w)")
    if not lifted and sacc * dm ** (w - 1) != L:
        V.append("scalar round differs from |L| d^(1-w)")
    # ring round
    if racc != racc2:
        V.append("first ring round and later ring rounds accept different numbers")
    if racc * D ** (Om - 1) > S:
        V.append("ring round above D^(1-Om)")
    if 2 * racc * D ** (w - 1) > frob:
        V.append("ring round above |H| D^(1-w) / 2")
    # the whole test
    if q == 0:
        P = Fraction(racc, S) ** R * Fraction(sacc, n - 1) ** r
        if lacq or lnot or lrej or rec["roots"] != "-":
            V.append("learning counters without learning")
    else:
        if lacq + lnot + lrej != racc:
            V.append("learning classes do not add up")
        later = Fraction(racc2, S) ** (R - 1)
        P = Fraction(lnot, S) * later * Fraction(sacc, n - 1) ** r
        total = 0
        if rec["roots"] != "-":
            for item in rec["roots"].split(","):
                g, cnt, acc = (int(x) for x in item.split(":"))
                total += cnt
                # the learnt element must be an anchor at q: order q modulo every prime of n
                if pow(g, q, n) != 1 or gcd(g - 1, n) != 1 or (n - 1) % q:
                    V.append("learnt root is not an anchor")
                if acc * (dm * q) ** (Om - 1) > n - 1:
                    V.append("scalar round with the learnt root above (dq)^(1-Om)")
                P += Fraction(cnt, S) * later * Fraction(acc, n - 1) ** fewer
        if total != lacq:
            V.append("learnt roots do not add up")
    if P * 2 ** e > 1:
        V.append("probability above 2^-e")
    return V, P


SIG = ("n", "a", "c", "t", "chain", "ladder", "sa", "ta", "D", "dm", "em", "dp", "ep", "J2", "ring", "scalar", "q", "fewer", "exponent")
FEATURES = ("lifted", "doubled", "learning", "learnable", "torus", "torus_lifted", "ladder", "joint_chain")
BASE = ["--no-trial", "--no-fallback", "-B", "64"]


FULL = int(os.environ.get("FULL", "600"))  # below this modulus every base is probed and every plan is counted


def features(rec, fac):
    f = set()
    if "~" in rec["sa"] or "~" in rec["ta"]:
        f.add("lifted")
    if "~" in rec["ta"]:
        f.add("torus_lifted")
    # a root at q can only be learnt if q divides p-1 for every prime p of n
    if rec["q"] != "0" and all((p - 1) % int(rec["q"]) == 0 for p, _ in fac):
        f.add("learnable")
    if rec["J2"] == "1":
        f.add("doubled")
    if rec["q"] != "0":
        f.add("learning")
    if rec["ta"] != "-":
        f.add("torus")
    if rec["ladder"] == "1":
        f.add("ladder")
    if rec["chain"] == "1":
        f.add("joint_chain")
    return f


# Plans that the option sets above do not reach, found by the independent reviewers:
# torus anchors of partial order need other
# fixed ring elements t + X, and an anchor of partial order with two missing powers
# (b - j = 2 in Lemma C) needs every prime of n to be 1 modulo 27, first for 17767 = 109 * 163.
SPECIAL = [
    (125, 57, ["-J", "-t", "37"]), (485, 22, ["-J", "-t", "8"]), (611, 610, ["-J", "-t", "33"]),
    (1469, 437, ["-J", "-t", "10"]), (2231, 2230, ["-J", "-t", "21"]), (3725, 193, ["-J", "-t", "21"]),
    (3977, 2586, ["-J", "-t", "14"]), (2627, 2626, ["-J", "-t", "168"]), (3869, 1560, ["-J", "-t", "573"]),
    (17767, 1572, []),
]


def special(task):
    n, a, opts = task
    cmd = [BIN] + BASE + ["-k", "12"] + opts + ["-a", str(a), "count", str(n)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    return n, a, opts, out.stdout.strip() if not out.returncode else None


def probe(task):
    n, name, opts, k = task
    limit = [] if n < FULL else ["--base-limit", os.environ.get("AMAX", "300")]
    cmd = [BIN] + BASE + ["-k", str(k)] + opts + limit + ["--probe", "--all-bases", "count", str(n)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    if out.returncode:
        return n, name, opts, k, None, out.stderr.strip()
    return n, name, opts, k, out.stdout.splitlines(), ""


def count(task):
    sig, opts, k = task
    cmd = [BIN] + BASE + ["-k", str(k)] + opts + ["-a", sig[1], "count", sig[0]]
    out = subprocess.run(cmd, capture_output=True, text=True)
    return sig, out.stdout.strip() if not out.returncode else None


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    full = FULL
    per_feature = int(os.environ.get("PER", "150"))  # above it: this many plans per refinement, smallest moduli first
    ks = [int(x) for x in sys.argv[3:]] or [12, 24]
    jobs = int(os.environ.get("JOBS", "8"))
    tasks, facs = [], {}
    for n in range(lo | 1, hi, 2):
        fac = factor(n)
        if (len(fac) == 1 and fac[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        facs[n] = fac
        for name, opts in CONFIGS:
            for k in ks:
                tasks.append((n, name, opts, k))
    viol, reasons, plans, bases = [], {}, {}, 0
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for n, name, opts, k, lines, err in ex.map(probe, tasks, chunksize=16):
            if lines is None:
                viol.append((n, name, k, "", "program failed: " + err))
                continue
            seen = {}
            for line in lines:
                rec = parse(line)
                bases += 1
                if "verdict" in rec:
                    key = rec["verdict"] + ": " + rec.get("why", "")
                    reasons[key] = reasons.get(key, 0) + 1
                    if rec["verdict"] not in ("composite", "fallback", "skipped"):
                        viol.append((n, name, k, rec.get("a", ""), "unexpected verdict " + rec["verdict"]))
                    continue
                sig = tuple(rec[x] for x in SIG)
                shape = sig[2:]  # the plan without the base
                seen[shape] = seen.get(shape, 0) + 1
                if n >= full and seen[shape] > 2:
                    continue  # two bases per plan above the complete range
                plans.setdefault(sig, (features(rec, facs[n]), opts, k, set()))[3].add(name)
    # selection: everything below `full`; above it the smallest moduli of every refinement
    chosen = {}
    only = os.environ.get("ONLY")  # above FULL: count only plans with one of these refinements
    budget = {f: (per_feature if not only or f in only.split(",") else 0) for f in FEATURES}
    for sig in sorted(plans, key=lambda s: (int(s[0]), int(s[1]))):
        feats = plans[sig][0]
        if int(sig[0]) < full:
            chosen[sig] = plans[sig]
        elif any(budget[f] > 0 for f in feats):
            chosen[sig] = plans[sig]
            for f in feats:
                budget[f] -= 1
    if os.environ.get("PROBE_ONLY"):
        # where do the refinements occur?  (no counting)
        edges = [0, 600, 1000, 1500, 2000, 3000, 4000, 6000, 10 ** 9]
        print("plans by modulus range: " + " ".join(FEATURES))
        for lo_, hi_ in zip(edges, edges[1:]):
            row = [sum(1 for s_ in plans if lo_ <= int(s_[0]) < hi_ and f in plans[s_][0]) for f in FEATURES]
            if any(row):
                print("  [%d, %d): %s  (all plans %d)" % (lo_, hi_, row, sum(1 for s_ in plans if lo_ <= int(s_[0]) < hi_)))
        print("chosen for counting: %d plans, sum of n^2 = %.3g" % (len(chosen), sum(int(s_[0]) ** 2 for s_ in chosen)))
        return 0
    stats = dict(plans=0, ring_nonempty=0, learnt=0)
    by = {f: dict(plans=0, ring_nonempty=0) for f in FEATURES + ("none",)}
    tight = dict(scalar=(Fraction(0), None), ring_Om=(Fraction(0), None), ring_w=(Fraction(0), None), total=(Fraction(0), None))
    os.makedirs(os.path.join(HERE, "..", "target"), exist_ok=True)
    raw = open(os.path.join(HERE, "..", "target", "counts_%d_%d.raw.txt" % (lo, hi)), "w")
    def absorb(line, rec, n, a, feats, names, k):
        raw.write(line + "\n")
        fac = facs[n]
        w, Om = len(fac), sum(e for _, e in fac)
        V, P = check(rec, fac)
        for v in V:
            viol.append((n, names, k, a, v + " :: " + line))
        racc, sacc = int(rec["racc"]), int(rec["sacc"])
        S = int(rec["neg"]) + int(rec["zero"])
        D, dm = int(rec["D"]), int(rec["dm"])
        stats["plans"] += 1
        stats["ring_nonempty"] += racc > 0
        stats["learnt"] += int(rec["lacq"]) > 0
        for f in (feats or {"none"}):
            by[f]["plans"] += 1
            by[f]["ring_nonempty"] += racc > 0
        for key, val in (("scalar", Fraction(sacc * dm ** (Om - 1), n - 1)), ("ring_Om", Fraction(racc * D ** (Om - 1), S)),
                         ("ring_w", Fraction(2 * racc * D ** (w - 1), max(1, int(rec["frob"])))),
                         ("total", P * 2 ** int(rec["exponent"]))):
            if val > tight[key][0]:
                tight[key] = (val, (n, fac, a, rec["sa"], rec["ta"], "D=" + rec["D"], "J2=" + rec["J2"], "q=" + rec["q"]))

    with ProcessPoolExecutor(max_workers=jobs) as ex:
        work = [(sig, chosen[sig][1], chosen[sig][2]) for sig in sorted(chosen, key=lambda s: -int(s[0]))]
        for sig, line in ex.map(count, work, chunksize=1):
            if not line:
                viol.append((sig[0], "", "", sig[1], "count failed"))
                continue
            rec = parse(line)
            if "verdict" in rec or tuple(rec[x] for x in SIG) != sig:
                viol.append((sig[0], "", "", sig[1], "count disagrees with the probe :: " + line))
                continue
            absorb(line, rec, int(sig[0]), sig[1], chosen[sig][0], sorted(chosen[sig][3]), chosen[sig][2])
    nspecial = 0
    if os.environ.get("SPECIAL", "1") != "0":
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            for n, a, opts, line in ex.map(special, SPECIAL, chunksize=1):
                rec = parse(line) if line else {"verdict": "failed"}
                if "verdict" in rec:
                    viol.append((n, opts, 12, a, "special plan did not reach the random rounds :: " + str(line)))
                    continue
                facs.setdefault(n, factor(n))
                nspecial += 1
                absorb(line, rec, n, str(a), features(rec, facs[n]), ["special " + " ".join(opts)], 12)
    raw.close()
    print("moduli: %d odd composite non-squares in [%d, %d); option sets %d; targets %s" % (len(facs), lo, hi, len(CONFIGS), ks))
    print("probe: %d (modulus, base, options, target) cases, %d distinct plans reach the random rounds" % (bases, len(plans)))
    print("counted: %d plans (all below %d; above it at most %d per refinement, two bases per plan; %d special plans)"
          % (stats["plans"], full, per_feature, nspecial))
    print("  with a non-empty set of accepted ring elements: %d;  with a learnt root: %d" % (stats["ring_nonempty"], stats["learnt"]))
    for f in FEATURES + ("none",):
        print("  %-12s plans %6d   ring acceptance non-empty %6d" % (f, by[f]["plans"], by[f]["ring_nonempty"]))
    for key, label in (("scalar", "scalar round: accepted * d^(Om-1) / (n-1)"), ("ring_Om", "ring round: accepted * D^(Om-1) / |S|"),
                       ("ring_w", "ring round: 2 * accepted * D^(w-1) / |H|"), ("total", "whole test: Pr * 2^e")):
        print("largest %-44s %-12s = %.6f  at %s" % (label, tight[key][0], float(tight[key][0]), tight[key][1]))
    print("exits before the random rounds (all bases, all option sets):")
    for key in sorted(reasons, key=reasons.get, reverse=True):
        print("  %9d  %s" % (reasons[key], key))
    print("violations: %d" % len(viol))
    for v in viol[:40]:
        print("  VIOLATION", v)
    return 1 if viol else 0


if __name__ == "__main__":
    sys.exit(main())
