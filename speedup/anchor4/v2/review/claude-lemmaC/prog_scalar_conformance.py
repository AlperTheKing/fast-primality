#!/usr/bin/env python3
"""
Exact scalar-round acceptance counts of the PROGRAM against Lemma C (not only the bound).

build/a4v2_scalarcount is a4v2.c with one changed line: with A4_SCALAR_ONLY set, the
command "count" enumerates every scalar base through scalar_accept (the program's own
acceptance code, including lifted_scalar) and skips the n^2 ring elements.  That makes
moduli up to 2^24 affordable, so plans whose anchors of partial order leave room for
two or more extra powers (b - j >= 2, impossible below n = 17767) can be counted.

For every selected modulus, `--probe --all-bases count n` lists the plans; plans with an
anchor of partial order ("~" in sa) are counted and compared with

    sacc == |L| * prod_{full anchors q^kap} q^(kap(1-w)) * prod_{partial anchors} A_q/|S_q|

where A_q = q^j + phi(q^j) sum_{l=1}^{b-j} q^(w l), |S_q| = q^(sum b_i), b_i = min(v, v_q(p_i - 1)).

usage: prog_scalar_conformance.py LOW HIGH [MAXPLANS]     (env JOBS, default 4)
selection of moduli in [LOW, HIGH): all below 6000; above, those with an odd q, q^2 | n-1,
for which min_i b_i >= 2 or the b_i differ.  With env LIST=file the moduli are read from the file.
With env PRIMES=1 the moduli are the primes in [LOW, HIGH) with an odd q, q^2 | n-1; the predicted
count is then n-1 (a prime must never be rejected by a scalar round).
"""
import os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "build", "a4v2_scalarcount")
ENV = dict(os.environ, A4_SCALAR_ONLY="1")
OPTSETS = [["-k", "12"], ["-k", "40"], ["-k", "12", "-S"], ["-k", "40", "-S"]]
BASE = ["--no-trial", "--no-fallback"]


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


def vq(m, q):
    k = 0
    while m % q == 0:
        m //= q
        k += 1
    return k


def parse(line):
    rec = {}
    head, sep, why = line.partition(" why=")
    for tok in head.split():
        key, _, val = tok.partition("=")
        rec[key] = val
    return rec


def anchors_of(sa):
    """'2^3.3^1~2.7^1+J2' -> [(q, kap, gap)], flags"""
    body, _, flags = sa.partition("+")
    out = []
    for tok in body.split("."):
        q, _, rest = tok.partition("^")
        kap, _, gap = rest.partition("~")
        out.append((int(q), int(kap), int(gap) if gap else 0))
    return out, flags


def predict(n, fac, sa):
    """exact count predicted by Lemma 2 (full anchors) and Lemma C (partial ones); also max b-j"""
    w = len(fac)
    L = 1
    for p, _ in fac:
        L *= gcd(n - 1, p - 1)
    num, den = L, 1
    hmax = -1
    problems = []
    anchors, _ = anchors_of(sa)
    for q, kap, gap in anchors:
        v = vq(n - 1, q)
        if gap == 0:
            if any(vq(p - 1, q) < v for p, _ in fac):
                problems.append("full anchor at %d but q^v does not divide every p-1" % q)
            den *= q ** (kap * (w - 1))
        else:
            j = kap
            if j + gap != v:
                problems.append("partial anchor at %d: j + gap = %d != v = %d" % (q, j + gap, v))
            bi = [min(v, vq(p - 1, q)) for p, _ in fac]
            b = min(bi)
            if j > b:
                problems.append("partial anchor at %d: j = %d above min b_i = %d" % (q, j, b))
                continue
            A = q ** j + (q ** j - q ** (j - 1)) * sum(q ** (w * l) for l in range(1, b - j + 1))
            num *= A
            den *= q ** sum(bi)
            hmax = max(hmax, b - j)
    if num % den:
        problems.append("prediction not an integer")
    return num // den, hmax, problems


def probe(n):
    lines = []
    for opts in OPTSETS:
        cmd = [BIN] + BASE + opts + ["--probe", "--all-bases", "count", str(n)]
        out = subprocess.run(cmd, capture_output=True, text=True, env=ENV)
        if out.returncode:
            return n, None
        for line in out.stdout.splitlines():
            if " verdict=" in line:
                continue
            rec = parse(line)
            if "~" in rec.get("sa", ""):
                lines.append((rec["a"], rec["sa"], tuple(opts)))
    return n, lines


def count(task):
    n, a, opts = task
    cmd = [BIN] + BASE + list(opts) + ["-a", a, "count", str(n)]
    out = subprocess.run(cmd, capture_output=True, text=True, env=ENV)
    return task, out.stdout.strip() if not out.returncode else None


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    maxplans = int(sys.argv[3]) if len(sys.argv) > 3 else 400
    jobs = int(os.environ.get("JOBS", "4"))
    facs = {}
    listed = None
    if os.environ.get("LIST"):
        # explicit moduli (one per line), all of them kept
        listed = sorted({int(x) for x in open(os.environ["LIST"]).read().split()})
    primes_mode = bool(os.environ.get("PRIMES"))
    for n in (listed if listed is not None else range(lo | 1, hi, 2)):
        fac = factor(n)
        if primes_mode:
            # PRIMES=1: the primes with an odd q, q^2 | n-1 (every base must pass: predicted count n-1)
            if len(fac) == 1 and fac[0][1] == 1 and any(q > 2 and v >= 2 for q, v in factor(n - 1)):
                facs[n] = fac
            continue
        if (len(fac) == 1 and fac[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        keep = n < 6000 or listed is not None
        if not keep:
            for q, v in factor(n - 1):
                if q == 2 or v < 2 or any((p - 1) % q for p, _ in fac):
                    continue
                bi = [min(v, vq(p - 1, q)) for p, _ in fac]
                if min(bi) >= 2 or len(set(bi)) > 1:
                    keep = True
        if keep:
            facs[n] = fac
    print("moduli selected in [%d, %d): %d" % (lo, hi, len(facs)))
    plans = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for n, lines in ex.map(probe, sorted(facs), chunksize=8):
            if lines is None:
                print("PROBE FAILED n=%d" % n)
                continue
            for a, sa, opts in lines:
                plans.setdefault((n, sa), (a, opts))   # one base per (modulus, anchor string)
    # order: largest room for extra powers first, then small moduli
    ranked = []
    for (n, sa), (a, opts) in plans.items():
        _, hmax, _ = predict(n, facs[n], sa)
        ranked.append((-hmax, n, sa, a, opts))
    ranked.sort()
    by_h = {}
    chosen = []
    for negh, n, sa, a, opts in ranked:
        h = -negh
        cap = maxplans if h >= 2 else maxplans // 2
        if by_h.get(h, 0) >= cap:
            continue
        by_h[h] = by_h.get(h, 0) + 1
        chosen.append((n, sa, a, opts))
    print("plans with an anchor of partial order: %d distinct (modulus, sa); counted: %d" % (len(plans), len(chosen)))
    bad = 0
    done = {}
    eq_bound = 0
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        work = [(n, a, opts) for n, sa, a, opts in chosen]
        want = {(n, a, opts): sa for n, sa, a, opts in chosen}
        for task, line in ex.map(count, work, chunksize=2):
            n, a, opts = task
            if not line or " verdict=" in line:
                print("COUNT FAILED", task, line)
                bad += 1
                continue
            rec = parse(line)
            sa = rec["sa"]
            if sa != want[task]:
                print("PLAN CHANGED between probe and count", task, sa, want[task])
                bad += 1
                continue
            fac = facs[n]
            w, Om = len(fac), sum(e for _, e in fac)
            pred, hmax, problems = predict(n, fac, sa)
            sacc, dm = int(rec["sacc"]), int(rec["dm"])
            anchors, _ = anchors_of(sa)
            d = 1
            for q, kap, gap in anchors:
                d *= q ** kap
            if d != dm:
                problems.append("dm=%d is not the product of the tested orders %d" % (dm, d))
            if sacc != pred:
                problems.append("sacc=%d but Lemma C predicts %d" % (sacc, pred))
            L = 1
            for p, _ in fac:
                L *= gcd(n - 1, p - 1)
            if sacc * dm ** (w - 1) > L:
                problems.append("sacc above |L| d^(1-w)")
            if sacc * dm ** (Om - 1) > n - 1:
                problems.append("sacc above (n-1) d^(1-Om)")
            if sacc * dm ** (w - 1) == L:
                eq_bound += 1
            done[hmax] = done.get(hmax, 0) + 1
            for pr in problems:
                bad += 1
                print("VIOLATION n=%d a=%s opts=%s sa=%s: %s" % (n, a, " ".join(opts), sa, pr))
            print("ok " if not problems else "BAD", "n=%d fac=%s a=%s sa=%s dm=%d sacc=%d predicted=%d max(b-j)=%d" % (n, fac, a, sa, dm, sacc, pred, hmax))
    print("counted plans by max(b-j) over their partial anchors: %s" % " ".join("%d:%d" % kv for kv in sorted(done.items())))
    print("plans with sacc * d^(w-1) == |L| (bound of Lemma 2' attained on L): %d" % eq_bound)
    print("violations: %d" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
