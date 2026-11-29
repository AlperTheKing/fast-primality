#!/usr/bin/env python3
"""
Exact ring-round acceptance counts of the PROGRAM (target/a4v2 count, unmodified binary)
against the exact value that the notes give, with Lemma C at anchors of partial order:

    racc == 1/2 * |H| * D2^(1-w) * prod_{odd full anchors q^kap} q^(kap(1-w))
                              * prod_{odd partial anchors}  A_q / |S_q|
            if v_2(|H_i|) = v_2(n^2-1) for every i, and 0 otherwise        (PROOF.md, remark after
    Lemma 3; PROOF-v2.md Lemma 3' and Lemma C),  D2 = the 2-part of the ring credit D.

|H| is the program's own count `frob` (units with z^n = conj z) and is also recomputed from
the factorisation.  The search looks for plans with a TORUS anchor of partial order ("~" in ta),
which ref/logs/counts_*.txt report as never counted ("torus_lifted plans 0").

usage: prog_ring_conformance.py NMAX TMAX [MAXCOUNT]      (env JOBS, default 4)
  candidates: odd composite non-square n < NMAX with 2^s | p_i-1 for all i and an odd q,
  q^2 | n+1, q | p_i +- 1 for all i;  probes: -J -t T for T = 1..TMAX, every base.
  With env PLANS="n:t:a,..." no probe is made and exactly these plans (-J -t t -a a) are counted.
"""
import os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from math import gcd, isqrt

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
BASE = ["--no-trial", "--no-fallback", "-k", "12"]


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


def legendre(c, p):
    return 1 if pow(c % p, (p - 1) // 2, p) == 1 else -1


def parse(line):
    rec = {}
    head, sep, why = line.partition(" why=")
    for tok in head.split():
        key, _, val = tok.partition("=")
        rec[key] = val
    return rec


def anchors_of(s):
    if s == "-":
        return []
    body = s.split("+")[0]
    out = []
    for tok in body.split("."):
        q, _, rest = tok.partition("^")
        kap, _, gap = rest.partition("~")
        out.append((int(q), int(kap), int(gap) if gap else 0))
    return out


def predict(rec, fac):
    n, c = int(rec["n"]), int(rec["c"])
    w = len(fac)
    chi = [legendre(c, p) for p, _ in fac]
    Hloc = [gcd(n - p, p * p - 1) if x < 0 else gcd(n * n - 1, p - 1) for (p, _), x in zip(fac, chi)]
    H = 1
    for h in Hloc:
        H *= h
    notes = []
    sa, ta = anchors_of(rec["sa"]), anchors_of(rec["ta"])
    num, den = H, 2
    s = vq(n - 1, 2)
    if rec["J2"] == "1":
        d2 = 2 ** (s + 1)
    elif any(q == 2 for q, _, _ in ta):
        d2 = 2 ** [k for q, k, _ in ta if q == 2][0]
    else:
        d2 = 2 ** [k for q, k, _ in sa if q == 2][0]
    den *= d2 ** (w - 1)
    hmax = {"s": -1, "t": -1}
    for side, lst, m in (("s", sa, n - 1), ("t", ta, n + 1)):
        for q, kap, gap in lst:
            if q == 2:
                continue
            v = vq(m, q)
            orders = [(p - 1) if side == "s" else (p - x) for (p, _), x in zip(fac, chi)]
            if gap == 0:
                den *= q ** (kap * (w - 1))
                if any(vq(o, q) < v for o in orders):
                    notes.append("full anchor at %d (%s) but q^v does not divide every local order" % (q, side))
            else:
                j = kap
                if j + gap != v:
                    notes.append("partial anchor at %d: j + gap != v" % q)
                bi = [min(v, vq(o, q)) for o in orders]
                b = min(bi)
                if j > b:
                    notes.append("partial anchor at %d (%s): j above min b_i" % (q, side))
                    continue
                A = q ** j + (q ** j - q ** (j - 1)) * sum(q ** (w * l) for l in range(1, b - j + 1))
                num *= A
                den *= q ** sum(bi)
                hmax[side] = max(hmax[side], b - j)
    v2 = vq(n * n - 1, 2)
    possible = all(vq(h, 2) == v2 for h in Hloc)
    if not possible:
        return 0, H, hmax, notes
    if num % den:
        notes.append("prediction not an integer: %d/%d" % (num, den))
    return num // den, H, hmax, notes


def probe(task):
    n, t = task
    cmd = [BIN] + BASE + ["-J", "-t", str(t), "--probe", "--all-bases", "count", str(n)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    res = []
    if out.returncode:
        return n, t, None
    for line in out.stdout.splitlines():
        if " verdict=" in line:
            continue
        rec = parse(line)
        res.append((rec["a"], rec["sa"], rec["ta"]))
    return n, t, res


def count(task):
    n, t, a = task
    cmd = [BIN] + BASE + ["-J", "-t", str(t), "-a", a, "count", str(n)]
    out = subprocess.run(cmd, capture_output=True, text=True)
    return task, out.stdout.strip() if not out.returncode else None


def main():
    nmax, tmax = int(sys.argv[1]), int(sys.argv[2])
    maxcount = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    jobs = int(os.environ.get("JOBS", "4"))
    facs = {}
    for n in range(9, nmax if not os.environ.get("PLANS") else 0, 2):
        fac = factor(n)
        if (len(fac) == 1 and fac[0][1] == 1) or isqrt(n) ** 2 == n:
            continue
        s = vq(n - 1, 2)
        if any((p - 1) % 2 ** s for p, _ in fac):
            continue
        ok = False
        for q, v in factor(n + 1):
            if q == 2 or v < 2:
                continue
            if all((p - 1) % q == 0 or (p + 1) % q == 0 for p, _ in fac):
                ok = True
        if ok:
            facs[n] = fac
    print("candidate moduli below %d: %d;  fixed ring elements t = 1..%d" % (nmax, len(facs), tmax))
    plans = {}      # (n, sa, ta) -> (t, a)
    nplans = 0
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for n, t, res in ex.map(probe, [(n, t) for n in sorted(facs) for t in range(1, tmax + 1)], chunksize=16):
            if res is None:
                print("PROBE FAILED", n, t)
                continue
            for a, sa, ta in res:
                nplans += 1
                if "~" in ta or "~" in sa:
                    plans.setdefault((n, sa, ta), (t, a))
    tl = sorted(k for k in plans if "~" in k[2])
    sl = sorted(k for k in plans if "~" not in k[2])
    print("plans reaching the random rounds: %d;  distinct (n, sa, ta) with a torus anchor of partial order: %d;"
          "  with only scalar ones: %d" % (nplans, len(tl), len(sl)))
    for k in tl:
        print("torus-partial plan: n=%d sa=%s ta=%s (t=%d a=%s)" % (k[0], k[1], k[2], plans[k][0], plans[k][1]))
    chosen = tl[:maxcount] + sl[:maxcount // 3]
    bad = 0
    stats = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        work = [(k[0], plans[k][0], plans[k][1]) for k in chosen]
        if os.environ.get("PLANS"):
            # explicit plans "n:t:a,n:t:a,..." (found by an earlier probe): count exactly these
            work = [(int(x.split(":")[0]), int(x.split(":")[1]), x.split(":")[2]) for x in os.environ["PLANS"].split(",")]
            for n, _, _ in work:
                facs[n] = factor(n)
        for task, line in ex.map(count, work, chunksize=1):
            if not line or " verdict=" in line:
                print("COUNT FAILED", task, line)
                bad += 1
                continue
            rec = parse(line)
            n = int(rec["n"])
            fac = facs[n]
            w, Om = len(fac), sum(e for _, e in fac)
            pred, H, hmax, notes = predict(rec, fac)
            racc, racc2, frob, D = int(rec["racc"]), int(rec["racc2"]), int(rec["frob"]), int(rec["D"])
            S = int(rec["neg"]) + int(rec["zero"])
            if frob != H:
                notes.append("frob=%d but |H| from the factorisation is %d" % (frob, H))
            if racc != pred:
                notes.append("racc=%d but the exact value is %d" % (racc, pred))
            if racc2 != racc:
                notes.append("racc2 != racc")
            if 2 * racc * D ** (w - 1) > frob:
                notes.append("racc above |H| D^(1-w) / 2")
            if racc * D ** (Om - 1) > S:
                notes.append("racc above |S| D^(1-Om)")
            kind = ("torus~" if "~" in rec["ta"] else "scalar~") + (" racc>0" if racc else " racc=0")
            stats[kind] = stats.get(kind, 0) + 1
            for x in notes:
                bad += 1
                print("VIOLATION n=%d a=%s t=%s sa=%s ta=%s: %s" % (n, rec["a"], rec["t"], rec["sa"], rec["ta"], x))
            print("ok " if not notes else "BAD", "n=%d fac=%s c=%s a=%s t=%s sa=%s ta=%s D=%d J2=%s |H|=%d racc=%d exact=%d b-j: scalar %d torus %d"
                  % (n, fac, rec["c"], rec["a"], rec["t"], rec["sa"], rec["ta"], D, rec["J2"], frob, racc, pred, hmax["s"], hmax["t"]))
    print("counted: %s" % ", ".join("%s: %d" % kv for kv in sorted(stats.items())))
    print("violations: %d" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
