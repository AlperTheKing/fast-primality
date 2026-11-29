#!/usr/bin/env python3
"""list_check.py -- the acceptance code of a4v2 against recount.py on moduli that are too
large for a complete enumeration of R (n up to 2^24), element by element.

Why: with -B 64 and n < 16000 every anchor in the exhaustive counts is at a prime q <= 13,
so the digit search of the membership test is always the plain table (q <= 48).  Anchors at
q > 48 use a hashed baby-step table (a4v2.c, s_digit / t_digit), and condition 3+ never
meets an anchor of partial order below n = 18721.  Here

  * H = {units z : z^n = conj z} is computed from H mod p^e for every prime power of n
    (complete enumeration of R/p^e, exponent n) and the Chinese remainder theorem;
  * build/a4v2_list (a4v2.c with the enumeration loop of `count` reading its elements from
    a file, nothing else changed) puts every element of H and some thousand other elements
    through ring_accept, and EVERY scalar base through scalar_accept;
  * recount.py evaluates the same elements from the notes.  Compared: the fields of the
    printed line (units, neg, zero, frob on the list; racc, racc2; sacc over all bases;
    learning classes) and the two sets of accepted elements.

usage: list_check.py [--quick]
"""
import os, random, subprocess, sys, time
from math import gcd

import recount as rc

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
LISTBIN = os.path.join(HERE, "build", "a4v2_list")
LOGS = os.path.join(HERE, "logs")


def is_prime(m):
    if m < 2:
        return False
    d = 2
    while d * d <= m:
        if m % d == 0:
            return False
        d += 1
    return True


def local_H(m, c, n):
    """units z of (Z/m)[X]/(X^2 - c) with z^n = conj z, by enumeration (m = p^e)"""
    bits = bin(n)[3:]
    inL = [1 if (gcd(r, m) == 1 and pow(r, n - 1, m) == 1) else 0 for r in range(m)]
    sq = [x * x % m for x in range(m)]
    H = []
    for y in range(m):
        cy2 = c * sq[y] % m
        ny = (m - y) % m
        for x in [x for x, s in enumerate(sq) if inL[(s - cy2) % m]]:
            rx, ry = x, y
            for b in bits:
                rx, ry = (rx * rx + c * ry * ry) % m, (2 * rx * ry) % m
                if b == "1":
                    rx, ry = (rx * x + c * ry * y) % m, (rx * y + ry * x) % m
            if rx == x and ry == ny:
                H.append((x, y))
    return H


def global_H(n, c):
    mods, parts = [], []
    for p, e in rc.factor(n):
        m = p ** e
        mods.append(m)
        parts.append(local_H(m, c, n))
    H, M = parts[0], mods[0]
    for part, m in zip(parts[1:], mods[1:]):
        u = pow(M, -1, m)  # CRT: z = z1 + M * ((z2 - z1) / M mod m)
        H = [((x1 + M * ((x2 - x1) * u % m)), (y1 + M * ((y2 - y1) * u % m))) for x1, y1 in H for x2, y2 in part]
        M *= m
    return H, [len(part) for part in parts]


def scalar_bsgs_cases(q, B, want):
    """(n, a): n = p1 p2 < 2^24, both primes = 1 mod q, the chain with base a gives a full anchor at q"""
    out = []
    ps = [p for p in range(2 * q + 1, (1 << 24) // (2 * q + 1), 2 * q) if is_prime(p)]
    for i, p1 in enumerate(ps):
        for p2 in ps[i + 1:]:
            n = p1 * p2
            if n >= 1 << 24:
                break
            s = rc.val(n - 1, 2)
            if (p1 - 1) % (1 << s) or (p2 - 1) % (1 << s):
                continue
            for a in range(2, 400):
                if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
                    continue
                c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
                fc = rc.fixed_chains(n, a, c, 0, 0, rc.primes_upto(B))
                if not fc["problems"] and fc["sa"].get(q, {}).get("kind") in ("full", "partial"):
                    out.append((n, a))
                    break
            if len(out) >= want:
                return out
    return out


def torus_bsgs_cases(q, B, want):
    """(n, a, t): n = p1 p2 = 1 mod 4, q | p1 - 1 (split), q | p2 + 1 (inert), full torus anchor at q"""
    out = []
    lim = (1 << 24) // (2 * q - 1)
    P1 = [p for p in range(2 * q + 1, lim, 2 * q) if is_prime(p)]
    P2 = [p for p in range(2 * q - 1, lim, 2 * q) if is_prime(p)]
    for p2 in P2:
        for p1 in P1:
            n = p1 * p2
            if n >= 1 << 24:
                break
            if n % 4 != 1 or (n + 1) % q:
                continue
            s = rc.val(n - 1, 2)
            if (p1 - 1) % (1 << s) or (p2 - 1) % (1 << s):
                continue
            hit = None
            for a in range(2, 300):
                if rc.jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
                    continue
                c = 2 if n % 8 == 5 else a
                if rc.jacobi(c, p1) != 1 or rc.jacobi(c, p2) != -1:
                    continue
                for t in range(1, 1500):
                    fc = rc.fixed_chains(n, a, c, t, 2, rc.primes_upto(B))
                    if fc["problems"] or fc.get("jac_z0") != -1 or fc.get("ta_problems"):
                        continue
                    if fc["ta"].get(q, {}).get("kind") in ("full", "partial"):
                        hit = (n, a, t)
                        break
                if hit:
                    break
            if hit:
                out.append(hit)
                if len(out) >= want:
                    return out
    return out


def run(binary, B, k, opts, tail, env=None):
    cmd = [binary, "--no-trial", "--no-fallback", "-B", str(B), "-k", str(k)] + opts + tail
    e = dict(os.environ)
    e.update(env or {})
    out = subprocess.run(cmd, capture_output=True, text=True, env=e)
    return out.returncode, out.stdout.strip(), out.stderr.strip()


def check(label, n, B, k, opts, tail, need, extra=3000, seed=1, binary=None):
    """need: substring that the plan line must contain (the feature under test).
    binary: another build for both steps (build/a4v2_wide: forced bases up to 2^24)"""
    t0 = time.time()
    code, plan, err = run(binary or BIN, B, k, opts + ["--probe"], tail)
    if code or "verdict=" in plan or not plan:
        return "%-22s n=%d: no plan (%s %s)" % (label, n, plan[:90], err[:60]), None
    if need not in plan:
        return "%-22s n=%d: plan lacks %r: %s" % (label, n, need, " ".join(plan.split()[5:9])), None
    rec = rc.parse(plan)
    c = int(rec["c"])
    H, local = global_H(n, c)
    R = rc.Ring(n, c)
    rng = random.Random(seed)
    others = set()
    while len(others) < extra:
        z = (rng.randrange(n), rng.randrange(n))
        if z != (0, 0):
            others.add(z)
    f = rc.factor(n)
    for i in range(40):  # some nonzero non-units and some scalars and multiples of X
        p = f[i % len(f)][0]
        others.add((p * rng.randrange(1, n // p), p * rng.randrange(n // p)))
        others.add((rng.randrange(1, n), 0))
        others.add((0, rng.randrange(1, n)))
    Hset = set(H)
    listed = list(Hset | others)
    rng.shuffle(listed)
    units = neg = zero = 0
    Hl = []
    for z in listed:
        N = R.norm(z)
        if gcd(N, n) != 1:
            zero += 1
            continue
        units += 1
        j = rc.jacobi(N, n)
        neg += j == -1
        if z in Hset or R.pow(z, n) == R.conj(z):
            if z not in Hset:
                return "%-22s n=%d: an element outside the CRT set satisfies z^n = conj z" % (label, n), None
            Hl.append((z[0], z[1], j))
    tag = "%d_%s" % (n, label.replace(" ", "_").replace("/", "_"))
    lf, af = os.path.join(LOGS, "list_%s.txt" % tag), os.path.join(LOGS, "acc_%s.txt" % tag)
    with open(lf, "w") as fh:
        for x, y in listed:
            fh.write("%d %d\n" % (x, y))
    code, line, err = run(binary or LISTBIN, B, k, opts, tail, env=dict(A4_LIST=lf, A4_ACC=af))
    if code or " racc=" not in line:
        return "%-22s n=%d: list count failed (%s %s)" % (label, n, line[:80], err[:80]), None
    rec = rc.parse(line + " B=%d" % B)
    scan = dict(units=units, neg=neg, zero=zero, H=Hl, frob_nonunit=None, collect=[])
    res = rc.recount_line(rec, scan)
    theirs_later = set()
    theirs_first = set()
    for row in open(af):
        w = row.split()
        (theirs_later if w[0] == "L" else theirs_first).add((int(w[1]), int(w[2])))
    mine = set(scan["collect"])
    setdiff = len(mine ^ theirs_later) + (len(mine ^ theirs_first) if int(rec["q"]) else 0)
    os.remove(lf)
    ok = not res["diffs"] and not [x for x in res["notes"] if "INFO" not in x] and not setdiff
    msg = ("%-22s n=%d=%s B=%d k=%d %s %s | sa=%s ta=%s J2=%s q=%s | |H|=%d=%s listed=%d racc=%d sacc=%d lacq=%d | %s%s  (%.1fs)" % (
        label, n, "*".join("%d^%d" % pe if pe[1] > 1 else str(pe[0]) for pe in f), B, k, " ".join(opts), " ".join(tail[:-2]),
        rec["sa"], rec["ta"], rec["J2"], rec["q"], len(Hset), "*".join(map(str, local)), len(listed), res["racc"], res["sacc"], res["lacq"],
        "OK" if ok else "DIFFERENCE %s notes=%s accepted-set symmetric difference=%d" % (res["diffs"], res["notes"], setdiff),
        "" if not [x for x in res["notes"] if "INFO" in x] else "  " + "; ".join(x for x in res["notes"] if "INFO" in x), time.time() - t0))
    return msg, (ok, line + " B=%d opts=%s set=LIST k=%d" % (B, ",".join(opts) or "default", k))


def main():
    quick = "--quick" in sys.argv
    cases = []
    # the machinery on moduli whose complete count is in the logs (same numbers expected)
    cases.append(("known 3+ f=7", 3277, 64, 12, ["--force-dyadic"], ["-a", "2", "count", "3277"], "+J2"))
    cases.append(("known torus partial", 1469, 64, 12, ["-J"], ["-a", "437", "-t", "10", "count", "1469"], "~"))
    cases.append(("known learnt root", 949, 64, 24, ["-S"], ["-a", "265", "count", "949"], "q=3"))
    if not quick:
        # condition 3+ with an anchor of partial order
        for n, a in ((18721, 23), (31609, 285), (31753, 77), (42121, 124)):
            cases.append(("3+ with partial", n, 64, 12, ["--force-dyadic"], ["-a", str(a), "count", str(n)], "+J2"))
        # scalar anchors at q > 48
        for q, B in ((53, 64), (59, 64), (61, 64), (127, 128), (251, 256), (509, 512), (1021, 1024)):
            for n, a in scalar_bsgs_cases(q, B, 2):
                for k in (12, 40):
                    cases.append(("scalar q=%d" % q, n, B, k, ["-S"], ["-a", str(a), "count", str(n)], ".%d^" % q))
        # torus anchors at q > 48
        for q, B in ((53, 64), (59, 64), (61, 64), (127, 128), (251, 256), (509, 512)):
            for n, a, t in torus_bsgs_cases(q, B, 1):
                for k in (12, 40):
                    cases.append(("torus q=%d" % q, n, B, k, ["-J"], ["-a", str(a), "-t", str(t), "count", str(n)], "%d^" % q))
    bad = 0
    done = 0
    with open(os.path.join(LOGS, "list_lines.txt"), "w") as fh:
        for label, n, B, k, opts, tail, need in cases:
            msg, res = check(label, n, B, k, opts, tail, need)
            print(msg, flush=True)
            if res:
                done += 1
                bad += not res[0]
                fh.write(res[1] + "\n")
    print("cases compared: %d, with a difference: %d" % (done, bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
