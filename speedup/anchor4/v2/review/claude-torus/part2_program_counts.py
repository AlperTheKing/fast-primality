#!/usr/bin/env python3
"""Part 2, through the program: composites on which a4v2 itself uses a torus anchor of
partial order, and its exact acceptance counts against an independent count.

The author's ref/logs/counts_*.txt report "torus_lifted plans 0": no counted plan had a
torus anchor of partial order.  Here such plans are searched for with forced fixed elements
(-a A -t T), which the fixed bases of the program rarely give on small composites.

1. Candidates (Python, from PROOF.md step 3 and PROOF-v2.md Section 1): for an odd composite
   non-square n, a base a with (a/n) = -1 and a^((n-1)/2) = -1, the discriminant c of the
   program (-1, 2 or a) and t with ((t^2-c)/n) = -1: the fixed scalar chain and the fixed
   torus chain are evaluated; kept if nothing rejects and some odd q <= 64 gives a torus
   component of order q^j with 0 < j < v.
2. `a4v2 --no-trial --no-fallback -B 64 -k K -J -a A -t T --probe count N` must print a
   plan with the same anchors (compared with the prediction, including the rejections on a
   sample of the other t).
3. `... count N` (every z of R and every base through the acceptance code of the program):
   units, neg, zero, frob = |H|, racc (ring round) and sacc (scalar round) are compared with
   counts made here: H from the local groups, and for every z in H with (Norm(z)/n) = -1
   the conditions 1-5 of PROOF.md with the lifted condition at the anchors of partial order.
   Also 2 racc D^(w-1) <= |H| and racc D^(Om-1) <= neg + zero (Lemma 3').

usage: part2_program_counts.py LIMIT MAXCOUNTS [K] [-P]
"""
import os
import subprocess
import sys
import time
from math import gcd, isqrt

from common import jacobi, is_prime, factor, vq, rmul, rpow, rconj, rnorm
from part2_torus import local_H, crt_product

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
BOUND = 64
ODD = [p for p in range(3, BOUND + 1) if is_prime(p)]
ONE = (1, 0)


def disc(n, a):
    return -1 if n % 4 == 3 else 2 if n % 8 == 5 else a


def fixed_chains(n, a, c, t, prime_first=False):
    """the deterministic part.  Returns (why, None) on a rejection, else (None, plan) with
    plan = dict(sc=[(q, v, j, g)], to=[(q, v, j, g)]), g of order q^j (2: order 2^v)."""
    Qm = [2] + [q for q in ODD if (n - 1) % q == 0]
    Qp = ([2] if n % 4 == 3 else []) + [q for q in ODD if (n + 1) % q == 0]
    if not Qp:
        return "no torus side", None
    if jacobi(t * t - c, n) != -1:
        return "t not admissible", None
    z0 = (t % n, 1)
    base = a
    if prime_first:
        if rpow(z0, n, c, n) != rconj(z0, n):
            return "fixed ring element fails Frobenius", None
        base = rnorm(z0, c, n)
    if pow(base, (n - 1) // 2, n) != n - 1:
        return "fixed base fails Euler", None
    sc, prod = [], 1
    for q in Qm:
        v = vq(n - 1, q)
        g = pow(base, (n - 1) // q ** v, n)
        if q == 2:
            sc.append((2, v, v, g))
            continue
        j, x, last = 0, g, None
        while x != 1:
            last = x
            x = pow(x, q, n)
            j += 1
            assert j <= v
        if j == 0:
            continue
        prod = prod * (last - 1) % n
        sc.append((q, v, j, g))
    if gcd(prod, n) != 1:
        return "order of the fixed base differs among the prime factors", None
    # torus chain
    d = t * t - c
    di = pow(d, -1, n)
    u0 = ((t * t + c) * di % n, (-2 * t * di) % n)
    to, prod = [], 1
    for idx, q in enumerate(Qp):
        v = vq(n + 1, q)
        g = rpow(u0, (n + 1) // q ** v, c, n)
        if idx == 0 and q != 2 and not prime_first and rpow(g, q ** v, c, n) != ONE:
            return "fixed torus element fails u^(n+1) = 1", None
        if q == 2:
            if rpow(g, 2 ** (v - 1), c, n) != (n - 1, 0):
                return "fixed torus element fails Euler", None
            to.append((2, v, v, g))
            continue
        j, x, last = 0, g, None
        while x != ONE:
            last = x
            x = rpow(x, q, c, n)
            j += 1
            if j > v:
                return "torus component not killed by q^v", None
        if j == 0:
            continue
        prod = prod * (last[0] - 1) % n
        to.append((q, v, j, g))
    if gcd(prod, n) != 1:
        return "order of the fixed torus element differs among the prime factors", None
    return None, dict(sc=sc, to=to)


def anchors_string(lst):
    return ".".join("%d^%d%s" % (q, j, "~%d" % (v - j) if j < v else "") for q, v, j, _ in lst) or "-"


def select(pred, text):
    """the anchors that the program lists (q^kappa[~gap] joined by '.'), taken from the predicted
    ones; None if one of them is not predicted with that order.  Predicted anchors at primes
    above 48 may be missing: the planner drops them when the plan does not need them."""
    out = []
    if text == "-":
        return out if all(q > 48 for q, _, _, _ in pred) else None
    by = {q: (q, v, j, g) for q, v, j, g in pred}
    for tok in text.split("."):
        body, _, gap = tok.partition("~")
        q, kap = (int(x) for x in body.split("^"))
        if q not in by or kap != by[q][2] or (int(gap) if gap else 0) != by[q][1] - by[q][2]:
            return None
        out.append(by[q])
    if any(q <= 48 and (q, v, j, g) not in out for q, v, j, g in pred):
        return None
    return out


def lifted(y, q, v, j, group, gens, power, one):
    """the lifted condition of Section 5 for y, <g> = group, its generators gens"""
    if power(y, q ** v) != one:
        return False
    l, x = 0, power(y, q ** j)
    while x != one:
        x = power(x, q)
        l += 1
    yl = power(y, q ** l)
    return yl in group and (l == 0 or yl in gens)


def acceptance(n, c, plan):
    """exact counts for the plan: |H|, units, number of accepted ring elements, accepted bases"""
    fac = factor(n)
    parts, mods, units = [], [], 1
    for p, e in fac:
        Hi, ui = local_H(p, e, c, n)
        parts.append(Hi)
        mods.append(p ** e)
        units *= ui
    H = crt_product(parts, mods)
    # scalar anchors: subgroup and generator sets
    stab = []
    for q, v, j, g in plan["sc"]:
        elems = [pow(g, i, n) for i in range(q ** j)]
        assert len(set(elems)) == q ** j and pow(g, q ** j, n) == 1
        stab.append((q, v, j, set(elems), {elems[i] for i in range(q ** j) if i % q}))
    ttab = []
    for q, v, j, g in plan["to"]:
        elems, x = [], ONE
        for _ in range(q ** j):
            elems.append(x)
            x = rmul(x, g, c, n)
        assert x == ONE and len(set(elems)) == q ** j
        ttab.append((q, v, j, set(elems), {elems[i] for i in range(q ** j) if i % q}))

    def spow(y, e):
        return pow(y, e, n)

    def tpow(y, e):
        return rpow(y, e, c, n)

    def scalar_ok(y_of, ring):
        for q, v, j, group, gens in stab:
            y = y_of(q, v)
            if q == 2:
                if y not in (gens if ring else group):   # ring round: odd power; scalar round: member
                    return False
            elif j == v:
                if y not in group:
                    return False
            elif not lifted(y, q, v, j, group, gens, spow, 1):
                return False
        return True

    racc = 0
    for z in H:
        N = rnorm(z, c, n)
        if jacobi(N, n) != -1:
            continue
        if not scalar_ok(lambda q, v: pow(N, (n - 1) // q ** v, n), True):
            continue
        zc = rconj(z, n)
        s = rmul(zc, zc, c, n)
        Ni = pow(N, -1, n)
        u = (s[0] * Ni % n, s[1] * Ni % n)
        ok = True
        for q, v, j, group, gens in ttab:
            y = rpow(u, (n + 1) // q ** v, c, n)
            if q == 2:
                ok = y in gens
            elif j == v:
                ok = y in group
            else:
                ok = lifted(y, q, v, j, group, gens, tpow, ONE)
            if not ok:
                break
        racc += ok
    sacc = sum(1 for b in range(1, n) if scalar_ok(lambda q, v: pow(b, (n - 1) // q ** v, n), False))
    return dict(H=len(H), units=units, racc=racc, sacc=sacc)


def parse(line):
    rec = {}
    head, sep, why = line.partition(" why=")
    for tok in head.split():
        k, _, v = tok.partition("=")
        rec[k] = v
    if sep:
        rec["why"] = why
    return rec


def run(opts, n):
    out = subprocess.run([BIN, "--no-trial", "--no-fallback", "-B", str(BOUND)] + opts + ["count", str(n)], capture_output=True, text=True)
    return out.returncode, out.stdout.strip(), out.stderr.strip()


def main():
    limit, maxcounts = int(sys.argv[1]), int(sys.argv[2])
    k = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] != "-P" else 12
    prime_first = "-P" in sys.argv
    mode = (["-P"] if prime_first else []) + ["-J"]
    t0 = time.time()
    tally, mism, hits, others = {}, [], [], []

    def add(key, v=1):
        tally[key] = tally.get(key, 0) + v

    lo = int(os.environ.get("LO", "9")) | 1
    budget = float(os.environ.get("BUDGET", "1e12"))   # largest sum of n^2 over the counted plans
    for n in range(lo, limit, 2):
        if is_prime(n) or isqrt(n) ** 2 == n:
            continue
        if not any(q in ODD and e >= 2 for q, e in factor(n + 1)):
            continue
        add("moduli examined (odd composite non-square, q^2 | n+1 for an odd prime q <= 64)")
        if prime_first:   # the base only fixes c: one base, or every base below 30 when c = a
            bases = [a for a in range(2, min(n, 4096 if n % 8 != 1 else 30)) if jacobi(a, n) == -1]
            if n % 8 != 1:
                bases = bases[:1]
        else:
            bases = [a for a in range(2, min(n, 4096)) if jacobi(a, n) == -1 and pow(a, (n - 1) // 2, n) == n - 1]
        seen_c = set()
        for a in bases:
            c = disc(n, a)
            if prime_first and c in seen_c:
                continue
            seen_c.add(c)
            add("pairs (n, a) whose scalar chain can pass" if not prime_first else "pairs (n, c) for the ring chain")
            for t in range(2 if c == -1 else 1, min(n, 4096)):
                why, plan = fixed_chains(n, a, c, t, prime_first)
                if why == "t not admissible":
                    continue
                add("triples (n, a, t) evaluated")
                if plan is None:
                    add("  rejected: " + why)
                    if why.startswith("fixed torus") or why.startswith("order of the fixed torus"):
                        others.append((n, a, c, t, why))
                    continue
                if any(q != 2 and j < v for q, v, j, _ in plan["to"]):
                    hits.append((n, a, c, t, plan))
                    add("  reach the rounds with a torus anchor of partial order")
                else:
                    add("  reach the rounds without one")
    print("candidates: %d triples (n, a, t) on %d moduli; %.1f s" % (len(hits), len({h[0] for h in hits}), time.time() - t0), flush=True)

    # 2. the program's plan for every hit (probe), and for a sample of predicted torus rejections
    confirmed = []
    for n, a, c, t, plan in hits:
        rc, out, err = run(["-k", str(k)] + mode + ["-a", str(a), "-t", str(t), "--probe"], n)
        rec = parse(out)
        add("probes of predicted hits")
        if rc or "verdict" in rec:
            mism.append(("predicted plan, program says", n, a, t, out, err))
            continue
        exp_sa, exp_ta = anchors_string(plan["sc"]), anchors_string(plan["to"])
        sel_sc, sel_to = select(plan["sc"], rec["sa"]), select(plan["to"], rec["ta"])
        if sel_sc is None or sel_to is None or int(rec["c"]) != c or int(rec["t"]) != t:
            mism.append(("anchors differ", n, a, t, rec["sa"], exp_sa, rec["ta"], exp_ta))
            continue
        if rec["sa"] != exp_sa or rec["ta"] != exp_ta:
            add("probes where the planner dropped an anchor at a prime above 48")
        if not any(q != 2 and j < v for q, v, j, _ in sel_to):
            add("probes where the torus anchor of partial order was dropped by the planner")
            continue
        add("probes with the predicted anchors (torus anchor of partial order in use)")
        if rec["ladder"] == "1":
            add("  of these with the trace ladder")
        if any(q != 2 and j < v for q, v, j, _ in sel_sc):
            add("  of these with a scalar anchor of partial order as well")
        confirmed.append((n, a, c, t, dict(sc=sel_sc, to=sel_to), rec))
    step = max(1, len(others) // 300)
    for n, a, c, t, why in others[::step]:
        rc, out, err = run(["-k", str(k)] + mode + ["-a", str(a), "-t", str(t), "--probe"], n)
        rec = parse(out)
        add("probes of predicted torus rejections")
        if rec.get("verdict") != "composite" or rec.get("why") != why:
            mism.append(("predicted rejection '%s', program says" % why, n, a, t, out))
    print("probes done: %d confirmed plans on the moduli %s; %.1f s" % (len(confirmed), sorted({x[0] for x in confirmed}), time.time() - t0), flush=True)

    # 3. exact counts: one per distinct (n, c, torus anchors as subgroups), smallest moduli first
    done, sig_seen = 0, set()
    for n, a, c, t, plan, rec in sorted(confirmed, key=lambda x: (x[0], x[1], x[3])):
        if done >= maxcounts:
            break
        sig = (n, c, rec["sa"], rec["ta"], tuple(sorted(pow(g, 1, n) for _, _, _, g in plan["sc"])),
               tuple(sorted(min(rpow(g, i, c, n) for i in range(1, q ** j) if i % q) for q, v, j, g in plan["to"])))
        if sig in sig_seen:
            continue
        if n * n > budget:
            add("plans not counted (budget)")
            continue
        budget -= n * n
        sig_seen.add(sig)
        rc, out, err = run(["-k", str(k)] + mode + ["-a", str(a), "-t", str(t)], n)
        got = parse(out)
        if rc or "verdict" in got:
            mism.append(("count failed", n, a, t, out, err))
            continue
        done += 1
        add("counted plans")
        fac = factor(n)
        w, Om = len(fac), sum(e for _, e in fac)
        add("counted plans with omega = %d" % w)
        mine = acceptance(n, c, plan)
        D = int(got["D"])
        neg, zero, frob, units, racc, sacc = (int(got[x]) for x in ("neg", "zero", "frob", "units", "racc", "sacc"))
        line = "n=%d=%s a=%d c=%d t=%d sa=%s ta=%s D=%s ladder=%s |H|=%d racc=%d sacc=%d" % (
            n, "*".join("%d^%d" % pe if pe[1] > 1 else "%d" % pe[0] for pe in fac), a, c, t, got["sa"], got["ta"], got["D"],
            got["ladder"], frob, racc, sacc)
        problems = []
        if frob != mine["H"]:
            problems.append("frob %d != |H| %d" % (frob, mine["H"]))
        if units != mine["units"] or zero != n * n - 1 - units or 2 * neg != units:
            problems.append("units/neg/zero %d/%d/%d, expected units %d" % (units, neg, zero, mine["units"]))
        if racc != mine["racc"] or got["racc2"] != got["racc"]:
            problems.append("racc %d (racc2 %s) != %d" % (racc, got["racc2"], mine["racc"]))
        if sacc != mine["sacc"]:
            problems.append("sacc %d != %d" % (sacc, mine["sacc"]))
        if 2 * racc * D ** (w - 1) > frob:
            problems.append("2 racc D^(w-1) > |H|")
        if racc * D ** (Om - 1) > neg + zero:
            problems.append("racc D^(Om-1) > |S|")
        if racc:
            add("counted plans with a non-empty set of accepted ring elements")
            if 2 * racc * D ** (w - 1) == frob:
                add("counted plans attaining 2 racc D^(w-1) = |H|")
        print(line + (" MISMATCH " + "; ".join(problems) if problems else " ok"), flush=True)
        if problems:
            mism.append((n, a, t, problems))
    print()
    for key in sorted(tally):
        print("%8d  %s" % (tally[key], key))
    print("mismatches: %d" % len(mism))
    for x in mism[:30]:
        print("  MISMATCH", x)
    print("%.1f s" % (time.time() - t0))
    return 1 if mism else 0


if __name__ == "__main__":
    sys.exit(main())
